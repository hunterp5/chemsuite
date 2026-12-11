# This file is part of chemsuite.
# Copyright (C) 2026 Hunter Picard
#
# chemsuite is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# chemsuite is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with chemsuite.  If not, see <https://www.gnu.org/licenses/>.
"""The four-parameter logistic and its least-squares fit (``docs/DOSE_PLAN.md``, Method).

``y = bottom + (top − bottom) / (1 + 10^((logIC50 − x)·hill))`` with ``x = log10(conc)``: Prism's
"log(inhibitor) vs. response, variable slope", and drc's ``LL2.4`` written in log10. After a fit
``top ≥ bottom`` (Prism's convention) unless either was fixed, and the sign of ``hill`` says the
direction: negative when the response falls as the concentration rises.

Any of bottom, top and hill can be fixed; the rest are fitted by Levenberg-Marquardt (MINPACK,
``scipy.optimize.leastsq``, about 0.3 ms a curve), falling back to bounded least squares when
hill passes its bound, from starting values read off the data. A doubtful first fit (hill at
its bound, logIC50 far outside the tested range, r² under 0.9) is tried again from a few
shifted starts, keeping the lowest SSE. The 95%
CI on logIC50 is asymptotic (Wald, from the Jacobian, df = n − p) or by profile likelihood
(Prism's default since Prism 7): the logIC50 values at which a refit with logIC50 held reaches
``SSE·(1 + F(0.95; 1, df)/df)``.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np
from scipy import optimize, stats

PARAMETERS = ("bottom", "top", "log_ic50", "hill")
FIXABLE = ("bottom", "top", "hill")
#: |hill| is held below this, so the optimizer cannot run off to a step function
HILL_BOUND = 10.0
#: how far past the tested range (log units) a profile limit is looked for before it is unknown
PROFILE_REACH = 5.0
LEVEL = 0.95


def predict(x: np.ndarray, bottom: float, top: float, log_ic50: float, hill: float) -> np.ndarray:
    """The curve at log10 concentrations *x*."""
    with np.errstate(over="ignore"):
        return bottom + (top - bottom) / (1.0 + 10.0 ** ((log_ic50 - np.asarray(x)) * hill))


def _jacobian(x: np.ndarray, p: np.ndarray) -> np.ndarray:
    """d(prediction)/d(bottom, top, log_ic50, hill), one row per point."""
    bottom, top, log_ic50, hill = p
    with np.errstate(over="ignore", invalid="ignore"):
        power = 10.0 ** ((log_ic50 - x) * hill)
        denominator = 1.0 + power
        share = 1.0 / denominator
        # d share / d u, u = (log_ic50 - x)·hill: −ln10·power/denominator²
        slope = np.where(np.isfinite(power), -math.log(10.0) * power / denominator**2, 0.0)
    span = top - bottom
    return np.column_stack([1.0 - share, share, span * slope * hill, span * slope * (log_ic50 - x)])


@dataclass(frozen=True)
class Fit:
    """A fitted curve. ``ok`` is False when there was nothing to fit (``message`` says why)."""

    ok: bool
    bottom: float = math.nan
    top: float = math.nan
    log_ic50: float = math.nan
    hill: float = math.nan
    #: standard errors (NaN for a fixed parameter)
    se: Mapping[str, float] = field(default_factory=dict)
    fixed: Mapping[str, float] = field(default_factory=dict)
    n: int = 0
    df: int = 0
    sse: float = math.nan
    r2: float = math.nan
    rmse: float = math.nan
    #: the 95% CI on log10 IC50 (NaN where a limit could not be found)
    ci: tuple[float, float] = (math.nan, math.nan)
    ci_method: str = ""
    message: str = ""

    @property
    def params(self) -> np.ndarray:
        return np.array([self.bottom, self.top, self.log_ic50, self.hill])

    def predict(self, x: np.ndarray) -> np.ndarray:
        return predict(x, self.bottom, self.top, self.log_ic50, self.hill)

    def plateaus(self) -> tuple[float, float]:
        """The response far below and far above the tested concentrations."""
        if self.hill >= 0:
            return self.bottom, self.top
        return self.top, self.bottom


def _means(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    levels, inverse = np.unique(x, return_inverse=True)
    return levels, np.bincount(inverse, y) / np.bincount(inverse)


def _start(x: np.ndarray, y: np.ndarray, fixed: Mapping[str, float]) -> np.ndarray:
    """Starting values read off the data: plateaus from the extreme means, logIC50 where the
    means cross half-way, hill ±1 from the trend."""
    levels, means = _means(x, y)
    rising = means[-1] >= means[0]
    top = fixed.get("top", float(means.max()))
    bottom = fixed.get("bottom", float(means.min()))
    half = (top + bottom) / 2.0
    above = means >= half if rising else means <= half
    crossing = np.flatnonzero(above)
    if len(crossing) and 0 < crossing[0] < len(levels):
        i = int(crossing[0])
        y0, y1 = means[i - 1], means[i]
        t = (half - y0) / (y1 - y0) if y1 != y0 else 0.5
        log_ic50 = float(levels[i - 1] + t * (levels[i] - levels[i - 1]))
    else:
        log_ic50 = float(np.median(levels))
    hill = fixed.get("hill", 1.0 if rising else -1.0)
    return np.array([bottom, top, log_ic50, hill])


def _solve(
    x: np.ndarray, y: np.ndarray, start: np.ndarray, free: np.ndarray
) -> tuple[np.ndarray, float]:
    """Least squares over the *free* parameters (a mask over :data:`PARAMETERS`) from *start*."""
    full = start.copy()

    def residual(q: np.ndarray) -> np.ndarray:
        full[free] = q
        return predict(x, *full) - y

    def jacobian(q: np.ndarray) -> np.ndarray:
        full[free] = q
        return _jacobian(x, full)[:, free]

    lower = np.full(4, -np.inf)
    upper = np.full(4, np.inf)
    lower[3], upper[3] = -HILL_BOUND, HILL_BOUND
    q0 = np.clip(start[free], lower[free] + 1e-9, upper[free] - 1e-9)
    best = start.copy()
    q, _cov, _info, _message, status = optimize.leastsq(
        residual, q0, Dfun=jacobian, full_output=True, maxfev=400
    )
    best[free] = q
    within = status in (1, 2, 3, 4) and np.isfinite(best).all()
    if within and abs(best[3]) <= HILL_BOUND:
        return best, float(np.sum(residual(q) ** 2))
    found = optimize.least_squares(
        residual, q0, jac=jacobian, bounds=(lower[free], upper[free]), method="trf",
        x_scale="jac", max_nfev=400,
    )  # fmt: skip
    best = start.copy()
    best[free] = found.x
    return best, float(np.sum(found.fun**2))


def _best(
    x: np.ndarray, y: np.ndarray, start: np.ndarray, free: np.ndarray, restarts: bool
) -> tuple[np.ndarray, float]:
    """The lowest-SSE solution from *start* and, with *restarts* and a doubtful first fit, from
    shifted starts. A restart replaces a first fit whose logIC50 lies within a log unit of the
    tested range only if it does too: on noisy data a restart can reach a lower SSE with a
    near-straight line (hill ≈ 0.1, a plateau thousands of units away, logIC50 tens of log
    units off), which would report a mid-range compound as "< lowest concentration"
    (E1, ``docs/dose/e0-review.md``)."""
    best, sse = _solve(x, y, start, free)
    if not restarts or not _doubtful(x, y, best, sse):
        return best, sse
    low, high = x.min() - 1.0, x.max() + 1.0
    plausible = low <= best[2] <= high
    for hill_scale in (0.5, 2.0):
        for shift in (-1.0, 0.0, 1.0):
            moved = start.copy()
            if free[2]:
                moved[2] += shift
            if free[3]:
                moved[3] *= hill_scale
            elif shift == 0.0:
                continue
            candidate, candidate_sse = _solve(x, y, moved, free)
            if plausible and not low <= candidate[2] <= high:
                continue
            if candidate_sse < sse * (1 - 1e-12):
                best, sse = candidate, candidate_sse
    return best, sse


def _doubtful(x: np.ndarray, y: np.ndarray, params: np.ndarray, sse: float) -> bool:
    """Whether a fit may be a poor local optimum: hill at its bound, logIC50 more than a log
    unit outside the tested range, or r² under 0.9."""
    total = float(np.sum((y - y.mean()) ** 2))
    return (
        abs(params[3]) >= HILL_BOUND * 0.999
        or not x.min() - 1.0 <= params[2] <= x.max() + 1.0
        or (total > 0 and 1.0 - sse / total < 0.9)
    )


def fit_4pl(
    x: np.ndarray,
    y: np.ndarray,
    fixed: Mapping[str, float] | None = None,
    *,
    profile: bool = False,
    restarts: bool = True,
) -> Fit:
    """Fit the 4PL to log10 concentrations *x* and responses *y* (non-finite pairs dropped),
    holding the parameters in *fixed*; with *profile* the CI is by profile likelihood."""
    fixed = {k: float(v) for k, v in (fixed or {}).items() if k in FIXABLE}
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    free = np.array([name not in fixed for name in PARAMETERS])
    n, p = len(x), int(free.sum())
    if n <= p or len(np.unique(x)) < 2:
        return Fit(False, n=n, fixed=fixed, message=f"Needs more than {p} points at 2 or more "
                   "concentrations.")  # fmt: skip
    start = _start(x, y, fixed)
    params, sse = _best(x, y, start, free, restarts)
    bottom, top, log_ic50, hill = (float(v) for v in params)
    if "top" not in fixed and "bottom" not in fixed and top < bottom:
        bottom, top, hill = top, bottom, -hill  # the same curve, written with top ≥ bottom
        params = np.array([bottom, top, log_ic50, hill])
    df = n - p
    total = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - sse / total if total > 0 else math.nan
    se = _standard_errors(x, params, free, sse, df)
    fit = Fit(
        True, bottom, top, log_ic50, hill, se=se, fixed=fixed, n=n, df=df, sse=sse, r2=r2,
        rmse=math.sqrt(sse / n),
    )  # fmt: skip
    t = float(stats.t.ppf(0.5 + LEVEL / 2, df))
    wald = (log_ic50 - t * se["log_ic50"], log_ic50 + t * se["log_ic50"])
    if not profile:
        return _with_ci(fit, wald, "asymptotic")
    return _with_ci(fit, profile_ci(x, y, fit), "profile")


def _with_ci(fit: Fit, ci: tuple[float, float], method: str) -> Fit:
    return Fit(
        fit.ok, fit.bottom, fit.top, fit.log_ic50, fit.hill, se=fit.se, fixed=fit.fixed,
        n=fit.n, df=fit.df, sse=fit.sse, r2=fit.r2, rmse=fit.rmse, ci=ci, ci_method=method,
        message=fit.message,
    )  # fmt: skip


def _standard_errors(
    x: np.ndarray, params: np.ndarray, free: np.ndarray, sse: float, df: int
) -> dict[str, float]:
    jacobian = _jacobian(x, params)[:, free]
    se = dict.fromkeys(PARAMETERS, math.nan)
    if df <= 0 or not np.isfinite(jacobian).all():
        return se
    covariance = np.linalg.pinv(jacobian.T @ jacobian) * (sse / df)
    names = [name for name, f in zip(PARAMETERS, free, strict=True) if f]
    for i, name in enumerate(names):
        se[name] = math.sqrt(covariance[i, i]) if covariance[i, i] >= 0 else math.nan
    return se


def profile_ci(x: np.ndarray, y: np.ndarray, fit: Fit) -> tuple[float, float]:
    """The profile-likelihood 95% CI on log10 IC50 of *fit* to the points *x*, *y*: where the SSE
    of a refit with log10 IC50 held reaches ``SSE·(1 + F(0.95; 1, df)/df)``.

    A limit not reached within :data:`PROFILE_REACH` log units of the tested range is unbounded,
    ±inf (Prism shows "???"): with a plateau free, a logIC50 past the data can be offset by
    moving the plateau, so the profile never rises that far. NaN only when nothing can be
    profiled. Each refit starts from the last one's solution, walking out from the best fit.
    """
    if fit.df <= 0:
        return math.nan, math.nan
    threshold = fit.sse * (1.0 + float(stats.f.ppf(LEVEL, 1, fit.df)) / fit.df)
    free = np.array([name not in fit.fixed for name in PARAMETERS])
    free[2] = False
    se = fit.se.get("log_ic50", math.nan)
    step = min(max(se, 0.05), 1.0) if math.isfinite(se) else 0.25
    limits = []
    for direction in (-1.0, 1.0):
        limits.append(_profile_limit(x, y, fit, free, threshold, direction, step))
    return limits[0], limits[1]


def _profile_limit(
    x: np.ndarray, y: np.ndarray, fit: Fit, free: np.ndarray, threshold: float,
    direction: float, step: float,
) -> float:  # fmt: skip
    """One limit of :func:`profile_ci`: walk out (doubling the step) until the refit's SSE
    passes *threshold*, then close in by the Illinois method on the values already known at the
    bracket's ends, each refit starting from the inner end's solution."""

    def refit(log_ic50: float, start: np.ndarray) -> tuple[np.ndarray, float]:
        start = start.copy()
        start[2] = log_ic50
        if not free.any():
            return start, float(np.sum((predict(x, *start) - y) ** 2)) - threshold
        solved, sse = _solve(x, y, start, free)
        return solved, sse - threshold

    edge = (x.min() - PROFILE_REACH) if direction < 0 else (x.max() + PROFILE_REACH)
    a, fa, warm = fit.log_ic50, fit.sse - threshold, fit.params
    distance = step
    while True:
        b = fit.log_ic50 + direction * distance
        if (b - edge) * direction > 0:
            return direction * math.inf
        solved, fb = refit(b, warm)
        if fb > 0:
            break
        a, fa, warm, distance = b, fb, solved, distance * 2
    side = 0
    for _ in range(40):
        if abs(b - a) < 1e-4:
            break
        c = b - fb * (b - a) / (fb - fa) if fb != fa else (a + b) / 2
        solved, fc = refit(c, warm)
        if fc > 0:
            b, fb = c, fc
            if side == 1:
                fa /= 2
            side = 1
        else:
            a, fa, warm = c, fc, solved
            if side == -1:
                fb /= 2
            side = -1
    return float((a + b) / 2)
