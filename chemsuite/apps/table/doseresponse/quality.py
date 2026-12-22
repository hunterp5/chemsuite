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
"""What a fitted curve means: its qualifier, flags and curve class (``docs/DOSE_PLAN.md``).

The curve classes are Inglese et al.'s (*PNAS* 2006, 103, 11473; Table 1 and Results,
"Concentration–Response Analysis"), with the gaps in their criteria closed by the rules frozen
in ``docs/dose/e0-review.md``: efficacy is the fitted change across the tested range; an end of
the curve is an asymptote when the curve there is within :attr:`Thresholds.asymptote` of the
span from its plateau; a two-asymptote curve with a poor fit is 2b, as is every incomplete
curve that is not 2a. The sign of a class is the curve's direction only ("−" when the response
falls as the concentration rises).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .model import Fit


@dataclass(frozen=True)
class Thresholds:
    """The settings of the flags and classes (response units are % when ``percent``)."""

    minimum: float = 30.0  # efficacy below this is inactive (Inglese: 3 SD in their screen)
    full: float = 80.0  # efficacy above this is a full response (classes 1a and 2a)
    good_r2: float = 0.9  # classes 1 and 2a
    poor_r2: float = 0.8  # the "poor fit" flag
    shallow: float = 0.5  # |hill| below this
    steep: float = 3.0  # |hill| above this
    wide_ci: float = 1.0  # a CI wider than this many log units (10-fold)
    asymptote: float = 0.2  # an end within this share of the span of its plateau
    top_range: tuple[float, float] = (70.0, 130.0)  # % data, free top
    bottom_range: tuple[float, float] = (-30.0, 30.0)  # % data, free bottom


#: the flags, in the order they are listed
FLAGS = (
    "inactive",
    "no fit",
    "extrapolated",
    "incomplete",
    "shallow",
    "steep",
    "poor fit",
    "wide CI",
    "top/bottom off",
)


@dataclass(frozen=True)
class Verdict:
    """A curve's reported result: log10 IC50 (the tested limit when qualified), its qualifier
    ("", ">" or "<"), the flags, the curve class and the efficacy."""

    log_ic50: float
    qualifier: str
    flags: tuple[str, ...]
    curve_class: str
    efficacy: float


def _means(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    levels, inverse = np.unique(x, return_inverse=True)
    return levels, np.bincount(inverse, y) / np.bincount(inverse)


def _asymptotes(fit: Fit, low: float, high: float, share: float) -> tuple[bool, bool]:
    """Whether each end of the tested range reaches its plateau (within *share* of the span)."""
    span = abs(fit.top - fit.bottom)
    if span == 0 or not math.isfinite(span):
        return False, False
    below, above = fit.plateaus()
    ends = fit.predict(np.array([low, high]))
    return bool(abs(ends[0] - below) <= share * span), bool(abs(ends[1] - above) <= share * span)


def _on_plateau(fit: Fit, levels: np.ndarray, share: float) -> tuple[int, int]:
    """How many tested concentrations sit on the lower-concentration and the upper plateau."""
    span = abs(fit.top - fit.bottom)
    if span == 0 or not math.isfinite(span):
        return 0, 0
    below, above = fit.plateaus()
    curve = fit.predict(levels)
    low = int(np.sum(np.abs(curve - below) <= share * span))
    high = int(np.sum(np.abs(curve - above) <= share * span))
    return low, high


def _single_point(fit: Fit, levels: np.ndarray, means: np.ndarray, t: Thresholds) -> bool:
    """Class 3: only the highest concentration is active, and fewer than two concentrations lie
    on the curve's transition, so no inflection is supported."""
    if len(means) < 3:
        return False
    rest = float(np.mean(means[:-1]))
    if abs(means[-1] - rest) <= t.minimum or np.any(np.abs(means[:-1] - rest) > t.minimum):
        return False
    span = abs(fit.top - fit.bottom)
    low, high = _on_plateau(fit, levels, t.asymptote)
    on_transition = len(levels) - low - high
    return span == 0 or on_transition < 2


def assess(fit: Fit, x: np.ndarray, y: np.ndarray, t: Thresholds, *, percent: bool) -> Verdict:
    """The qualifier, flags and class of *fit* to log10 concentrations *x* and responses *y*."""
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if not fit.ok or not len(x):
        highest = float(x.max()) if len(x) else math.nan
        return Verdict(highest, ">", ("no fit",), "4", math.nan)
    levels, means = _means(x, y)
    low, high = float(levels[0]), float(levels[-1])
    ends = fit.predict(np.array([low, high]))
    efficacy = float(abs(ends[1] - ends[0]))
    sign = "−" if ends[1] < ends[0] else ""
    if efficacy < t.minimum:
        return Verdict(high, ">", ("inactive",), "4", efficacy)
    flags: list[str] = []
    qualifier, reported = "", fit.log_ic50
    if fit.log_ic50 > high:
        qualifier, reported = ">", high
    elif fit.log_ic50 < low:
        qualifier, reported = "<", low
    if qualifier:
        flags.append("extrapolated")
    on_low, on_high = _on_plateau(fit, levels, t.asymptote)
    if min(on_low, on_high) < 2:
        flags.append("incomplete")
    if abs(fit.hill) < t.shallow:
        flags.append("shallow")
    if abs(fit.hill) > t.steep:
        flags.append("steep")
    if not math.isfinite(fit.r2) or fit.r2 < t.poor_r2:
        flags.append("poor fit")
    ci_low, ci_high = fit.ci
    if not (math.isfinite(ci_low) and math.isfinite(ci_high)) or ci_high - ci_low > t.wide_ci:
        flags.append("wide CI")
    if percent and _plateaus_off(fit, t):
        flags.append("top/bottom off")
    if _single_point(fit, levels, means, t):
        curve_class = "3"
    else:
        curve_class = _class(fit, efficacy, _asymptotes(fit, low, high, t.asymptote), t)
    return Verdict(reported, qualifier, tuple(flags), sign + curve_class, efficacy)


def _plateaus_off(fit: Fit, t: Thresholds) -> bool:
    top_off = "top" not in fit.fixed and not t.top_range[0] <= fit.top <= t.top_range[1]
    bottom_off = "bottom" not in fit.fixed and not (
        t.bottom_range[0] <= fit.bottom <= t.bottom_range[1]
    )
    return top_off or bottom_off


def _class(fit: Fit, efficacy: float, ends: tuple[bool, bool], t: Thresholds) -> str:
    good = math.isfinite(fit.r2) and fit.r2 >= t.good_r2
    if all(ends):
        if good and efficacy > t.full:
            return "1a"
        return "1b" if good else "2b"
    return "2a" if good and efficacy > t.full else "2b"
