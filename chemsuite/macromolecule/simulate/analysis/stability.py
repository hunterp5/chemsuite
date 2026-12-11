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

"""How stable a run is: radius of gyration, and each series' equilibration, error and drift
(MD_ANALYSIS_PLAN, T3).

- **Radius of gyration**: √(Σ wᵢ |rᵢ − c|² / Σ wᵢ) about the weighted center c, the weights
  the atoms' masses (cpptraj's ``radgyr``) or all one (``nomass``).
- **Equilibration** (Chodera, J. Chem. Theory Comput. 2016, 12, 1799): for each start t0, the
  statistical inefficiency g(t0) of the frames from t0 on, and the effective number of
  uncorrelated samples N_eff = (T − t0 + 1) / g(t0); the start is the t0 that maximizes it
  (the paper's count, as pymbar's; the frames kept, T − t0, over g are reported).
  g = 1 + 2 Σ_t (1 − t/N) C(t), C the normalized autocorrelation, summed until C first falls
  to 0 or below after the first three lags (the paper's estimator, as pymbar's ``mintime``).
  A series longer than :data:`MOST_STARTS` tries every n-th start, so it stays quick.
- The **standard error** of the mean from the start on is SD · √(g / N), and the **drift** the
  least-squares slope over those frames, per ns.

Qt-free: numpy and RDKit's periodic table.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache

import numpy as np
from rdkit import Chem

#: lags always summed before the autocorrelation may stop it
MIN_LAGS = 3
#: starts tried at most: a longer series tries every n-th (pymbar's ``nskip``)
MOST_STARTS = 1000


@cache
def _mass_table() -> np.ndarray:
    pt = Chem.GetPeriodicTable()
    return np.array([pt.GetAtomicWeight(z) if z else 0.0 for z in range(119)], np.float64)


def masses(elements: np.ndarray) -> np.ndarray:
    """Each atom's standard atomic weight (Da)."""
    return _mass_table()[np.clip(np.asarray(elements, int), 0, 118)]


def radius_of_gyration(frames: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    """The radius of gyration of each of *frames* ``(k, m, 3)`` (Å), weighted by *weights*
    ``(m,)`` (None: unweighted)."""
    xyz = np.asarray(frames, np.float64)
    w = np.ones(xyz.shape[1]) if weights is None else np.asarray(weights, np.float64)
    w = w / w.sum()
    center = np.einsum("m,kmd->kd", w, xyz)
    squared = ((xyz - center[:, None]) ** 2).sum(axis=2)
    return np.sqrt(squared @ w)


def inefficiency(values: np.ndarray) -> float:
    """The statistical inefficiency g of a series (at least 1)."""
    x = np.asarray(values, np.float64)
    n = len(x)
    if n < 2:
        return 1.0
    dx = x - x.mean()
    variance = float(dx @ dx) / n
    if variance <= 0:
        return 1.0
    size = 1 << int(2 * n - 1).bit_length()
    spectrum = np.fft.rfft(dx, size)
    lagged = np.fft.irfft(spectrum * np.conj(spectrum), size)[:n]
    t = np.arange(1, n - 1)
    c = lagged[1 : n - 1] / (n - t) / variance
    stop = np.flatnonzero((c <= 0) & (t > MIN_LAGS))
    end = int(stop[0]) if len(stop) else len(c)
    g = 1.0 + 2.0 * float(((1.0 - t[:end] / n) * c[:end]).sum())
    return max(g, 1.0)


@dataclass(frozen=True)
class Equilibration:
    """Where a series settles, and what its frames from there say."""

    start: int  # the first frame of production (index into the series)
    g: float  # its statistical inefficiency from there
    n_effective: float  # its effective number of uncorrelated samples, (T − t0) / g
    mean: float  # from the start on
    error: float  # the standard error of that mean
    drift: float  # the least-squares slope from the start on, per unit of *step*


def equilibration(values: np.ndarray, step: float = 1.0) -> Equilibration:
    """Chodera's equilibration of *values*, frames *step* apart (the drift is per *step*
    unit: give the frames' spacing in ns for a drift per ns)."""
    x = np.asarray(values, np.float64)
    total = len(x)
    if total < 3 or np.ptp(x) == 0:
        return Equilibration(0, 1.0, float(total), float(x.mean()) if total else 0.0, 0.0, 0.0)
    best, start, g_best = -1.0, 0, 1.0
    for t0 in range(0, total - 1, max(1, -(-total // MOST_STARTS))):
        tail = x[t0:]
        g = inefficiency(tail) if np.ptp(tail) > 0 else float(total - t0 + 1)
        effective = (total - t0 + 1) / g
        if effective > best:
            best, start, g_best = effective, t0, g
    kept = x[start:]
    error = float(kept.std() * np.sqrt(g_best / len(kept)))
    drift = float(np.polyfit(np.arange(len(kept)) * step, kept, 1)[0]) if len(kept) > 1 else 0.0
    return Equilibration(start, g_best, len(kept) / g_best, float(kept.mean()), error, drift)
