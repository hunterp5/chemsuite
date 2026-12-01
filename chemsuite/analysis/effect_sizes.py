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
"""Effect sizes: how big a difference is, which a p-value alone does not say.

Every function takes finite float arrays and returns NaN when the size is undefined (too few
values, or no spread).
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np

#: Conventional thresholds for "small", "medium" and "large".
MAGNITUDES = {
    "d": (0.2, 0.5, 0.8),  # Cohen's d, Hedges' g, d_z (Cohen 1988)
    "delta": (0.147, 0.33, 0.474),  # Cliff's delta (Romano et al. 2006)
    "eta": (0.01, 0.06, 0.14),  # eta², omega², epsilon² (Cohen 1988)
}


def magnitude(kind: str, value: float) -> str:
    """The size of |*value*| in words (negligible, small, medium, large; :data:`MAGNITUDES`)."""
    if not math.isfinite(value):
        return ""
    small, medium, large = MAGNITUDES[kind]
    size = abs(value)
    if size >= large:
        return "large"
    if size >= medium:
        return "medium"
    return "small" if size >= small else "negligible"


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    """Standardized mean difference (a − b) over the pooled SD, with Hedges' small-sample
    correction J = 1 − 3 / (4(n₁ + n₂) − 9) (Hedges and Olkin 1985)."""
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return math.nan
    pooled = ((n1 - 1) * np.var(a, ddof=1) + (n2 - 1) * np.var(b, ddof=1)) / (n1 + n2 - 2)
    if pooled <= 0:
        return math.nan
    d = (float(np.mean(a)) - float(np.mean(b))) / math.sqrt(pooled)
    return d * (1 - 3 / (4 * (n1 + n2) - 9))


def cohens_d(x: np.ndarray, mu: float = 0.0) -> float:
    """(mean − *mu*) / SD: the one-sample d, and d_z for paired differences with *mu* = 0."""
    if len(x) < 2:
        return math.nan
    sd = float(np.std(x, ddof=1))
    return (float(np.mean(x)) - mu) / sd if sd > 0 else math.nan


def cliffs_delta(u: float, n1: int, n2: int) -> float:
    """P(a > b) − P(a < b) from the Mann-Whitney U of the first sample: 2U / (n₁n₂) − 1."""
    if not n1 or not n2:
        return math.nan
    return 2 * u / (n1 * n2) - 1


def _sums_of_squares(samples: Sequence[np.ndarray]) -> tuple[float, float, int, int]:
    """(between, within, groups, values)."""
    everything = np.concatenate(samples)
    grand = float(everything.mean())
    between = sum(len(s) * (float(s.mean()) - grand) ** 2 for s in samples)
    within = sum(float(np.sum((s - s.mean()) ** 2)) for s in samples)
    return between, within, len(samples), len(everything)


def eta_squared(samples: Sequence[np.ndarray]) -> float:
    """The share of the variance that lies between the groups."""
    between, within, _k, _n = _sums_of_squares(samples)
    total = between + within
    return between / total if total > 0 else math.nan


def omega_squared(samples: Sequence[np.ndarray]) -> float:
    """eta² less its upward bias: (SSb − (k − 1)·MSw) / (SSt + MSw) (Hays 1963)."""
    between, within, k, n = _sums_of_squares(samples)
    if n <= k:
        return math.nan
    mean_within = within / (n - k)
    total = between + within
    return (between - (k - 1) * mean_within) / (total + mean_within) if total > 0 else math.nan


def epsilon_squared(h: float, n: int) -> float:
    """Kruskal-Wallis effect size H / (n − 1) (Tomczak and Tomczak 2014)."""
    return h / (n - 1) if n > 1 else math.nan
