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
"""Replicates summed up for error bars: which rows are measurements of the same thing, their mean
and how far they spread."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

#: the spreads worked out over replicates; "column" takes each row's own from a column
SPREADS = {"sd": "SD", "sem": "SEM", "ci": "95% CI"}
ERROR_BARS = {**SPREADS, "column": "From Column"}
CONFIDENCE = 0.95


@dataclass(frozen=True)
class Replicates:
    """Groups of rows. A half-width is NaN for a group of one, which has no spread."""

    group: np.ndarray  # each row's group
    first: np.ndarray  # each group's first row
    n: np.ndarray
    x: np.ndarray  # the means
    y: np.ndarray
    dx: np.ndarray  # half the length of the bars
    dy: np.ndarray

    def mean(self, values: np.ndarray) -> np.ndarray:
        """Each group's mean of *values* (one per row), over those that are numbers."""
        ok = np.isfinite(values)
        group, size = self.group[ok], len(self.n)
        sums = np.bincount(group, weights=values[ok], minlength=size)
        count = np.bincount(group, minlength=size)
        return np.where(count > 0, sums / np.maximum(count, 1), np.nan)

    def alike(self, values: np.ndarray) -> np.ndarray:
        """Whether all of a group's *values* are the same, for each group."""
        same = values[self.first][self.group] == values
        return np.bincount(self.group, weights=same, minlength=len(self.n)) == self.n


def half_width(sd: np.ndarray, n: np.ndarray, how: str) -> np.ndarray:
    """Half the length of an error bar on a mean of *n* values with standard deviation *sd*."""
    if how not in SPREADS:
        raise ValueError(f"unknown spread {how!r}")
    if how == "sd":
        return sd
    sem = sd / np.sqrt(n)
    if how == "sem":
        return sem
    from scipy.special import stdtrit

    return stdtrit(np.maximum(n - 1, 1), 0.5 + CONFIDENCE / 2) * sem


def replicates(
    x: np.ndarray, y: np.ndarray, keys: Sequence[np.ndarray], how: str, *, same_x: bool
) -> Replicates:
    """The rows alike in every one of *keys* (codes, one per row) and, with *same_x*, in X, as
    groups. *x* and *y* are finite. With *same_x* there is no spread in X."""
    group = np.zeros(len(x), dtype=np.int64)
    for key in (*keys, *((x,) if same_x else ())):
        codes = np.unique(key, return_inverse=True)[1]
        group = np.unique(group * (len(x) + 1) + codes, return_inverse=True)[1]
    _, first, n = np.unique(group, return_index=True, return_counts=True)
    size = len(n)

    def summed(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        mean = np.bincount(group, weights=values, minlength=size) / n
        off = np.bincount(group, weights=(values - mean[group]) ** 2, minlength=size)
        sd = np.where(n > 1, np.sqrt(off / np.maximum(n - 1, 1)), np.nan)
        return mean, half_width(sd, n, how)

    mean_y, dy = summed(y)
    mean_x, dx = (x[first], np.full(size, np.nan)) if same_x else summed(x)
    return Replicates(group, first, n, mean_x, mean_y, dx, dy)
