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
"""The outline of a violin: the smoothed density of a group's values (a Gaussian kernel with
Scott's bandwidth, as ``scipy.stats.gaussian_kde``), between its lowest and highest value."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

LEAST_VALUES = 5  # fewer have no shape worth drawing
STEPS = 1024  # the values are counted on a grid this fine, then smoothed
POINTS = 129  # along the outline
REACH = 4.0  # the kernel's half width, in bandwidths


@dataclass(frozen=True)
class Violin:
    at: np.ndarray  # rising, from the lowest value to the highest
    density: np.ndarray  # its area is that of the values, less what was cut off beyond them

    def widths(self) -> np.ndarray:
        """The outline's half width at each point, 1 at the widest."""
        return self.density / self.density.max()

    def holds(self, y: float, away: float) -> bool:
        """Whether a point is inside, *away* from the middle as a share of the half width."""
        return bool(self.at[0] <= y <= self.at[-1]) and away <= np.interp(y, self.at, self.widths())


def violin(values: np.ndarray) -> Violin | None:
    """The outline for *values*, or None when they are too few or all the same."""
    finite = values[np.isfinite(values)]
    if len(finite) < LEAST_VALUES:
        return None
    low, high = float(finite.min()), float(finite.max())
    spread = float(finite.std(ddof=1))
    if not high > low or not spread > 0:
        return None
    bandwidth = spread * len(finite) ** -0.2
    step = (high - low) / (STEPS - 1)
    place = (finite - low) / step
    left = np.minimum(place.astype(np.int64), STEPS - 2)
    share = place - left  # each value is split between the two grid points beside it
    counts = np.bincount(left, 1 - share, STEPS) + np.bincount(left + 1, share, STEPS)
    reach = max(int(np.ceil(REACH * bandwidth / step)), 1)
    offsets = np.arange(-reach, reach + 1) * step / bandwidth
    kernel = np.exp(-0.5 * offsets**2)
    smooth = np.convolve(counts, kernel)[reach : reach + STEPS]
    smooth /= len(finite) * bandwidth * np.sqrt(2 * np.pi)
    grid = np.linspace(low, high, STEPS)
    at = np.linspace(low, high, POINTS)
    return Violin(at, np.interp(at, grid, smooth))
