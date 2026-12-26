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
"""Smooth density and contour levels (``plotdata/contours.py``)."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.table.plotdata.contours import (
    SHARES,
    STYLES,
    drawn_contours,
    enclosed_by,
    levels,
    shades,
    smooth,
)
from chemsuite.apps.table.plotdata.stats import density_grid


@pytest.fixture
def density():
    """A Gaussian cloud of 20,000 points, counted on a grid and smoothed."""
    rng = np.random.default_rng(11)
    x, y = rng.normal(0, 1, 20_000), rng.normal(0, 1, 20_000)
    grid = density_grid(x, y, bins=60)
    return smooth(grid.counts)


def test_each_level_encloses_its_share_of_the_points(density) -> None:
    total = density.sum()
    for share, level in levels(density):
        inside = density[density >= level].sum() / total
        assert inside == pytest.approx(share, abs=0.02)


def test_the_contours_are_ordered_and_the_tightest_has_the_highest_level(density) -> None:
    found = levels(density)
    assert [share for share, _level in found] == list(SHARES)
    assert found[0][1] < found[-1][1]  # 90% sits at a lower density than 10%


def test_a_flat_or_empty_surface_gets_no_contours() -> None:
    assert levels(np.zeros((10, 10))) == []
    flat = levels(np.ones((10, 10)))
    assert len(flat) <= 1  # every cell has the same density: one level at most


def test_smoothing_keeps_the_points_it_spreads() -> None:
    counts = np.zeros((20, 20))
    counts[10, 10] = 100.0
    spread = smooth(counts)
    assert spread.sum() == pytest.approx(100.0, rel=1e-6)
    assert spread[10, 10] < 100.0 and spread[10, 11] > 0.0


def test_a_cell_says_which_contour_holds_it(density) -> None:
    found = levels(density)
    assert enclosed_by(float(density.max()), found) == min(SHARES)  # the peak is in the tightest
    assert enclosed_by(0.0, found) is None
    assert enclosed_by(found[0][1], found) == max(SHARES)


def test_each_style_says_what_it_draws() -> None:
    assert set(STYLES) == {"cells", "smooth", "contours", "smooth_contours"}
    assert [shades(k) for k in STYLES] == [True, True, False, True]
    assert [drawn_contours(k) for k in STYLES] == [False, False, True, True]
    with pytest.raises(ValueError, match="unknown density style"):
        shades("blobs")


def test_a_share_outside_zero_to_one_is_refused(density) -> None:
    with pytest.raises(ValueError, match="above 0 and below 1"):
        levels(density, (1.5,))
