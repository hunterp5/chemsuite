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

"""The circle a relaxed scan walks, on its own.

It was private to :mod:`~chemsuite.chem.torsions.energy` until GFN2 needed the same circle
(``docs/qm/x4-review.md``), and the whole point of it being shared is that one profile is read
at the same angles whichever method drew it — so it is worth saying here what those angles are,
rather than only through two scans that would each have to be believed.
"""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.chem.torsions import histogram, walk


def test_the_angles_of_a_scan_are_spread_evenly_around_the_circle() -> None:
    assert walk.stride_for(histogram.BINS) == 1, "every bin, nothing to interpolate"
    assert walk.stride_for(36) == 2
    assert walk.stride_for(12) == 6


@pytest.mark.parametrize("points", [0, -4, 7, 5, histogram.BINS + 1])
def test_points_that_do_not_divide_the_circle_are_refused(points) -> None:
    """Every angle visited has to be a bin center, or a profile would be interpolated twice:
    once onto the bins and once off them again."""
    with pytest.raises(ValueError, match="must divide"):
        walk.stride_for(points)


def test_a_sweep_visits_every_angle_once_and_comes_back_where_it_started() -> None:
    forward = walk.around(0, 1, 6)
    assert len(forward) == len(set(forward)) == histogram.BINS // 6
    assert forward[0] == 0
    assert all(0 <= bin_ < histogram.BINS for bin_ in forward)
    assert forward[1] - forward[0] == 6, "stride bins apart"
    backward = walk.around(0, -1, 6)
    assert set(backward) == set(forward), "the same angles, walked the other way"
    assert backward[1] == histogram.BINS - 6, "and it wraps around the circle, not off it"


def test_a_sweep_sets_out_from_an_angle_of_the_scan_and_not_between_two() -> None:
    """Every sweep of one scan has to visit the same set of angles, or the lowest energy at an
    angle would be picked from sweeps that never measured it."""
    stride = walk.stride_for(12)
    first = walk.first_bin(37.0, 0.0, stride)
    assert first % stride == 0
    assert set(walk.around(first, 1, stride)) == set(walk.around(first, -1, stride))
    turned = walk.first_bin(37.0, 90.0, stride)
    assert set(walk.around(turned, 1, stride)) == set(walk.around(first, 1, stride))


def test_the_sweeps_of_a_scan_are_one_per_start_per_direction() -> None:
    stride = walk.stride_for(12)
    assert len(walk.sweeps_for(0.0, (0.0,), stride, both_ways=False)) == 1
    assert len(walk.sweeps_for(0.0, (0.0,), stride, both_ways=True)) == 2
    assert len(walk.sweeps_for(0.0, (0.0, 90.0), stride, both_ways=True)) == 4
    every = walk.sweeps_for(0.0, (0.0, 90.0), stride, both_ways=True)
    assert all(len(sweep) == 12 for sweep in every), "12 points is 12 angles a sweep"


def test_the_angles_visited_are_spread_over_the_ones_that_were_not() -> None:
    stride = walk.stride_for(histogram.BINS // 4)  # every fourth bin
    scanned = {bin_: float(bin_) for bin_ in range(0, histogram.BINS, 4)}
    spread = walk.filled(scanned, stride)
    assert len(spread) == histogram.BINS
    for bin_, value in scanned.items():
        assert spread[bin_] == pytest.approx(value), "a visited angle keeps its own energy"
    assert spread[1] == pytest.approx(1.0), "and the gap between two is interpolated across"


def test_nothing_is_interpolated_when_every_angle_was_visited() -> None:
    scanned = {bin_: float(bin_) for bin_ in range(histogram.BINS)}
    assert np.array_equal(walk.filled(scanned, 1), np.arange(histogram.BINS, dtype=float))


def test_the_gap_between_the_last_angle_and_the_first_is_closed_around_the_circle() -> None:
    """A profile is a loop: 355° and 5° are neighbors, and the interpolation has to know it."""
    stride = walk.stride_for(histogram.BINS // 2)
    scanned = {0: 0.0, 2: 0.0, histogram.BINS - 2: 10.0}
    scanned.update({bin_: 0.0 for bin_ in range(4, histogram.BINS - 2, 2)})
    spread = walk.filled(scanned, stride)
    assert spread[histogram.BINS - 1] == pytest.approx(5.0), "halfway between 10 and 0, wrapped"


def test_the_lowest_energy_found_at_each_angle_is_the_one_kept() -> None:
    """More sweeps can only lower a profile: one of them drags a trapped neighbor around and
    leaves a step behind, and the other walked past that angle before it was trapped."""
    one = np.array([5.0, 1.0, 9.0, 1.0] * (histogram.BINS // 4))
    two = np.array([1.0, 7.0, 1.0, 7.0] * (histogram.BINS // 4))
    found = walk.lowest([one, two], ceiling=100.0)
    assert found.min() == 0.0, "a profile is read above its own lowest point"
    assert found.max() == pytest.approx(0.0), "every angle had a sweep that found 1.0"
    uneven = walk.lowest([one], ceiling=100.0)
    assert uneven.max() == pytest.approx(8.0), "9 above the 1 the same sweep found"


def test_a_clash_is_drawn_flat_rather_than_squashing_the_rest_of_the_curve() -> None:
    row = np.zeros(histogram.BINS)
    row[0] = 500.0
    found = walk.lowest([row], ceiling=20.0)
    assert found[0] == pytest.approx(20.0)
    assert found[1:].max() == pytest.approx(0.0)
