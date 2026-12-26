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
"""Where a split bar chart's segments stand (``plotdata/colored_bars.py``)."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.table.plotdata.colored_bars import STACKS, WIDTH, place
from chemsuite.apps.table.plotdata.stats import aggregate_series

VALUES = np.array([[2.0, 3.0], [4.0, 1.0]])
COUNTS = np.array([[2, 3], [4, 1]])
SPREAD = np.full((2, 2), np.nan)


def test_grouped_bars_stand_side_by_side_within_their_group() -> None:
    placed = place(VALUES, COUNTS, SPREAD, "grouped")
    assert placed.bottom.tolist() == [[0.0, 0.0], [0.0, 0.0]]
    assert placed.top.tolist() == VALUES.tolist()
    # the two bars of group 0 share its width, in order, and do not overlap
    assert placed.x0[0, 0] >= -WIDTH / 2 and placed.x1[0, 1] <= WIDTH / 2
    assert placed.x1[0, 0] <= placed.x0[0, 1]
    assert placed.x0[1, 0] > 0.5  # group 1 stands around x = 1
    assert placed.share is None


def test_stacked_bars_sit_on_each_other_over_the_full_width() -> None:
    placed = place(VALUES, COUNTS, SPREAD, "stacked")
    assert placed.x0.tolist() == [[-0.4, -0.4], [0.6, 0.6]]
    assert placed.x1.tolist() == [[0.4, 0.4], [1.4, 1.4]]
    assert placed.bottom.tolist() == [[0.0, 2.0], [0.0, 4.0]]
    assert placed.top.tolist() == [[2.0, 5.0], [4.0, 5.0]]


def test_negative_values_stack_downwards() -> None:
    values = np.array([[2.0, -3.0, -1.0]])
    placed = place(values, np.ones((1, 3), dtype=int), np.full((1, 3), np.nan), "stacked")
    assert placed.bottom.tolist() == [[0.0, 0.0, -3.0]]
    assert placed.top.tolist() == [[2.0, -3.0, -4.0]]


def test_a_hundred_percent_stack_gives_each_group_the_same_height() -> None:
    placed = place(VALUES, COUNTS, SPREAD, "percent")
    assert placed.top[:, -1].tolist() == [100.0, 100.0]
    assert placed.share[0].tolist() == [40.0, 60.0]  # 2 and 3 of 5
    assert placed.value.tolist() == VALUES.tolist()  # the summed values are kept for the hover
    assert placed.unshared == 0


def test_a_group_adding_up_to_nothing_is_drawn_empty_and_counted() -> None:
    values = np.array([[2.0, 3.0], [0.0, 0.0]])
    counts = np.array([[2, 3], [0, 0]])
    placed = place(values, counts, np.full((2, 2), np.nan), "percent")
    assert placed.unshared == 1
    assert placed.top[1].tolist() == [0.0, 0.0]


def test_blank_cells_are_flat_and_never_hit() -> None:
    values = np.array([[2.0, np.nan]])
    counts = np.array([[2, 0]])
    placed = place(values, counts, np.full((1, 2), np.nan), "grouped")
    assert placed.top[0, 1] == 0.0
    assert placed.at(float(placed.x0[0, 1] + 0.01), 0.0) is None


def test_a_point_finds_the_segment_it_is_in() -> None:
    placed = place(VALUES, COUNTS, SPREAD, "stacked")
    assert placed.at(0.0, 1.0) == (0, 0)
    assert placed.at(0.0, 4.0) == (0, 1)  # above the first segment, inside the second
    assert placed.at(0.0, 9.0) is None
    assert placed.at(4.0, 1.0) is None


def test_an_unknown_layout_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown bar layout"):
        place(VALUES, COUNTS, SPREAD, "sideways")
    assert set(STACKS) == {"grouped", "stacked", "percent"}


def test_values_are_summed_per_group_and_series() -> None:
    values = np.array([1.0, 3.0, 10.0, np.nan])
    groups = np.array([0, 0, 1, 0])
    series = np.array([0, 0, 1, 1])
    cells = aggregate_series(values, groups, 2, series, 2, "mean")
    assert cells.value[0, 0] == 2.0 and cells.value[1, 1] == 10.0
    assert np.isnan(cells.value[0, 1])  # its only row has no number
    assert cells.count.tolist() == [[2, 0], [0, 1]]
    assert cells.spread[0, 0] == pytest.approx(np.std([1.0, 3.0], ddof=1))


def test_rows_outside_a_group_or_a_series_are_left_out() -> None:
    values = np.array([1.0, 2.0, 4.0])
    cells = aggregate_series(values, np.array([-1, 0, 0]), 1, np.array([0, -1, 0]), 1, "count")
    assert cells.count.tolist() == [[1]] and cells.value.tolist() == [[1.0]]
