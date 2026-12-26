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
"""A waterfall's order (``plotdata/waterfall.py``)."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.table.plotdata.waterfall import ORDERS, rank

OIDS = np.array([10, 11, 12, 13])
VALUES = np.array([2.0, 8.0, np.nan, 5.0])


def test_the_highest_value_comes_first_and_blanks_are_left_out() -> None:
    ranked = rank(OIDS, VALUES)
    assert ranked.oids.tolist() == [11, 13, 10]
    assert ranked.values.tolist() == [8.0, 5.0, 2.0]
    assert ranked.left_out == 1 and len(ranked) == 3
    assert ranked.ranks.tolist() == [0.0, 1.0, 2.0]


def test_the_lowest_value_comes_first_the_other_way_round() -> None:
    ranked = rank(OIDS, VALUES, "low")
    assert ranked.values.tolist() == [2.0, 5.0, 8.0]
    assert set(ORDERS) == {"high", "low"}


def test_rows_of_equal_value_keep_the_table_order() -> None:
    oids = np.array([1, 2, 3, 4])
    ranked = rank(oids, np.array([5.0, 5.0, 9.0, 5.0]))
    assert ranked.oids.tolist() == [3, 1, 2, 4]


def test_the_bars_stand_on_the_baseline() -> None:
    ranked = rank(OIDS, VALUES, "high", baseline=6.0)
    assert ranked.bottom.tolist() == [6.0, 6.0, 6.0]
    assert ranked.top.tolist() == [8.0, 5.0, 2.0]  # the last two hang below it
    assert ranked.at(1.0, 5.5) == 1  # inside the bar that hangs from 6 to 5
    assert ranked.at(1.0, 7.0) is None


def test_a_point_beside_or_beyond_the_bars_hits_nothing() -> None:
    ranked = rank(OIDS, VALUES)
    assert ranked.at(0.0, 4.0) == 0
    assert ranked.at(0.5, 4.0) is None  # in the gap between two bars
    assert ranked.at(9.0, 4.0) is None
    assert ranked.at(0.0, -1.0) is None


def test_an_unknown_order_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown waterfall order"):
        rank(OIDS, VALUES, "sideways")
