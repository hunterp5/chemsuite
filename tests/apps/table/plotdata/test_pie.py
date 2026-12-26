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
"""A pie's slices (``plotdata/pie.py``)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from chemsuite.apps.table.plotdata.pie import START, slices

LABELS = ["a", "b", "c"]
VALUES = np.array([50.0, 25.0, 25.0])


def test_the_slices_take_their_share_of_the_whole_circle() -> None:
    drawn = slices(LABELS, VALUES)
    assert drawn.shares.tolist() == [0.5, 0.25, 0.25]
    assert drawn.spans.sum() == pytest.approx(-2 * math.pi)  # the whole turn, clockwise
    assert drawn.starts[0] == pytest.approx(START)  # the first slice begins at the top
    assert drawn.problem == ""


def test_a_point_finds_the_slice_it_lies_in() -> None:
    drawn = slices(LABELS, VALUES)
    assert drawn.at(0.5, 0.5) == 0  # clockwise from the top: the first half
    assert drawn.at(-0.5, -0.5) == 1
    assert drawn.at(-0.5, 0.5) == 2
    assert drawn.at(2.0, 0.0) is None  # outside the circle


def test_a_donut_is_hollow_in_the_middle() -> None:
    drawn = slices(LABELS, VALUES)
    assert drawn.at(0.1, 0.1) == 0
    assert drawn.at(0.1, 0.1, hole=0.5) is None  # the same point, inside the hole
    assert drawn.at(0.5, 0.5, hole=0.5) == 0


def test_a_negative_value_leaves_the_pie_undrawn_with_a_reason() -> None:
    drawn = slices(LABELS, np.array([5.0, -1.0, 2.0]))
    assert "parts of a whole" in drawn.problem
    assert len(drawn.starts) == 0


def test_values_adding_up_to_nothing_draw_nothing() -> None:
    drawn = slices(LABELS, np.zeros(3))
    assert drawn.problem == "" and len(drawn.starts) == 0


def test_a_blank_group_takes_no_angle() -> None:
    drawn = slices(LABELS, np.array([3.0, np.nan, 1.0]))
    assert drawn.shares.tolist() == [0.75, 0.0, 0.25]
    assert drawn.spans[1] == 0.0
    # three quarters of the circle belong to "a", and the empty slice holds no point at all
    assert drawn.at(-0.5, -0.5) == 0
    assert drawn.at(-0.5, 0.5) == 2
