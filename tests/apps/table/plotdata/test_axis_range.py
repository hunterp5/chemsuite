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
"""What an axis runs between, and how it writes its numbers."""

from __future__ import annotations

import pytest

from chemsuite.apps.table.plotdata.axis_range import AxisLook, write_number


def test_nothing_typed_follows_the_data() -> None:
    assert AxisLook().span((1, 5), False) is None
    assert AxisLook(reverse=True).span((1, 5), False) is None


def test_typed_ends() -> None:
    assert AxisLook(2, 8).span((0, 100), False) == (2, 8)
    assert AxisLook(1, 1000).span(None, True) == (0, 3)


def test_an_open_end_has_room_past_the_data() -> None:
    assert AxisLook(low=0).span((2, 10), False) == pytest.approx((0, 10.4))
    assert AxisLook(high=20).span((2, 10), False) == pytest.approx((1.6, 20))
    low, high = AxisLook(low=50).span((2, 10), False)  # beyond all the data
    assert low == 50 < high
    low, high = AxisLook(high=-5).span((2, 10), False)
    assert low < high == -5


def test_what_cannot_be_drawn_is_not_typed() -> None:
    assert AxisLook(-1, 0).span((0, 2), True) is None
    assert AxisLook(5, 5).span((0, 2), False) is None
    assert "above zero" in AxisLook(low=0).problem(True)
    assert AxisLook(low=0).problem(False) == ""
    assert "below its end" in AxisLook(3, 2).problem(False)


def test_state_round_trip_and_damage() -> None:
    look = AxisLook(1, None, True, "percent")
    assert AxisLook.from_state(look.state()) == look
    damaged = {"low": "x", "high": float("nan"), "reverse": 1, "numbers": ["2"]}
    assert AxisLook.from_state(damaged) == AxisLook.from_state(None) == AxisLook()


@pytest.mark.parametrize(
    ("value", "numbers", "text"),
    [
        (1234.5, "0", "1234"),
        (2.5, "2", "2.50"),
        (-0.0000001, "1", "0.0"),
        (12345.5, "thousands", "12,345.5"),
        (1000, "thousands", "1,000"),
        (1500, "scientific", "1.5×10³"),
        (0.002, "scientific", "2×10⁻³"),
        (0, "scientific", "0"),
        (0.30000000000000004, "percent", "30%"),
    ],
)
def test_numbers(value, numbers, text) -> None:
    assert write_number(value, numbers) == text
