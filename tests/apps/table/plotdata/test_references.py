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
"""Reference lines and bands: what is saved, and where they stand."""

from __future__ import annotations

import pytest

from chemsuite.apps.table.plotdata.references import MOST, Reference, references


def test_state_round_trip() -> None:
    found = (Reference("y", 7, None, "Potent", "green"), Reference("x", 200, 500, "", "blue"))
    assert references([r.state() for r in found]) == found


@pytest.mark.parametrize(
    "damaged",
    [
        "junk",
        {"axis": "z", "low": 1},
        {"axis": "y"},
        {"axis": "y", "low": "1"},
        {"axis": "y", "low": float("inf")},
        {"axis": "y", "low": 3, "high": 2},
        {"axis": ["y"], "low": 3},
    ],
)
def test_damage_is_left_out(damaged) -> None:
    good = Reference("y", 1)
    assert references([damaged, good.state()]) == (good,)
    assert references(damaged) == ()


def test_odd_notes_and_colors_and_far_too_many() -> None:
    (one,) = references([{"axis": "y", "low": 1, "note": 5, "color": ["red"]}])
    assert one == Reference("y", 1)
    assert len(references([Reference().state()] * 200)) == MOST


def test_on_a_log_axis() -> None:
    assert Reference("y", 100).drawn(True) == (2, None)
    assert Reference("y", 10, 1000).drawn(True) == (1, 3)
    assert Reference("y", 0).drawn(True) is None
    low, high = Reference("y", 0, 10).drawn(True)  # from the bottom of any axis
    assert low < -100 and high == 1
    assert Reference("y", -2, -1).drawn(True) is None
    assert Reference("y", -2, -1).drawn(False) == (-2, -1)
