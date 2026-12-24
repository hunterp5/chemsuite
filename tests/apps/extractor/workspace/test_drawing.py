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

from __future__ import annotations

import json

import pytest

from chemsuite.apps.extractor.workspace.drawing import from_plain, to_plain
from chemsuite.chem.sketch.model import (
    Arrow,
    ArrowKind,
    Atom,
    Bond,
    Group,
    Look,
    Order,
    Plus,
    SGroup,
    Sketch,
    Stereo,
)


def test_a_drawing_comes_back_whole() -> None:
    sketch = Sketch(
        {1: Atom(1 / 3, -2.5, "L", atom_list=("N", "O"), list_not=True),
         2: Atom(0, 1, "R#", rgroup=2, attach=1, enhanced="or1"),
         3: Atom(1, 1, "N", 1, 15, 1, mapping=4, color="#ff0000")},
        {4: Bond(1, 2, Order.DOUBLE, Stereo.EITHER), 5: Bond(2, 3, topology=1),
         6: Bond(1, 3, look=Look.BOLD)},
        12,
        {7: Group("Me", frozenset({3}), 3)},
        {8: Arrow(0, 0, 1, 1, ArrowKind.FAILED)},
        {9: Plus(3, 4)},
        {10: SGroup("MUL", frozenset({1, 2}), frozenset({4}), frozenset({1}), (("LABEL", "n"),),
                    parent=11), 11: SGroup("DAT", frozenset({3}), data="x")},
    )  # fmt: skip
    assert from_plain(json.loads(json.dumps(to_plain(sketch)))) == sketch


@pytest.mark.parametrize("wrong", [
    {"next_id": 9, "atoms": [[1, {"x": 0, "y": 0}]], "bonds": [[2, {"begin": 1, "end": 7}]]},
    {"next_id": 1, "atoms": [[1, {"x": 0, "y": 0}]]},
    {"next_id": 9, "atoms": [["1", {"x": 0, "y": 0}]]},
    {"next_id": 9, "atoms": [[1, {"x": "far", "y": 0}]]},
    {"next_id": 9, "atoms": [[1, {"x": 0, "y": 0, "surprise": 1}]]},
    {"atoms": []},
])  # fmt: skip
def test_a_damaged_drawing_is_refused(wrong) -> None:
    with pytest.raises((ValueError, KeyError, TypeError)):
        from_plain(wrong)
