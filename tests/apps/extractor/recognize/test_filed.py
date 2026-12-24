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

import numpy as np
from PIL import ImageDraw

from chemsuite.apps.extractor.recognize.filed import molecules
from tests.apps.extractor.made import POINT, chemdraw, drawn, zigzag

ONE, OTHER = zigzag(20, 20, 4), zigzag(120, 60, 6)


def test_each_molecule_is_cut_out_with_its_smiles() -> None:
    found = molecules(np.asarray(drawn(ONE, OTHER)), chemdraw(OTHER, ONE))
    assert [f.smiles for f in found] == ["CCCC", "CCCCCC"]
    for one, chain in zip(found, (ONE, OTHER), strict=True):
        assert abs(one.cutout.box[1] - chain[0][0] * POINT) < 6
        assert abs(one.cutout.box[3] - chain[-1][0] * POINT) < 6


def test_what_stands_apart_from_a_molecule_is_not_in_its_cut_out() -> None:
    picture = drawn(ONE)
    ImageDraw.Draw(picture).rectangle((100, 300, 130, 330), fill="black")  # a compound number
    (found,) = molecules(np.asarray(picture), chemdraw(ONE))
    assert found.cutout.box[2] < 200


def test_the_file_may_be_drawn_smaller_and_elsewhere() -> None:
    small = [(5 + 0.8 * x, 9 + 0.8 * y) for x, y in ONE]
    (found,) = molecules(np.asarray(drawn(ONE)), chemdraw(small))
    assert found.smiles == "CCCC"


def test_a_file_of_another_drawing_or_none_is_no_help() -> None:
    square = [(20, 20), (60, 20), (60, 60), (20, 60)]
    assert molecules(np.asarray(drawn(square)), chemdraw(zigzag(20, 20, 9))) == []
    assert molecules(np.asarray(drawn(ONE)), b"junk") == []
    assert molecules(np.asarray(drawn(ONE)), chemdraw()) == []


def test_two_wavy_bonds_to_bare_ends_are_an_attachment_point() -> None:
    x, y = ONE[0]
    tips = [(x, y - 14.4), (x, y + 14.4)]
    marked = np.asarray(drawn(ONE, [tips[0], ONE[0], tips[1]]))
    assert molecules(marked, chemdraw(ONE, waves=tips))[0].smiles == "*CCC"
    assert molecules(marked, chemdraw(ONE, waves=tips[:1]))[0].smiles == "CCCCC"
