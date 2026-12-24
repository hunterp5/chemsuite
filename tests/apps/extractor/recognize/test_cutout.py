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
from PIL import Image, ImageDraw

from chemsuite.apps.extractor.recognize.cutout import cut_out, molecule
from chemsuite.apps.extractor.recognize.detect import Region


def region(top: int, left: int, low: int, right: int) -> Region:
    return Region((top, left, low, right), np.ones((low - top, right - left), bool))


def page(*lines) -> np.ndarray:
    picture = Image.new("RGB", (1000, 800), "white")
    pen = ImageDraw.Draw(picture)
    for line in lines:
        pen.line(line, fill="black", width=3)
    return np.asarray(picture)


ONE = [(100, 200), (150, 230), (200, 200), (250, 230)]
OTHER = [(100, 400), (150, 430), (200, 400), (250, 430)]


def test_a_rough_region_grows_to_the_whole_drawing_and_to_nothing_else() -> None:
    (found,) = cut_out(page(ONE, OTHER), [region(195, 130, 235, 220)])
    top, left, low, right = found.box
    assert abs(left - 98) <= 6 and abs(right - 252) <= 6 and top < 200 and low < 240
    assert (found.picture < 100).any()


def test_two_regions_on_one_drawing_give_it_once_and_rows_are_in_order() -> None:
    regions = [region(395, 100, 435, 250), region(195, 100, 235, 250), region(195, 110, 235, 240)]
    found = cut_out(page(ONE, OTHER), regions)
    assert [f.box[0] < 300 for f in found] == [True, False]


def test_a_tables_rules_do_not_join_its_drawings() -> None:
    # a rule between the two rows and an upright one beside them, each touching both drawings
    ruled = page(ONE, OTHER, [(60, 232), (400, 232)], [(60, 398), (400, 398)],
                 [(60, 232), (60, 398)])  # fmt: skip
    found = cut_out(ruled, [region(195, 100, 235, 250), region(395, 100, 435, 250)])
    assert len(found) == 2
    assert all(f.box[1] > 60 and f.box[3] < 300 for f in found)


def test_a_number_that_stands_alone_is_not_the_molecule() -> None:
    ink = np.zeros((200, 200), bool)
    ink[100:103, 20:120] = True  # bonds
    ink[95:110, 126:138] = True  # an atom's letter beside them
    ink[40:60, 60:70] = True  # a number over them
    found = molecule(ink)
    assert found[ink][-1] and found[100, 130] and not found[40:60, 60:70].any()
    assert not molecule(np.zeros((9, 9), bool)).any()


def test_a_rule_as_long_as_the_drawings_it_joined_parts_them() -> None:
    # PMC12833870's Table 2: a short rule between two cells, found as one drawing with both
    lines = [ONE, [(90, 246), (260, 246)], [(100, 260), (150, 290), (200, 260), (250, 290)]]
    picture = page(*lines)
    found = cut_out(picture, [region(195, 85, 295, 265)])
    assert len(found) == 2 and found[0].box[2] < 246 < found[1].box[0]
    for one in found:
        top, left, low, right = one.box
        assert (one.picture == picture[top:low, left:right]).all()


def test_a_long_bond_of_a_drawing_is_not_a_rule() -> None:
    joined = page([(100, 200), (300, 200)], [(100, 200), (100, 240)], [(300, 200), (300, 240)])
    (found,) = cut_out(joined, [region(195, 95, 245, 305)])
    assert found.box[2] - found.box[0] > 40
