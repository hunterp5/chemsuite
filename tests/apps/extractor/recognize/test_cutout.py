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

from chemsuite.apps.extractor.recognize.cutout import cut_out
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
