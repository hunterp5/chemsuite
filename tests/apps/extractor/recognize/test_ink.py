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

import io

from PIL import Image, ImageDraw

from chemsuite.apps.extractor.recognize.found import Structure
from chemsuite.apps.extractor.recognize.ink import FAR, off_the_ink
from chemsuite.apps.extractor.recognize.read import MARGIN, Reading

DRAWN = [(20, 60), (60, 30), (100, 60), (140, 30)]


def part(places: list[tuple[int, int]]) -> Structure:
    """The chain DRAWN, read as an open end and carbons at *places*."""
    image = Image.new("RGB", (160, 90), "white")
    ImageDraw.Draw(image).line(DRAWN, fill="black", width=3)
    held = io.BytesIO()
    image.save(held, "PNG")
    wide, high = 120 + 2 * MARGIN, 30 + 2 * MARGIN
    where = tuple(((x - 20 + MARGIN) / wide, (y - 30 + MARGIN) / high) for x, y in places)
    bonds = tuple((i, i + 1, 1) for i in range(len(places) - 1))
    read = Reading(("*", *["C"] * (len(places) - 1)), where, bonds, "", 0.9)
    return Structure(0, (0, 0, 90, 160), held.getvalue(), read, marks=1)


def test_a_bond_that_is_not_drawn_shows() -> None:
    assert off_the_ink(part(DRAWN)) < FAR / 2
    assert off_the_ink(part([(20, 60), (25, 20), *DRAWN[1:]])) > FAR


def test_what_is_not_read_has_nothing_to_show() -> None:
    assert off_the_ink(Structure(0, (0, 0, 9, 9), b"")) == 0.0
