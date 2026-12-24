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

"""What is done to text around the networks that read it."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.extractor.recognize import letters


def ink(*boxes: tuple[int, int, int, int]) -> np.ndarray:
    dark = np.zeros((120, 600), bool)
    for top, left, low, right in boxes:
        dark[top:low, left:right] = True
    return dark


def test_a_line_is_cut_at_wide_gaps_only() -> None:
    word = [(20, x, 44, x + 14) for x in (20, 38, 60)]
    far = [(20, 200, 44, 214)]
    cut = letters._pieces(ink(*word, *far), (10, 10, 54, 230))
    assert cut == [(10, 14, 54, 80), (10, 194, 54, 220)]
    assert letters._pieces(ink((30, 20, 34, 40)), (10, 10, 54, 60)) == []  # a dash


def test_rules_are_no_text() -> None:
    dark = ink((60, 0, 63, 600), (20, 300, 50, 312))
    found = letters.rules(dark)
    assert found[61, 5] and not found[20:50].any()


def test_letters_raised_after_a_number_are_a_note() -> None:
    dark = ink((20, 20, 44, 32), (20, 36, 44, 48), (16, 52, 30, 60))
    assert letters._without_note("14e", dark, (10, 10, 54, 70)) == ("14", "e")
    level = ink((20, 20, 44, 32), (20, 36, 44, 48), (30, 52, 44, 60))
    assert letters._without_note("14e", level, (10, 10, 54, 70)) == ("14e", "")


def test_a_dash_alone_is_a_value() -> None:
    (found,) = letters._dashes(ink((50, 100, 53, 120), (20, 300, 23, 320), (10, 325, 40, 335)), [])
    assert found.text == "-" and found.box[1] == 100
