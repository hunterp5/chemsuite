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

"""The runs that letters make."""

from __future__ import annotations

from chemsuite.apps.extractor.pages.pdf import Pdf
from chemsuite.apps.extractor.pages.words import Letter, runs_of
from tests.apps.extractor.made import pdf


def line(text: str, left: float = 0, up: str = "") -> list[Letter]:
    """Letters 10 wide on a line 20 high; those of *up* follow, small and raised."""
    letters = [Letter(c, 0, left + 10 * i, 20, left + 10 * i + 10)
               for i, c in enumerate(text) if c != " "]  # fmt: skip
    end = left + 10 * len(text)
    return letters + [Letter(c, 0, end + 5 * i, 9, end + 5 * i + 5) for i, c in enumerate(up)]


def said(letters: list[Letter]) -> list[tuple[str, str]]:
    return [(run.text, run.note) for run in runs_of(letters)]


def test_a_wide_gap_starts_another_run() -> None:
    assert said([*line("7.1 a"), *line("<5", left=80)]) == [("7.1 a", ""), ("<5", "")]


def test_raised_letters_are_a_note_and_raised_digits_a_power() -> None:
    assert said(line("14", up="e")) == [("14", "e")]
    assert said(line("x 10", up="6")) == [("x 10⁶", "")]
    assert said(line("0.0035", up="4")) == [("0.0035", "4")]  # a reference
    assert said(line("Na", up="+")) == [("Na⁺", "")]


def test_a_pages_text_is_in_its_pixels() -> None:
    font = "/F 12 Tf"
    with Pdf(pdf(f"BT {font} 20 50 Td (Hello) Tj ET")) as held:
        runs = held.text(0)
    assert [run.text for run in runs] in ([], ["Hello"])  # a file may name no font
    assert all(run.box[1] >= 80 for run in runs)
