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

"""The names printed by drawings."""

from __future__ import annotations

from xml.etree import ElementTree as ET

from chemsuite.apps.extractor.pages.words import Run
from chemsuite.apps.extractor.recognize.names import Heading, beneath, headed, in_scheme


def run(text: str, top: int, left: int) -> Run:
    return Run(text, (top, left, top + 30, left + 16 * len(text)))


def test_a_name_goes_to_the_drawing_it_is_nearest_to() -> None:
    drawings = [(0, 0, 200, 300), (0, 400, 200, 700), (400, 0, 600, 300)]
    runs = [run("12", 220, 140), run("VU6010572, a NAM", 230, 420), run("87%", 210, 540),
            run("K2CO3", 620, 100), run("13a", 540, 20)]  # fmt: skip
    assert beneath(drawings, runs) == ["12", "VU6010572", "13a"]
    for text, top in (
        ("12", 500),
        ("109; pIC50", 220),
        ("Ile768", 220),
    ):  # too far, a note, a residue
        assert beneath(drawings[:1], [run(text, top, 100)]) == [""]


def test_a_patents_headings() -> None:
    text = ET.fromstring("""<description>
        <heading>Example 14</heading><heading>Preparation of Compound 32</heading>
        <p><chemistry id="A"/><chemistry id="B"/> Step A</p><p><chemistry id="C"/></p>
        <heading>EXAMPLE 4</heading><p><chemistry id="D"/>Synthetic Route:</p>
        <heading>4-amino-1H-pyran (Compound 109)</heading><chemistry id="E"/>
        <heading>Compound 5 from Compound 6</heading><chemistry id="F"/>
        <heading>Preparation of Intermediate 9-1-oxo</heading><chemistry id="G"/>
        <heading>Example 7</heading><p>It was made as follows.</p><chemistry id="H"/>
        </description>""")
    assert headed(text, {name: i for i, name in enumerate("ABCDEFGH")}) == {
        0: Heading("32", True), 1: Heading("32", False), 3: Heading("4", True),
        4: Heading("109", True), 6: Heading("Intermediate 9", True)}  # fmt: skip


def test_a_schemes_own_numbers_do_not_count() -> None:
    assert in_scheme("7", "11") == "" and in_scheme("7", "7") == "7"
    assert in_scheme("47b-2", "") == "47b-2"
