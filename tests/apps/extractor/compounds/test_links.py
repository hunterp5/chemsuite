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

"""Structures, table rows and values brought together."""

from __future__ import annotations

from chemsuite.apps.extractor.compounds.links import Links
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.tables.table import WHOLE, Cell, Row, Table


def structure(place: int, at: int = 0, **more) -> Structure:
    return Structure(place, (at, 0, at + 9, 9), b"", **more)


def test_a_row_names_its_structure_and_gives_its_values() -> None:
    table = Table(
        3,
        "Table 1",
        ("Compound", "Structure", "IC50", ""),
        (
            Row(
                "8",
                (
                    Cell("8"),
                    Cell(drawn=((3, 0),)),
                    Cell(">5", (1, 2, 3, 4), 0.6),
                    Cell(drawn=((3, 1),)),
                ),
            ),
            Row("9", (Cell("9"), Cell(drawn=((3, 2),)), Cell("7"), Cell())),
        ),
    )
    later = Table(3, "Table 2", ("Cpd", "LogD"), (Row("8", (Cell("8"), Cell("2.1"))),))
    found = Findings(
        (structure(3, 0), structure(3, 20), structure(3, 40, marks=1), structure(4, name="8")),
        tables=(table, later),
    )
    links = Links(found)
    assert [links.name(i) for i in range(4)] == ["8", "", "", "8"]
    assert links.part(2) == "Structure of 9" and links.part(1) == ""
    values = links.values("Compound 8".removeprefix("Compound "))
    assert [(v.head, v.text, v.key) for v in values] == [
        ("IC50", ">5", (3, 0, 0, 2)),
        ("LogD", "2.1", (3, 1, 0, 1)),
    ]
    assert values[0].box == (1, 2, 3, 4) and links.values("") == [] == links.values("77")
    assert links.labels == ["8", "9"]


def test_what_stands_under_an_r_is_a_part() -> None:
    table = Table(
        0,
        "",
        ("Compound", "R¹", "IC50"),
        (Row("1", (Cell("1"), Cell(drawn=((0, 1),)), Cell("3"))),),
        over=((0, 0),),
    )
    links = Links(Findings((structure(0), structure(0, 20)), tables=(table,)))
    assert links.part(0) == "Scaffold" and links.part(1) == "R¹ of 1"
    assert links.name(0) == links.name(1) == ""


def test_a_patents_drawing_of_several_molecules_is_no_compound() -> None:
    table = Table(
        0,
        "",
        ("Compound", "Structure"),
        (
            Row("1", (Cell("1"), Cell(drawn=((5, WHOLE),)))),
            Row("2", (Cell("2"), Cell(drawn=((6, WHOLE),)))),
        ),
    )
    links = Links(Findings((structure(5), structure(6), structure(6, 20)), tables=(table,)))
    assert [links.name(i) for i in range(3)] == ["1", "", ""]
