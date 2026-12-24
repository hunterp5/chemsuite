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

from dataclasses import replace

from chemsuite.apps.extractor.compounds.join import Joiner
from chemsuite.apps.extractor.compounds.links import Links
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.recognize.read import Reading
from chemsuite.apps.extractor.tables.table import Cell, Row, Table
from chemsuite.chem.sketch import convert
from tests.apps.extractor.compounds.test_join import drawing, same
from tests.apps.extractor.made import figured, png


def one(top: int, name: str = "", ends: int = 1, left: int = 10) -> Structure:
    """A drawing with *ends* open positions, whose top edge is at *top*."""
    labels = ("C", *("*",) * ends)
    places = tuple((0.0, float(i)) for i in range(len(labels)))
    reading = Reading(labels, places, ((0, 1, 1),), "C" + "(*)" * ends, 0.9)
    return Structure(0, (top, left, top + 50, left + 90), png(), reading, name=name)


def figures(*ones: Structure, tables: tuple[Table, ...] = ()) -> list[Table]:
    """The tables the figures of a page make, as Links works them out."""
    links = Links(Findings(ones, frozenset({0}), tables))
    return list(links.tables[links.own :])


def test_a_scaffold_over_numbered_fragments_is_read_as_a_table() -> None:
    (table,) = figures(one(0), one(100, "20"), one(100, "21", left=110))
    assert [row.label for row in table.rows] == ["20", "21"]
    assert table.over == ((0, 0),) and table.place == 0
    assert [cell.drawn for row in table.rows for cell in row.cells] == [((0, 1),), ((0, 2),)]


def test_the_fragments_are_put_on_the_scaffold() -> None:
    found = figured()
    made = Joiner(Links(found)).joined(
        [drawing("*CC"), drawing("*Cl"), drawing("*F")].__getitem__, {}
    )
    assert {made.label: made.smiles for made in made} == {
        "1": convert.to_smiles(convert.from_text("CCCl")),
        "2": convert.to_smiles(convert.from_text("CCF")),
    }
    assert all(made.figure for made in made)
    assert same(made[0], "CCCl")


def test_a_fragment_is_a_part_and_not_a_compound_of_its_own() -> None:
    links = Links(figured())
    assert links.part(1) == "Part of 1" and links.part(2) == "Part of 2"
    assert links.part(0) == "Scaffold"
    assert links.name(1) == "" and links.name(2) == ""


def test_the_values_of_the_page_s_table_still_belong_to_the_compound() -> None:
    links = Links(figured())
    assert [(value.head, value.text) for value in links.values("1")] == [("IC50 (nM)", "5")]


def test_an_open_position_read_from_an_r_label_still_counts() -> None:
    """The scaffold of a real figure had its open position printed as an R, so no label of the
    reading is a ``*`` though its SMILES has one. Counting labels missed it and read no figure."""
    lettered = replace(
        one(0), reading=Reading(("C", "C"), ((0.0, 0.0), (0.0, 1.0)), ((0, 1, 1),), "*CC", 0.9)
    )
    (table,) = figures(lettered, one(100, "20"), one(100, "21", left=110))
    assert [row.label for row in table.rows] == ["20", "21"]


def test_two_drawings_could_be_the_scaffold_so_none_is() -> None:
    assert figures(one(0), one(0, left=200), one(100, "20"), one(100, "21", left=110)) == []


def test_a_scaffold_with_two_open_positions_is_left_alone() -> None:
    assert figures(one(0, ends=2), one(100, "20"), one(100, "21", left=110)) == []


def test_one_fragment_alone_is_not_a_figure() -> None:
    assert figures(one(0), one(100, "20")) == []


def test_a_scaffold_must_stand_over_its_fragments() -> None:
    assert figures(one(100), one(0, "20"), one(0, "21", left=110)) == []


def test_a_whole_drawing_beside_the_figure_is_no_fragment_of_it() -> None:
    """An article prints finished compounds next to the scaffold it varies; they are compounds of
    their own, and leaving them out is not a reason to let the figure be."""
    (table,) = figures(one(0), one(100, "20"), one(100, "21", left=110), one(100, "22", ends=0))
    assert [row.label for row in table.rows] == ["20", "21"]


def test_what_a_table_already_has_is_not_taken_for_a_figure() -> None:
    table = Table(0, "Table 1", ("Compound", "R"),
                  (Row("20", (Cell("20"), Cell(drawn=((0, 1),)))),
                   Row("21", (Cell("21"), Cell(drawn=((0, 2),))))), ((0, 0),))  # fmt: skip
    assert figures(one(0), one(100, "20"), one(100, "21", left=110), tables=(table,)) == []


def test_a_figure_leaves_the_keys_of_the_document_s_own_tables_alone() -> None:
    found = figured()
    alone = replace(found, structures=found.structures[:1])
    assert [v.key for v in Links(found).values("1")] == [v.key for v in Links(alone).values("1")]
