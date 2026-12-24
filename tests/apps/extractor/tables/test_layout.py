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

"""Tables put together from where things stand on a page."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.extractor.pages.words import Run
from chemsuite.apps.extractor.tables.layout import Page, tables_on
from chemsuite.apps.extractor.tables.table import label_in


def run(text: str, top: int, left: int) -> Run:
    return Run(text, (top, left, top + 30, left + 16 * len(text)))


def page(*runs: Run, drawings=()) -> Page:
    return Page(4, (2000, 1600), runs, drawings, np.zeros((2000, 1600), bool))


HEAD = (
    run("Table 1. Potency", 100, 100),
    run("Compound", 200, 100),
    run("IC50 (nM)", 200, 700),
    run("LE", 200, 1200),
)


def rows(tables) -> list[tuple]:
    return [(row.label, *(cell.text for cell in row.cells[1:])) for row in tables[0].rows]


def test_rows_and_columns() -> None:
    body = [
        run(t, 300 + 100 * i, x)
        for i, line in enumerate((("5a", ">50", "0.2"), ("5b", "7 ± 1", ""), ("6", "12", "0.4")))
        for t, x in zip(line, (100, 720, 1200), strict=True)
        if t
    ]
    after = run(
        "The compounds of this table were made as they are described there, in water.", 700, 100
    )
    tables = tables_on(page(*HEAD, *body, after))
    assert len(tables) == 1 and tables[0].place == 4
    assert tables[0].columns == ("Compound", "IC50 (nM)", "LE")
    assert rows(tables) == [("5a", ">50", "0.2"), ("5b", "7 ± 1", ""), ("6", "12", "0.4")]
    assert tables[0].rows[1].cells[1].box == (400, 720, 430, 720 + 16 * 5)


def test_a_drawing_is_in_its_cell_and_a_scaffold_over_the_table() -> None:
    body = [run("1", 350, 100), run("2", 550, 100), run("8", 350, 1200), run("9", 550, 1200)]
    drawings = ((300, 600, 420, 900), (130, 400, 190, 600), (500, 600, 620, 900))
    (table,) = tables_on(page(*HEAD, *body, drawings=drawings))
    assert [row.cells[1].drawn for row in table.rows] == [((4, 0),), ((4, 2),)]
    assert table.over == ((4, 1),)


def test_compounds_along_the_top_are_turned_over() -> None:
    lines = (("", "31", "34", "39"), ("SIK1", "7.5", "8.3", "7.2"), ("SIK2", "7.7", "8.4", "7.0"))
    runs = [
        run(t, 200 + 60 * i, x)
        for i, line in enumerate(lines)
        for t, x in zip(line, (100, 500, 700, 900), strict=True)
        if t
    ]
    tables = tables_on(page(run("Table 3. Selectivity", 100, 100), *runs))
    assert tables[0].columns == ("Compound", "SIK1", "SIK2")
    assert rows(tables) == [("31", "7.5", "7.7"), ("34", "8.3", "8.4"), ("39", "7.2", "7.0")]


def test_a_table_of_something_else_is_left_out() -> None:
    runs = [
        run("Cell line", 200, 100),
        run("IC50", 200, 700),
        run("HepG2", 300, 100),
        run("U87", 400, 100),
        run("1.7", 300, 700),
        run("1.0", 400, 700),
    ]
    assert tables_on(page(run("Table 2. Activity", 100, 100), *runs)) == []


def test_what_is_a_name() -> None:
    for text, label in (
        ("Compound 12", "12"),
        ("Example 3a", "3a"),
        ("Cpd400", "400"),
        ("MP- 01", "MP-01"),
        ("17 (MU1066)", "17"),
        ("(S)-6", "(S)-6"),
        ("CMP2*", "CMP2"),
        ("II.01", "II.01"),
        ("Intermediate 6", "Intermediate 6"),
        (">50", ""),
        ("7 ± 1", ""),
        ("H", ""),
    ):
        assert label_in(text) == label
