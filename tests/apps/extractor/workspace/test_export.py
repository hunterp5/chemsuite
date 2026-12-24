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

import csv
from dataclasses import replace

import openpyxl
import pytest
from rdkit import Chem

from chemsuite.apps.extractor.pages.source import PDF, USPTO, Source
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.tables.table import Cell, Row, Table
from chemsuite.apps.extractor.workspace.export import CSV, SDF, XLSX, Exporter, Sheet, write
from chemsuite.apps.extractor.workspace.review import Contents, Review, State, key_of
from chemsuite.chem.io.load import read_batches
from chemsuite.chem.sketch import convert
from tests.apps.extractor.made import ETHANOL, joinable, png

ARTICLE = Source("a.pdf", PDF, b"")


def contents(
    drawn: list[tuple[str, str, int, State]], tables: tuple[Table, ...] = (), source=ARTICLE
) -> Contents:
    """Structures as (SMILES, number, place, state)."""
    ones = tuple(Structure(place, (i, 0, i + 1, 1), png(), ETHANOL, name=name)
                 for i, (_, name, place, _) in enumerate(drawn))  # fmt: skip
    reviews = {key_of(one): Review(state, convert.from_text(smiles))
               for one, (smiles, _, _, state) in zip(ones, drawn, strict=True)}  # fmt: skip
    return Contents(source, Findings(ones, frozenset(range(9)), tables), reviews)


def table(place: int, title: str, heads: str, *rows: str, sure: float = 1.0) -> Table:
    made = [r.split("|") for r in rows]
    cells = [Row(r[0], tuple(Cell(text, sure=sure) for text in r)) for r in made]
    return Table(place, title, ("Compound", *heads.split("|")), tuple(cells))


def sheet_of(held: Contents, accepted: bool = True) -> Sheet:
    return Exporter(held).sheet(held, accepted)


def column(sheet: Sheet, name: str) -> list[str]:
    return [row[sheet.columns.index(name)] for row in sheet.rows]


def test_accepted_compounds_with_their_data() -> None:
    held = contents([("CCO", "1", 0, State.ACCEPTED), ("CCN", "2", 1, State.UNREVIEWED),
                     ("CCC", "3", 1, State.REJECTED)],
                    (table(1, "Table 1. A", "IC50 (nM)", "1|>10", "2|5.0", "3|7"),))  # fmt: skip
    sheet = sheet_of(held)
    assert sheet.columns == ("Compound", "IC50 (nM)", "Document", "Page", "Origin", "Review",
                             "Notes")  # fmt: skip
    assert sheet.rows == (("1", ">10", "a.pdf", "1", "Drawn", "Accepted", ""),)
    assert column(sheet_of(held, accepted=False), "Compound") == ["1", "2"]


def test_what_is_no_whole_compound_is_left_out() -> None:
    held = contents([("*CCO", "1", 0, State.ACCEPTED), ("[1*]c1ccccc1", "2", 0, State.ACCEPTED),
                     ("CCO", "3", 0, State.ACCEPTED)])  # fmt: skip
    assert column(sheet_of(held), "Compound") == ["3"]


def test_a_compound_found_twice_is_one() -> None:
    held = contents([("CCO", "1-a", 0, State.UNREVIEWED), ("OCC", "1a", 3, State.ACCEPTED),
                     ("CCN", "4", 3, State.ACCEPTED), ("CCC", "4", 4, State.ACCEPTED)])  # fmt: skip
    sheet = sheet_of(held, accepted=False)
    assert column(sheet, "Page") == ["1, 4", "4", "5"]
    assert column(sheet, "Review")[0] == "Accepted"
    assert column(sheet, "Notes") == ["", *["Another structure has this number"] * 2]


def test_the_same_head_in_two_tables_is_two_measurements() -> None:
    held = contents([("CCO", "1", 0, State.ACCEPTED)],
                    (table(1, "Table 1. Enzyme A", "IC50 (nM)|LogP", "1|5|2.0"),
                     table(2, "Table 1. continued", "IC50 (nM)|LogP", "1|6|2.0"),
                     table(2, "TABLE 2 Enzyme B", "IC50 (nM)", "1|900")))  # fmt: skip
    sheet = sheet_of(held)
    assert sheet.columns[1:4] == ("IC50 (nM) (Table 1)", "LogP", "IC50 (nM) (Table 2)")
    assert sheet.rows[0][1:4] == ("5; 6", "2.0", "900")


def test_two_columns_of_one_table_with_one_head() -> None:
    held = contents([("CCO", "1", 0, State.ACCEPTED)],
                    (table(1, "Table 3", "T1/2 (h)|Page|T1/2 (h)", "1||x|2.5"),))  # fmt: skip
    sheet = sheet_of(held)
    assert sheet.columns[1:3] == ("Page", "T1/2 (h)") and sheet.rows[0][1:3] == ("x", "2.5")
    assert "Page (2)" in sheet.columns


def test_a_value_read_with_low_confidence_until_it_is_corrected() -> None:
    held = contents([("CCO", "1", 0, State.ACCEPTED)],
                    (table(1, "Table 1", "IC50|Ki", "1|5|6", sure=0.4),))  # fmt: skip
    assert column(sheet_of(held), "Notes") == ["Read with low confidence: IC50, Ki"]
    held = replace(held, texts={(1, 0, 0, 1): "50"})
    sheet = sheet_of(held)
    assert column(sheet, "IC50") == ["50"]
    assert column(sheet, "Notes") == ["Read with low confidence: Ki"]


def test_joined_compounds_and_not_their_scaffold() -> None:
    held = Contents(ARTICLE, joinable())
    sheet = sheet_of(held, accepted=False)
    joined = [one for one in sheet.compounds if one.joined]
    assert [(one.label, one.smiles) for one in joined] == [("1", "CCCl"), ("2", "CCF"),
                                                           ("3", "CCF")]  # fmt: skip
    assert len(sheet.rows) == 4  # with the ethanol drawn beside the scaffold
    notes = dict(zip(column(sheet, "Compound"), column(sheet, "Notes"), strict=True))
    assert notes["3"] == "The same structure as 2; Read with low confidence: X"
    assert not sheet_of(held).rows


def test_a_patent_counts_its_drawings_and_tables_apart() -> None:
    held = Contents(Source("US1.ZIP", USPTO, b""), joinable())
    sheet = sheet_of(held, accepted=False)
    assert "Page" not in sheet.columns
    assert set(column(sheet, "Place")) == {"Drawing 1", "Table 1"}


@pytest.fixture
def chiral() -> Sheet:
    held = contents([("C[C@H](F)Cl", "=1+1", 0, State.ACCEPTED), ("C/C=C/Cl", "2", 0,
                      State.ACCEPTED)],
                    (table(1, "Table 1", "IC50|Ki", "=1+1|5.20|\u22121.5", "2|5 ± 1|-"),)
                    )  # fmt: skip
    return sheet_of(held)


def test_an_sd_file_reads_back(chiral, tmp_path) -> None:
    path = tmp_path / "a.sdf"
    write(path, chiral)
    (batch,) = read_batches(path)
    assert [Chem.CanonSmiles(s) for s in batch["Structure"].texts] == ["C[C@H](F)Cl", "C/C=C/Cl"]
    assert batch["Title"] == batch["Compound"] == ["=1+1", "2"]
    assert batch["IC50"] == ["5.20", "5 ± 1"]
    write(path, chiral, title=False)
    (batch,) = read_batches(path)
    assert "Title" not in batch and batch["Compound"] == ["=1+1", "2"]


def test_a_csv_file(chiral, tmp_path) -> None:
    path = tmp_path / "a.csv"
    write(path, chiral)
    with path.open(encoding="utf-8", newline="") as held:
        rows = list(csv.reader(held))
    assert rows[0][:3] == ["SMILES", "Compound", "IC50"]
    assert rows[1][:4] == ["C[C@H](F)Cl", "=1+1", "5.20", "\u22121.5"]


def test_an_excel_file_has_numbers_and_no_formulas(chiral, tmp_path) -> None:
    path = tmp_path / "a.xlsx"
    write(path, chiral)
    page = openpyxl.load_workbook(path).worksheets[0]
    assert [cell.data_type for cell in page[2]][:4] == ["s", "s", "n", "n"]
    assert (page["C2"].value, page["C2"].number_format, page["D2"].value) == (5.2, "0.00", -1.5)
    assert page["B3"].value == "2" and page["C3"].value == "5 ± 1"  # a compound's number is a name


def test_every_format_has_a_writer(chiral, tmp_path) -> None:
    for suffix in (SDF, CSV, XLSX):
        write(tmp_path / f"a{suffix}", chiral)
    with pytest.raises(ValueError):
        write(tmp_path / "a.doc", chiral)
