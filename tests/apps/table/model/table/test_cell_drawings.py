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
"""The drawing kept with a structure or reaction cell: it stays with its cell through every row
operation, and any edit of the cell drops it."""

from __future__ import annotations

import sqlite3

import numpy as np
import pytest

from chemsuite.apps.table.model import csd
from chemsuite.apps.table.model.csd import load_document, save_document
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import (
    ReactionColumn,
    StructureColumn,
    concat_columns,
    contents_hash,
)
from chemsuite.core.mols import parse_structure
from chemsuite.core.reactions import parse_reaction

SMILES = ["CCO", "CCN", "c1ccccc1", ""]
DRAWN = [b"", b"amine", b"ring", b""]


def _column(drawings=DRAWN) -> StructureColumn:
    return StructureColumn.from_parsed([parse_structure(s)[0] for s in SMILES], SMILES, drawings)


@pytest.fixture
def table() -> Table:
    out = Table()
    out.add_rows({"S": _column(), "n": ["4", "3", "2", "1"]})
    return out


def kept(table: Table, name: str = "S") -> dict[str, bytes]:
    column = table.column(name)
    return {column.display(i): column.drawing(i) for i in range(len(column)) if column.drawing(i)}


def test_rows_take_their_drawings_with_them(table):
    assert kept(table) == {"CCN": b"amine", "c1ccccc1": b"ring"}
    table.set_sort([("n", True)])
    assert kept(table) == {"CCN": b"amine", "c1ccccc1": b"ring"}
    table.remove_rows([1])
    assert kept(table) == {"CCN": b"amine", "c1ccccc1": b"ring"}
    table.remove_rows([2])
    assert kept(table) == {"c1ccccc1": b"ring"}
    table.undo()
    table.undo()
    assert kept(table) == {"CCN": b"amine", "c1ccccc1": b"ring"}
    new = table.duplicate_rows([3, 1])
    column = table.column("S")
    assert [column.drawing(int(s)) for s in table.slots_of(new)] == [b"ring", b""]


def test_an_edit_drops_the_drawing_and_undo_brings_it_back(table):
    table.set_cells("S", [2], StructureColumn.from_texts(["CCN"]))
    assert kept(table) == {"c1ccccc1": b"ring"}
    table.undo()
    assert kept(table) == {"CCN": b"amine", "c1ccccc1": b"ring"}
    table.redo()
    assert kept(table) == {"c1ccccc1": b"ring"}


def test_a_drawing_put_in_a_column_without_any(table):
    table.add_column("plain", StructureColumn.from_texts(SMILES))
    assert table.column("plain")._drawings is None
    one = StructureColumn.from_parsed([parse_structure("CCO")[0]], ["CCO"], [b"new"])
    table.set_cells("plain", [3], one)
    assert [table.column("plain").drawing(i) for i in range(4)] == [b"", b"", b"new", b""]
    table.undo()
    assert not kept(table, "plain")


def test_parsing_a_cell_leaves_its_drawing(table):
    column = table.column("S")
    column.fill(np.array([1]), [parse_structure("CCN")[0]])
    assert column.drawing(1) == b"amine"


def test_drawings_do_not_change_what_tools_are_given():
    slots = np.arange(4)
    drawn, plain = _column(), _column(None)
    assert contents_hash(drawn, slots) == contents_hash(plain, slots)
    assert drawn.worker_inputs(slots) == plain.worker_inputs(slots)
    assert drawn.nbytes > plain.nbytes and plain._drawings is None
    assert _column([b""] * 4)._drawings is None


def test_joined_columns_keep_them():
    joined = concat_columns([_column(None), _column(), StructureColumn.blanks(1)])
    assert [joined.drawing(i) for i in range(9)] == [b""] * 4 + DRAWN + [b""]
    assert concat_columns([_column(None), _column(None)])._drawings is None


def test_they_are_saved_and_opened(table, tmp_path, monkeypatch):
    monkeypatch.setattr(csd, "CHUNK_ROWS", 2)
    text = "CCO>>CC=O"
    rxn = ReactionColumn.from_parsed([parse_reaction(text)[0]], [text], [b"scheme"])
    table.add_rows({"R": rxn})
    save_document(table, tmp_path / "a.csd")
    back, _ = load_document(tmp_path / "a.csd")
    assert kept(back) == {"CCN": b"amine", "c1ccccc1": b"ring"}
    assert kept(back, "R") == {text: b"scheme"}


def _version(path) -> bytes:
    connection = sqlite3.connect(path)
    try:
        return connection.execute("SELECT value FROM meta WHERE key = 'version'").fetchone()[0]
    finally:
        connection.close()


def test_only_a_document_with_drawings_needs_the_newer_format(table, tmp_path):
    save_document(table, tmp_path / "a.csd")
    table.set_cells("S", [2, 3], StructureColumn.from_texts(["CCN", "CCC"]))
    save_document(table, tmp_path / "b.csd")
    assert (_version(tmp_path / "a.csd"), _version(tmp_path / "b.csd")) == (b"3", b"1")
    assert len(csd._unpack(csd._encode(_column(None)))) == 3  # as it was before drawings
