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
"""What is drawn into a cell beyond its structure opens again with the cell."""

from __future__ import annotations

from dataclasses import replace

import pytest

from chemsuite.apps.table.model.csd import load_document, save_document
from chemsuite.apps.table.model.table.columns import ReactionColumn, StructureColumn
from chemsuite.chem.sketch import convert, reaction, style
from chemsuite.chem.sketch.model import ArrowKind, Look

RED = "#d00000"
ESTER = "CCO.CC(=O)O>>CC(=O)OCC"


@pytest.fixture
def drawn(window):
    table = window.workspace.table
    n = len(table)
    table.add_column("S", StructureColumn.from_texts(["CCO"] * n))
    table.add_column("R", ReactionColumn.from_texts([ESTER] * n))
    return window


def _paint(dialog) -> None:
    canvas = dialog.canvas
    canvas.edit("x", lambda ch: style.set_color(ch, [min(ch.sketch.atoms)], [], RED))
    canvas.edit("x", lambda ch: style.set_look(ch, [min(ch.sketch.bonds)], Look.BOLD))


def _looks(sketch):
    return (
        [a.color for _, a in sorted(sketch.atoms.items())],
        [b.look for _, b in sorted(sketch.bonds.items())],
    )


PAINTED = ([RED, "", ""], [Look.BOLD, Look.PLAIN])


def test_a_structure_cell_opens_as_it_was_drawn(drawn, tmp_path):
    table, oid = drawn.workspace.table, int(drawn.workspace.table.oids[0])
    dialog = drawn.draw_structure(oid, "S")
    _paint(dialog)
    assert dialog.info.isHidden()  # nothing is lost, so nothing is said
    dialog.accept()
    assert table.cell("S", oid) == "CCO"
    again = drawn.draw_structure(oid, "S")
    assert _looks(again.canvas.sketch) == PAINTED
    again.accept()  # nothing changed: no undo step
    save_document(table, tmp_path / "a.csd")
    back, _ = load_document(tmp_path / "a.csd")
    assert back.column("S").drawing(0) == table.column("S").drawing(0) != b""
    table.undo()
    plain = drawn.draw_structure(oid, "S")
    assert not style.lost(plain.canvas.sketch)
    plain.reject()


def test_another_structure_in_the_cell_opens_without_the_old_drawing(drawn):
    table, oid = drawn.workspace.table, int(drawn.workspace.table.oids[0])
    dialog = drawn.draw_structure(oid, "S")
    _paint(dialog)
    dialog.accept()
    table.set_cells("S", [oid], StructureColumn.from_texts(["CCN"]))
    dialog = drawn.draw_structure(oid, "S")
    assert convert.to_smiles(dialog.canvas.sketch) == "CCN"
    assert not style.lost(dialog.canvas.sketch)
    dialog.reject()
    # even a drawing that somehow stayed is not shown in place of the structure
    column = table.column("S")
    kept = StructureColumn.from_parsed([column.blobs([0])[0]], ["CCN"], [b"{}"])
    table.set_cells("S", [oid], kept)
    dialog = drawn.draw_structure(oid, "S")
    assert convert.to_smiles(dialog.canvas.sketch) == "CCN"
    dialog.reject()


def test_a_reaction_cell_keeps_its_layout_and_arrow(drawn):
    table, oid = drawn.workspace.table, int(drawn.workspace.table.oids[0])
    dialog = drawn.draw_reaction(oid, "R")

    def change(ch):
        ((rid, arrow),) = ch.sketch.arrows.items()
        ch.set_arrow(rid, replace(arrow, kind=ArrowKind.EQUILIBRIUM, x1=arrow.x1 + 0.3))
        atom = ch.sketch.atoms[1]
        ch.move_atom(1, atom.x - 0.25, atom.y + 0.25)

    dialog.canvas.edit("x", change)
    before = dialog.canvas.sketch.copy()
    dialog.accept()
    assert table.cell("R", oid) == ESTER or ">>" in table.cell("R", oid)
    again = drawn.draw_reaction(oid, "R")
    assert again.canvas.sketch == before
    assert reaction.to_smiles(again.canvas.sketch) == reaction.to_smiles(before)
    again.reject()


def test_a_new_row_keeps_its_drawing(drawn):
    dialog = drawn.add_compound()
    dialog.canvas.set_sketch(convert.from_text("CCO"), "Paste")
    _paint(dialog)
    dialog.accept()
    new = int(drawn.workspace.table.oids[-1])
    again = drawn.draw_structure(new, "S")
    assert _looks(again.canvas.sketch) == PAINTED
    again.reject()


def test_the_sketchers_add_to_table_keeps_its_drawing(drawn):
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.sketcher.tool import TOOL

    dialog = TOOL.open(ToolContext(drawn))
    dialog.canvas.set_sketch(convert.from_text("CCO"), "Paste")
    _paint(dialog)
    dialog.submit()
    again = drawn.draw_structure(int(drawn.workspace.table.oids[-1]), "S")
    assert _looks(again.canvas.sketch) == PAINTED
    again.reject()
    dialog.reject()
