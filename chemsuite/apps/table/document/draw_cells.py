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
"""Drawing in the sketcher into the table: a structure cell, a reaction cell, or a new row.

A cell holds chemistry only. What was drawn beyond it (colors, bond styles, how a reaction is laid
out) is kept beside the cell and used when it is opened again, as long as it is still the cell's
own structure (:mod:`chemsuite.chem.sketch.drawing_data`).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from chemsuite.apps.table.model.structure_input import read_structure
from chemsuite.apps.table.model.table.columns import STRUCTURE, ReactionColumn, StructureColumn
from chemsuite.core.mols import molblock_of

if TYPE_CHECKING:
    from .main_window import MainWindow


def draw_structure(window: MainWindow, oid: int, name: str):
    """Open the sketcher on one structure cell; OK writes it back (one undo step).

    A cell whose text is not a valid structure opens an empty sketcher; its text stays in the
    cell until a drawing replaces it.
    """
    from chemsuite.chem.sketch import drawing_data
    from chemsuite.ui.sketcher import SketcherDialog

    table = window.workspace.table
    column = table.column(name)
    if not isinstance(column, StructureColumn):
        raise TypeError(f"{name!r} is not a structure column")
    slot = int(table.slots_of([oid])[0])
    mol = column.mol(slot)
    # open from the stored molecule: it keeps drawn coordinates and query atoms the cell
    # text (SMILES) cannot hold
    start = molblock_of(mol) if mol is not None else ""
    kept = drawing_data.of_structure(column.drawing(slot), mol) if mol is not None else None
    title = f"Draw Structure — {name}" + _row(window, oid)
    dialog = SketcherDialog(start, title, window, source=mol, drawing=kept, keeps_drawing=True)

    def accepted() -> None:
        if name not in table or oid not in table.oids:
            return
        if not dialog.canvas.history.can_undo:
            return  # nothing was drawn or changed
        parsed = read_structure(dialog.molblock)
        if parsed.is_blank and not table.cell(name, oid):
            return
        table.set_cells(name, [oid], parsed.as_column(dialog.drawing), label=f"Draw {name}")

    return _show(window, dialog, accepted)


def draw_reaction(window: MainWindow, oid: int, name: str):
    """Open the sketcher on one reaction cell; OK writes it back (one undo step). A cell
    whose text is not a valid reaction opens with that text in an inline editor instead."""
    from chemsuite.chem.io.rdf import rxn_blocks
    from chemsuite.chem.sketch import drawing_data
    from chemsuite.core.reactions import parse_reaction
    from chemsuite.ui.sketcher import SketcherDialog

    table, model = window.workspace.table, window.workspace.model
    column = table.column(name)
    if not isinstance(column, ReactionColumn):
        raise TypeError(f"{name!r} is not a reaction column")
    slot = int(table.slots_of([oid])[0])
    rxn = column.reaction(slot)
    if rxn is None and table.cell(name, oid).strip():
        row = int(model.rows_of_oids([oid])[0])
        if row >= 0:
            window.view.edit(model.index(row, model.column_index(name)))
        return None
    cells = (column.blobs(np.array([slot])), column.displays(np.array([slot])))
    start = rxn_blocks(cells)[0] if table.cell(name, oid) else ""
    kept = drawing_data.of_reaction(column.drawing(slot), rxn) if rxn is not None else None
    title = f"Draw Reaction — {name}" + _row(window, oid)
    dialog = SketcherDialog(
        start, title, window, reaction_only=True, drawing=kept, keeps_drawing=True
    )

    def accepted() -> None:
        if name not in table or oid not in table.oids:
            return
        if not dialog.canvas.history.can_undo:
            return  # nothing was drawn or changed
        if not dialog.rxn and not table.cell(name, oid):
            return
        # parsed now: the cell shows reaction SMILES and keeps the drawing's coordinates
        blob, shown = parse_reaction(dialog.rxn) if dialog.rxn else (b"", "")
        cell = ReactionColumn.from_parsed([blob], [shown], [dialog.drawing])
        table.set_cells(name, [oid], cell, label=f"Draw {name}")

    return _show(window, dialog, accepted)


def add_compound(window: MainWindow):
    """Draw a structure in the sketcher and append it as a new row."""
    from chemsuite.ui.sketcher import SketcherDialog

    dialog = SketcherDialog("", "Add Compound", window, ok_text="Add", keeps_drawing=True)

    def accepted() -> None:
        if dialog.molblock:
            window.append_compound(dialog.molblock, drawing=dialog.drawing)

    return _show(window, dialog, accepted)


def append_compound(window: MainWindow, text: str, parsed=None, drawing: bytes = b"") -> int | None:
    """Add a structure as a new row (selected and scrolled to); its oid, or None if blank.

    It goes in the first structure column, or a new "Structure" column if there is none.
    """
    table, model = window.workspace.table, window.workspace.model
    parsed = parsed if parsed is not None else read_structure(text)
    if parsed.is_blank:
        return None
    name = next((n for n in table.column_names if table.kind(n) == STRUCTURE), None)
    name = name or table.unique_name("Structure")
    oids = table.add_rows({name: parsed.as_column(drawing)}, label="Add compound")
    window.workspace.selection.set(oids.tolist(), "menu")
    row = int(model.rows_of_oids(oids)[0])
    if row >= 0:
        window.view.scrollTo(model.index(row, 0))
    return int(oids[0])


def _row(window: MainWindow, oid: int) -> str:
    row = int(window.workspace.model.rows_of_oids([oid])[0])
    return f", row {row + 1}" if row >= 0 else ""


def _show(window: MainWindow, dialog, accepted):
    dialog.accepted.connect(accepted)
    dialog.finished.connect(lambda _r: dialog.deleteLater())
    window.show_dialog(dialog)
    return dialog
