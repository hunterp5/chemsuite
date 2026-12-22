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

"""The sketcher's clipboard: copy, cut and paste a drawing or a part of it."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import QMimeData, QPointF
from PySide6.QtGui import QGuiApplication

from chemsuite.chem.sketch import convert, edits, losses, reaction

if TYPE_CHECKING:
    from chemsuite.apps.table.sketcher.canvas import SketchCanvas


def copy(canvas: SketchCanvas) -> bool:
    """Copy the selection (or the whole drawing): a molfile and SMILES, or for a
    reaction an RXN file and reaction SMILES."""
    selected = canvas.selected_atoms or canvas.selected_objects
    part = (
        edits.subset(canvas.sketch, canvas.selected_atoms, canvas.selected_objects)
        if selected
        else canvas.sketch
    )
    if part.is_empty():
        return False
    mime = QMimeData()
    if part.is_reaction:
        try:
            block = reaction.to_rxn_block(part)
            mime.setData("chemical/x-mdl-rxnfile", block.encode())
            mime.setText(reaction.to_smiles(part))
            QGuiApplication.clipboard().setMimeData(mime)
            return True
        except (reaction.ReactionError, convert.SketchError):
            pass  # not one reaction (two arrows): copy the molecules alone
    if not part.atoms:
        return False
    block = convert.to_molblock(part)
    mime.setData("chemical/x-mdl-molfile", block.encode())
    try:
        mime.setText(convert.to_smiles(part))
    except convert.SketchError:
        mime.setText(block)
    QGuiApplication.clipboard().setMimeData(mime)
    return True


def cut(canvas: SketchCanvas) -> None:
    if (canvas.selected_atoms or canvas.selected_objects) and copy(canvas):
        canvas.erase_selection("Cut")


def paste(canvas: SketchCanvas) -> bool:
    from chemsuite.apps.table.widgets.structure_clipboard import clipboard_structure_text

    text = clipboard_structure_text()
    lost = losses.of_text(text)
    incoming = reaction.from_text(text) if reaction.looks_like_reaction(text) else None
    incoming = incoming or convert.from_text(text)
    if incoming is None or incoming.is_empty():
        return False
    if canvas.mouse is not None and canvas.rect().contains(canvas.mouse.toPoint()):
        at = canvas.to_model(canvas.mouse)
    elif canvas.sketch.is_empty():
        at = canvas.to_model(QPointF(canvas.width() / 2, canvas.height() / 2))
    else:
        x0, y0, x1, y1 = canvas.sketch.bounds()
        px0, _, px1, _ = incoming.bounds()
        at = (x1 + 1.5 + (px1 - px0) / 2, (y0 + y1) / 2)
    placed = convert.placed(incoming, at)
    added: list[int] = []
    before = set(canvas.sketch.arrows) | set(canvas.sketch.pluses)
    canvas.edit("Paste", lambda ch: added.extend(edits.insert(ch, placed)))
    canvas.select_atoms(added)
    canvas.select_objects((set(canvas.sketch.arrows) | set(canvas.sketch.pluses)) - before)
    if lost:
        canvas.notify(f"Pasted without what the sketcher cannot hold: {', '.join(lost)}.")
    return True
