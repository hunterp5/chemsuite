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

import math
from typing import TYPE_CHECKING

from PySide6.QtCore import QMimeData, QPointF
from PySide6.QtGui import QGuiApplication, QImage

from chemsuite.chem.sketch import (
    attachments,
    chemdraw,
    convert,
    drawing_data,
    edits,
    losses,
    reaction,
)
from chemsuite.chem.sketch.model import Sketch
from chemsuite.ui.widgets.structure_clipboard import (
    CHEMDRAW_FORMAT,
    chemdraw_from_mime,
    structure_text_from_mime,
)

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import SketchCanvas

#: Marks a copy whose molfile holds all of the drawing, so that pasting it back does not go
#: through the ChemDraw copy, which has no attached data or repeated groups. An RXN file holds
#: less than ChemDraw's (no arrow kinds, no labels), so a reaction is not marked.
OWN_FORMAT = "application/x-chemsuite-drawing"
IMAGE_DPI = 300


def chosen(canvas: SketchCanvas) -> Sketch:
    """The selection, or the whole drawing when nothing is selected."""
    if canvas.selected_atoms or canvas.selected_objects:
        carried = attachments.carried(canvas.sketch, canvas.selected_atoms)
        return edits.subset(canvas.sketch, canvas.selected_atoms, canvas.selected_objects | carried)
    return canvas.sketch


def copy(canvas: SketchCanvas) -> bool:
    """Copy the selection (or the whole drawing): for ChemDraw as CDX, and as a molfile and
    SMILES, or for a reaction an RXN file and reaction SMILES."""
    part = chosen(canvas)
    if part.is_empty():
        return False
    mime = QMimeData()
    written = chemdraw.write(part)
    mime.setData(CHEMDRAW_FORMAT, written.cdx())
    if written.lost:
        canvas.notify(f"Copied. ChemDraw does not get: {', '.join(written.lost)}.")
    mime.setData(OWN_FORMAT, drawing_data.write(part))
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
        QGuiApplication.clipboard().setMimeData(mime)
        return True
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


def copy_image(canvas: SketchCanvas) -> bool:
    """Copy the selection (or the whole drawing) as a picture on white, for slides and
    documents."""
    part = chosen(canvas)
    if part.is_empty():
        return False
    QGuiApplication.clipboard().setImage(image_of(canvas, part))
    return True


def image_of(canvas: SketchCanvas, part: Sketch) -> QImage:
    """*part* on white at its printed size, in the style Export Image was last used with."""
    from chemsuite.ui.sketcher import export

    options = export.Options.load()
    picture = export.lay_out(canvas, part, options)
    largest = math.sqrt(export.MAX_PIXELS / (picture.width * picture.height)) * 72
    return export.image(picture, min(IMAGE_DPI, int(largest)))


def _incoming() -> tuple[Sketch | None, list[str]]:
    """The drawing on the clipboard and what it had that the sketcher cannot hold."""
    mime = QGuiApplication.clipboard().mimeData()
    if mime is None:
        return None, []
    if mime.hasFormat(OWN_FORMAT):
        try:
            return drawing_data.read(mime.data(OWN_FORMAT).data()), []
        except drawing_data.DrawingError:
            pass  # another version's: read what other programs would
    copied = chemdraw_from_mime(mime)
    if copied is not None:
        return copied.sketch, copied.lost
    text = structure_text_from_mime(mime)
    drawn = reaction.from_text(text) if reaction.looks_like_reaction(text) else None
    return drawn or convert.from_text(text), losses.of_text(text)


def paste(canvas: SketchCanvas) -> bool:
    incoming, lost = _incoming()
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
    before = canvas.sketch.objects
    canvas.edit("Paste", lambda ch: added.extend(edits.insert(ch, placed)))
    canvas.select_atoms(added)
    canvas.select_objects(canvas.sketch.objects - before)
    if lost:
        canvas.notify(f"Pasted without what the sketcher cannot hold: {', '.join(lost)}.")
    return True
