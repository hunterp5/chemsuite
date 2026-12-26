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
"""The tools that write and draw beside the chemistry (``chemsuite.chem.sketch.annotations``)."""

from __future__ import annotations

import math
from dataclasses import replace

from PySide6.QtCore import Qt

from chemsuite.chem.sketch import attachments, outline
from chemsuite.chem.sketch.mechanisms import CurvedArrow, LonePair
from chemsuite.ui.sketcher import handles, text_editor
from chemsuite.ui.sketcher.tools import Tool


class TextTool(Tool):
    """Click to write; click text to change it. Over or under a reaction arrow the text becomes
    its conditions, centered on it."""

    name = "text"
    cursor = Qt.CursorShape.IBeamCursor

    def click(self, canvas, pos, hit, event) -> None:
        text_editor.open_editor(canvas, pos, canvas.text_at(hit))


class CurvedArrowTool(Tool):
    """Drag from the electrons (a lone pair, a bond or an atom) to where they go. Clicking a
    curved arrow curves it to the other side."""

    def __init__(self, half: bool = False):
        super().__init__()
        self.half = half
        self.name = "fishhook" if half else "curved-arrow"

    def click(self, canvas, pos, hit, event) -> None:
        note = canvas.sketch.annotations.get(hit.id) if hit.kind == "annotation" else None
        if isinstance(note, CurvedArrow):
            canvas.edit("Flip Curve", lambda ch: ch.set_annotation(hit.id, note.flipped()))

    def dragged(self, canvas, pos, event) -> None:
        canvas.cancel_preview()
        arrow = CurvedArrow(*self.start, *pos, half=self.half)
        arrow = handles.anchored(canvas, arrow, 0, self.start_hit)
        arrow = handles.anchored(canvas, arrow, 2, canvas.hit_at(pos))
        sketch = canvas.sketch
        if arrow.end and arrow.end in (arrow.start, arrow.start[::-1]):
            return  # back to where it began
        first = sketch.annotations[arrow.pair].center if arrow.pair else None
        first = first or attachments.spot(sketch, arrow.start) or self.start
        last = attachments.spot(sketch, arrow.end) or pos
        if math.dist(first, last) < 0.2:
            return
        arrow = replace(arrow, x0=first[0], y0=first[1], x1=last[0], y1=last[1]).shaped()
        arrow = max((arrow, arrow.flipped()), key=lambda a: _room(canvas, a))
        canvas.preview("Add Curved Arrow", lambda ch: ch.add_annotation(arrow))


def _room(canvas, arrow: CurvedArrow) -> float:
    """How far the middle of the arrow is from the nearest atom, bond's middle or other lone
    pair."""
    x, y = outline.middle(arrow.path())
    atoms = canvas.sketch.atoms
    spots = [a.pos for a in atoms.values()]
    spots += [
        ((atoms[b.begin].x + atoms[b.end].x) / 2, (atoms[b.begin].y + atoms[b.end].y) / 2)
        for b in canvas.sketch.bonds.values()
    ]
    notes = canvas.sketch.annotations.items()
    spots += [n.center for nid, n in notes if isinstance(n, LonePair) and nid != arrow.pair]
    return round(min((math.dist((x, y), p) for p in spots), default=0.0), 3)


class LonePairTool(Tool):
    """Click an atom for a lone pair where it has room. Drag the pair with Select to turn it."""

    name = "lone-pair"

    def click(self, canvas, pos, hit, event) -> None:
        if hit.kind == "atom":
            hydrogens = canvas.report.hydrogens.get(hit.id, 0)
            canvas.edit("Add Lone Pair", lambda ch: attachments.add_pair(ch, hit.id, hydrogens))
