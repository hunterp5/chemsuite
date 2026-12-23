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

"""The hotspot: the atom or bond the next key acts on. It is what is under the pointer until a key
is pressed; then it is pinned where that key left it, so a molecule can be typed without moving
the mouse, until the pointer really moves. Arrow keys move it, or the selection (ChemDraw 21 user
guide, "Shortcuts and Hotkeys")."""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QKeyEvent

from chemsuite.chem.sketch import edits, hotkeys

if TYPE_CHECKING:
    from chemsuite.apps.table.sketcher.canvas import SketchCanvas

#: The pointer has to move this far (pixels) to take the hotspot back from the keyboard.
SLACK = 6.0
#: A point on the page in bond lengths: ChemDraw's usual bond is 14.4 points.
POINT = 1 / 14.4
DIRECTIONS = {
    Qt.Key.Key_Left: (-1.0, 0.0),
    Qt.Key.Key_Right: (1.0, 0.0),
    Qt.Key.Key_Up: (0.0, 1.0),
    Qt.Key.Key_Down: (0.0, -1.0),
}
#: Alt with an arrow key turns the selection by this many degrees, counterclockwise first.
TURNS = {
    Qt.Key.Key_Up: 15.0,
    Qt.Key.Key_Down: -15.0,
    Qt.Key.Key_Left: 1.0,
    Qt.Key.Key_Right: -1.0,
}


def pin(canvas: SketchCanvas, kind: str, id_: int) -> None:
    """Put the hotspot on an atom or bond and keep it there while the mouse rests."""
    from chemsuite.apps.table.sketcher.canvas import Hit

    canvas.clear_selection()
    canvas.hover = Hit(kind, id_)
    canvas.pinned = True
    canvas.pinned_at = canvas.mouse
    if kind == "atom":
        canvas.trail = [*[a for a in canvas.trail if a != id_][-40:], id_]
    canvas.keep_in_view()
    canvas.update()


def release(canvas: SketchCanvas) -> None:
    """Give the hotspot back to the mouse."""
    from chemsuite.apps.table.sketcher.canvas import NOTHING

    if canvas.pinned:
        canvas.pinned = False
        canvas.hover = NOTHING
        canvas.update()


def held(canvas: SketchCanvas, pos: QPointF) -> bool:
    """Whether a mouse move to *pos* is too small to take a pinned hotspot back."""
    if not canvas.pinned:
        return False
    if canvas.pinned_at is None:  # the pointer was outside the canvas
        canvas.pinned_at = pos
    moved = pos - canvas.pinned_at
    if math.hypot(moved.x(), moved.y()) < SLACK:
        return True
    canvas.pinned = False
    return False


def fall_back(canvas: SketchCanvas) -> None:
    """The pinned atom is gone (undone or erased): back to the last one still there."""
    from chemsuite.apps.table.sketcher.canvas import NOTHING, Hit

    canvas.trail = [a for a in canvas.trail if a in canvas.sketch.atoms]
    canvas.hover = Hit("atom", canvas.trail[-1]) if canvas.trail else NOTHING
    canvas.pinned = bool(canvas.trail)


def restore(canvas: SketchCanvas) -> bool:
    """Bring the hotspot back: into the selection, else where it last was, else to the
    rightmost atom that is not carbon."""
    last = [a for a in canvas.trail if a in canvas.sketch.atoms]
    if canvas.selected_atoms:
        last = [a for a in last if a in canvas.selected_atoms]
    atom = last[-1] if last else hotkeys.starting_atom(canvas.sketch, canvas.selected_atoms)
    if atom is None:
        return False
    pin(canvas, "atom", atom)
    return True


def arrow_key(canvas: SketchCanvas, event: QKeyEvent) -> bool:
    """An arrow key moves the selection if there is one, else the hotspot."""
    way = DIRECTIONS.get(Qt.Key(event.key()))
    if way is None or canvas.previewing:
        return False
    mods = event.modifiers() & ~Qt.KeyboardModifier.KeypadModifier  # macOS sets it on arrows
    shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)
    alt = bool(mods & Qt.KeyboardModifier.AltModifier)
    if mods & ~(Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.AltModifier):
        return False
    if canvas.selected_atoms or canvas.selected_objects:
        if alt:
            _turn(canvas, math.radians(TURNS[Qt.Key(event.key())]))
        else:
            _nudge(canvas, way, 10 * POINT if shift else POINT)
        return True
    if canvas.hover.kind not in ("atom", "bond"):
        return restore(canvas)
    _travel(canvas, way, shift, alt)
    return True


def _travel(canvas: SketchCanvas, way: tuple[float, float], shift: bool, alt: bool) -> None:
    sketch, hover = canvas.sketch, canvas.hover
    if alt:
        atom = hover.id if hover.kind == "atom" else sketch.bonds[hover.id].begin
        other = hotkeys.next_fragment(sketch, atom, *way) if shift else None
        found = None if other is None else ("atom", other)
    else:
        move = hotkeys.neighbor if shift else hotkeys.step
        found = move(sketch, hover.kind, hover.id, *way)
    if found is not None:
        pin(canvas, *found)


def _nudge(canvas: SketchCanvas, way: tuple[float, float], length: float) -> None:
    atoms, objects = set(canvas.selected_atoms), set(canvas.selected_objects)
    dx, dy = way[0] * length, way[1] * length

    def apply(ch) -> None:
        edits.move(ch, atoms, dx, dy, merge=False)
        edits.move_objects(ch, objects, dx, dy)

    canvas.edit("Move", apply)


def _turn(canvas: SketchCanvas, angle: float) -> None:
    atoms, objects = set(canvas.selected_atoms), set(canvas.selected_objects)
    x0, y0, x1, y1 = edits.subset(canvas.sketch, atoms, objects).bounds()
    middle = ((x0 + x1) / 2, (y0 + y1) / 2)
    canvas.edit("Rotate", lambda ch: edits.rotate(ch, atoms, middle, angle, objects))
