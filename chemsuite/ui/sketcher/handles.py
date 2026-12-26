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
"""The handles of the one annotation selected: a curved arrow's ends and its middle, which bends
it, or the corners of a shape. An arrow's end dropped on an atom, a bond or a lone pair is attached
to it."""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import replace
from typing import TYPE_CHECKING

from PySide6.QtCore import QPointF
from PySide6.QtGui import QPainter, QPen

from chemsuite.chem.sketch.annotations import Annotation, Text
from chemsuite.chem.sketch.edits import Change
from chemsuite.chem.sketch.mechanisms import CurvedArrow, LonePair

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import Hit, SketchCanvas

Point = tuple[float, float]
RADIUS = 4.0  # px
REACH = 7.0


def _chosen(canvas: SketchCanvas) -> tuple[int, Annotation] | None:
    if len(canvas.selected_objects) != 1 or canvas.selected_atoms:
        return None
    (nid,) = canvas.selected_objects
    note = canvas.sketch.annotations.get(nid)
    return (nid, note) if note is not None and not isinstance(note, Text) else None


def at(canvas: SketchCanvas, spot: QPointF) -> tuple[int, int] | None:
    """The annotation and the number of its handle at a point of the canvas."""
    found = _chosen(canvas)
    if found is None:
        return None
    nid, note = found
    gaps = [canvas.to_screen(p) - spot for p in note.handles()]
    near = [(math.hypot(g.x(), g.y()), i) for i, g in enumerate(gaps)]
    return (nid, min(near)[1]) if near and min(near)[0] <= REACH else None


def anchored(canvas: SketchCanvas, note: CurvedArrow, handle: int, hit: Hit) -> CurvedArrow:
    """*note* with the end that *handle* is attached to what is under the pointer."""
    ids: tuple[int, ...] = ()
    if hit.kind == "atom":
        ids = (hit.id,)
    elif hit.kind == "bond":
        bond = canvas.sketch.bonds[hit.id]
        ids = (bond.begin, bond.end)
    elif handle == 0 and isinstance(canvas.sketch.annotations.get(hit.id), LonePair):
        return replace(note, start=(), pair=hit.id)
    if not ids:
        return note
    return replace(note, start=ids, pair=0) if handle == 0 else replace(note, end=ids)


def pull(canvas: SketchCanvas, nid: int, handle: int, to: Point) -> Callable[[Change], None]:
    """The edit that drags a handle to *to*."""
    note = canvas.sketch.annotations[nid].pulled(handle, to)
    if isinstance(note, CurvedArrow) and handle != 1:
        note = anchored(canvas, note, handle, canvas.hit_at(to))
        if note.end and note.end in (note.start, note.start[::-1]):
            return lambda ch: None  # from an atom to itself
    return lambda ch: ch.set_annotation(nid, note)


def paint(canvas: SketchCanvas, p: QPainter) -> None:
    found = _chosen(canvas)
    if found is None or not canvas.tool.shows_handles:
        return
    p.setPen(QPen(canvas.palette().highlight().color(), 1.4))
    p.setBrush(canvas.palette().base())
    for spot in found[1].handles():
        p.drawEllipse(canvas.to_screen(spot), RADIUS, RADIUS)
