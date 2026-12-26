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
"""What the right-click menu has for text, curved arrows, lone pairs, brackets and shapes."""

from __future__ import annotations

from dataclasses import replace
from typing import TYPE_CHECKING, Any

from PySide6.QtWidgets import QMenu

from chemsuite.chem.sketch import edits
from chemsuite.chem.sketch.annotations import CENTER, LEFT, SIZES, Annotation, Text
from chemsuite.chem.sketch.mechanisms import CurvedArrow
from chemsuite.chem.sketch.shapes import BRACKETS, TITLES, Kind, Shape
from chemsuite.ui.sketcher import object_menu, text_editor

FRAMES = (Kind.RECTANGLE, Kind.ROUNDED, Kind.ELLIPSE)
LINES = (Kind.LINE,)

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import SketchCanvas


def fill(canvas: SketchCanvas, menu: QMenu, nid: int) -> None:
    """For the annotation under the pointer, and the rest of the selection when it is part of
    it."""
    store, note = canvas.sketch.annotations, canvas.sketch.annotations[nid]
    chosen = canvas.selected_objects if nid in canvas.selected_objects else {nid}
    alike = {n: store[n] for n in sorted(chosen & set(store)) if _like(store[n], note)}
    if isinstance(note, Text):
        menu.addAction("Edit Text…", lambda: text_editor.open_editor(canvas, (0.0, 0.0), nid))
        _choices(canvas, menu, "Size", alike, {f"{size:g}": {"size": size} for size in SIZES})
        sides = {"Left": {"align": LEFT}, "Center": {"align": CENTER}}
        _choices(canvas, menu, "Alignment", alike, sides)
    if isinstance(note, CurvedArrow):
        heads = {"Two Electrons": {"half": False}, "One Electron (Fishhook)": {"half": True}}
        _choices(canvas, menu, "Arrow", alike, heads)
        flipped = {n: a.flipped() for n, a in alike.items() if isinstance(a, CurvedArrow)}
        menu.addAction("Flip Curve", lambda: _set(canvas, "Flip Curve", flipped))
    if isinstance(note, Shape):
        kinds = BRACKETS if note.kind in BRACKETS else FRAMES if note.kind in FRAMES else ()
        if kinds:
            _choices(canvas, menu, "Shape", alike, {TITLES[k]: {"kind": k} for k in kinds})
        if note.kind not in BRACKETS:
            _choices(canvas, menu, "Line", alike, {"Solid": {"dashed": False},
                                                   "Dashed": {"dashed": True}})  # fmt: skip
    more = len(chosen) > 1
    object_menu.color(
        canvas, menu, canvas.selected_atoms if more else (),
        canvas.selected_bonds if more else (), chosen & set(store),
    )  # fmt: skip
    menu.addAction(
        "Delete", lambda: canvas.edit("Erase", lambda ch: edits.erase(ch, objects=chosen))
    )


def _like(other: Annotation, note: Annotation) -> bool:
    """Whether what can be chosen for *note* can be for *other*."""
    if isinstance(note, Shape) and isinstance(other, Shape):
        return any({note.kind, other.kind} <= set(kinds) for kinds in (BRACKETS, FRAMES, LINES))
    return type(other) is type(note)


def _set(canvas: SketchCanvas, name: str, new: dict[int, Annotation]) -> None:
    def apply(change: edits.Change) -> None:
        for nid, note in new.items():
            change.set_annotation(nid, note)

    canvas.edit(name, apply)


def _choices(
    canvas: SketchCanvas,
    menu: QMenu,
    title: str,
    notes: dict[int, Annotation],
    options: dict[str, dict[str, Any]],
) -> None:
    sub = menu.addMenu(title)
    for name, values in options.items():
        new = {nid: replace(note, **values) for nid, note in notes.items()}
        act = sub.addAction(name, lambda v=new: _set(canvas, title, v))
        act.setCheckable(True)
        act.setChecked(new == notes)
