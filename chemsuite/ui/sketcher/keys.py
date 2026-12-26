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

"""The sketcher's keyboard (docs/sketcher/interaction-spec.md): commands first, then keys that
act on the atom or bond under the pointer, then the same keys picking a tool."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication, QKeyEvent, QKeySequence

from chemsuite.chem.sketch import convert, edits, hotkeys
from chemsuite.chem.sketch.model import Order
from chemsuite.ui.sketcher import hotspot, text_editor
from chemsuite.ui.sketcher.tools import OBJECT_KINDS

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import SketchCanvas

#: Keys that pick an atom tool when nothing is under the pointer (Ketcher).
ATOM_TOOLS = {
    "c": "C",
    "n": "N",
    "o": "O",
    "s": "S",
    "p": "P",
    "f": "F",
    "h": "H",
    "i": "I",
    "l": "Cl",
    "b": "Br",
    "d": "D",
    "S": "Si",
    "B": "B",
}
BOND_TOOLS = {"1": Order.SINGLE, "2": Order.DOUBLE, "3": Order.TRIPLE, "x": Order.SINGLE}


def handle(canvas: SketchCanvas, event: QKeyEvent) -> bool:
    """Act on a key press; False when the sketcher has no use for it."""
    return (
        _command(canvas, event)
        or hotspot.arrow_key(canvas, event)
        or _hover_key(canvas, event)
        or _tool_key(canvas, event)
    )


def _next_ring(tool):
    """``t`` cycles the ring bar, starting from benzene (Ketcher)."""
    from chemsuite.chem.sketch.templates import RING_BAR
    from chemsuite.ui.sketcher.tools import TemplateTool

    if isinstance(tool, TemplateTool) and tool.template in RING_BAR:
        return RING_BAR[(RING_BAR.index(tool.template) + 1) % len(RING_BAR)]
    return RING_BAR[0]


def _command(canvas: SketchCanvas, event: QKeyEvent) -> bool:
    key = event.key()
    mods = event.modifiers()
    mod = mods & (Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier)
    shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)
    alt = bool(mods & Qt.KeyboardModifier.AltModifier)
    if event.matches(QKeySequence.StandardKey.Undo):
        canvas.undo()
    elif event.matches(QKeySequence.StandardKey.Redo) or (mod and key == Qt.Key.Key_Y):
        canvas.redo()
    elif mod and shift and key == Qt.Key.Key_M:
        part = edits.subset(canvas.sketch, canvas.selected_atoms) if canvas.selected_atoms else None
        block = convert.to_molblock(part or canvas.sketch)
        QGuiApplication.clipboard().setText(block)
    elif event.matches(QKeySequence.StandardKey.Copy):
        canvas.copy()
    elif event.matches(QKeySequence.StandardKey.Cut):
        canvas.cut()
    elif event.matches(QKeySequence.StandardKey.Paste):
        canvas.paste()
    elif mod and shift and key == Qt.Key.Key_K:
        canvas.clean()
    elif mod and shift and key == Qt.Key.Key_A:
        canvas.clear_selection()
    elif event.matches(QKeySequence.StandardKey.SelectAll):
        canvas.select_all()
    elif alt and key == Qt.Key.Key_E:
        canvas.popup_enhanced()
    elif alt and key in (Qt.Key.Key_H, Qt.Key.Key_V):
        atoms, objects = set(canvas.selected_atoms), set(canvas.selected_objects)
        if not atoms and not objects:
            atoms, objects = set(canvas.sketch.atoms), canvas.sketch.objects
        horizontal = key == Qt.Key.Key_H
        canvas.edit("Flip", lambda ch: edits.flip(ch, atoms, horizontal, objects))
    elif key == Qt.Key.Key_Escape or (key == Qt.Key.Key_Backtab):
        from chemsuite.ui.sketcher.tools import SelectTool

        canvas.cancel_preview()
        hotspot.release(canvas)
        canvas.set_tool(SelectTool())
    elif key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace) and not canvas.hover:
        canvas.erase_selection()
    else:
        return False
    return True


def _hover_key(canvas: SketchCanvas, event: QKeyEvent) -> bool:
    """Keys over the atom or bond under the pointer, or where the last key left the hotspot
    (``chem/sketch/hotkeys.py``)."""
    mods = event.modifiers() & ~Qt.KeyboardModifier.ShiftModifier
    if canvas.previewing or mods & ~Qt.KeyboardModifier.KeypadModifier:
        return False
    text, key, hit = event.text(), event.key(), canvas.hover
    enter = key in (Qt.Key.Key_Return, Qt.Key.Key_Enter)
    if not hit:
        return enter and hotspot.restore(canvas)
    if key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
        _erase(canvas, hit)
    elif enter and canvas.text_at(hit) is not None:
        text_editor.open_editor(canvas, (0.0, 0.0), hit.id)
    elif hit.kind == "atom" and (enter or text == "="):
        canvas.edit_label(hit.id, "" if text == "=" else None)
    elif hit.kind == "atom" and text in hotkeys.ATOM_KEYS:
        _atom_key(canvas, hit.id, hotkeys.ATOM_KEYS[text])
    elif hit.kind == "bond" and text in hotkeys.BOND_KEYS:
        action = hotkeys.BOND_KEYS[text]
        canvas.edit(action.title, lambda ch: action.action(ch, hit.id))
        hotspot.pin(canvas, "bond", hit.id)
    else:
        missing = {"atom": hotkeys.NOT_HERE_ATOM, "bond": hotkeys.NOT_HERE_BOND}.get(hit.kind, {})
        if text not in missing:
            return False
        canvas.notify(f"The sketcher cannot draw {missing[text]}.")
    return True


def _erase(canvas: SketchCanvas, hit) -> None:
    if hit.kind in OBJECT_KINDS:
        canvas.edit("Erase", lambda ch: edits.erase(ch, objects=[hit.id]))
    elif hit.kind == "atom":
        atoms = canvas.with_groups([hit.id])
        canvas.edit("Erase", lambda ch: edits.erase(ch, atoms=atoms))
    else:
        canvas.edit("Erase", lambda ch: edits.erase(ch, bonds=[hit.id]))
    if not canvas.pinned and canvas.mouse is not None:
        canvas.hover = canvas.hit_at(canvas.to_model(canvas.mouse))


def _atom_key(canvas: SketchCanvas, atom: int, key: hotkeys.Key) -> None:
    label = canvas.contracted_group(atom)
    if label is not None and key.grows:
        canvas.notify(f"Expand {label[1].label} first: a bond cannot start from its label.")
        return
    ends: list[int] = []

    def apply(ch) -> None:
        if label is not None and key not in hotkeys.MARKS:
            canvas.drop_group(ch, atom)
        ends.append(key.action(ch, atom))

    canvas.edit(key.title, apply)
    hotspot.pin(canvas, "atom", ends[0])


def _tool_key(canvas: SketchCanvas, event: QKeyEvent) -> bool:
    """Without hovering, the same keys pick the matching tool (as in Ketcher)."""
    from chemsuite.ui.sketcher import tools

    if event.modifiers() & ~(
        Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.KeypadModifier
    ):
        return False
    text = event.text()
    if text in ATOM_TOOLS:
        canvas.set_tool(tools.AtomTool(ATOM_TOOLS[text]))
    elif text in BOND_TOOLS:
        canvas.set_tool(tools.BondTool(BOND_TOOLS[text]))
    elif text == "X":
        canvas.set_tool(tools.ChainTool())
    elif text == " ":
        canvas.set_tool(tools.SelectTool())
    elif text == "j":
        canvas.set_tool(tools.TemplateTool())
    elif text == "?":
        canvas.shortcuts_requested.emit()
    elif text in ("=", "+"):
        canvas.set_tool(tools.ChargeTool(+1))
    elif text in ("-", "−"):
        canvas.set_tool(tools.ChargeTool(-1))
    elif event.key() in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
        canvas.set_tool(tools.EraseTool())
    elif text == "t":
        canvas.set_tool(tools.TemplateTool(_next_ring(canvas.tool)))
    elif text == "T":
        canvas.library_requested.emit()
    else:
        return False
    return True
