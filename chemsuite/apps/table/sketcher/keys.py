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

from chemsuite.chem.sketch import convert, edits
from chemsuite.chem.sketch.model import Order

if TYPE_CHECKING:
    from chemsuite.apps.table.sketcher.canvas import SketchCanvas

#: Hover keys that set an element (interaction-spec §1). Shifted letters are upper case.
ELEMENT_KEYS = {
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
    "N": "Na",
    "B": "B",
}
BOND_KEYS = {
    "1": Order.SINGLE,
    "2": Order.DOUBLE,
    "3": Order.TRIPLE,
    "4": Order.AROMATIC,
    "0": Order.ANY,  # Ketcher: any-bond query
}


def handle(canvas: SketchCanvas, event: QKeyEvent) -> bool:
    """Act on a key press; False when the sketcher has no use for it."""
    return _command(canvas, event) or _hover_key(canvas, event) or _tool_key(canvas, event)


def _next_ring(tool):
    """``t`` cycles the ring bar, starting from benzene (Ketcher)."""
    from chemsuite.apps.table.sketcher.tools import TemplateTool
    from chemsuite.chem.sketch.templates import RING_BAR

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
        canvas.select_atoms(canvas.sketch.atoms)
    elif alt and key == Qt.Key.Key_E:
        canvas.popup_enhanced()
    elif alt and key in (Qt.Key.Key_H, Qt.Key.Key_V):
        atoms = canvas.selected_atoms or set(canvas.sketch.atoms)
        horizontal = key == Qt.Key.Key_H
        canvas.edit("Flip", lambda ch: edits.flip(ch, atoms, horizontal))
    elif key == Qt.Key.Key_Escape or (key == Qt.Key.Key_Backtab):
        from chemsuite.apps.table.sketcher.tools import SelectTool

        canvas.cancel_preview()
        canvas.set_tool(SelectTool())
    elif key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace) and not canvas.hover:
        canvas.erase_selection()
    else:
        return False
    return True


def _hover_key(canvas: SketchCanvas, event: QKeyEvent) -> bool:
    """Keys over the atom or bond under the pointer (interaction-spec §1)."""
    if not canvas.hover or canvas.previewing:
        return False
    mods = event.modifiers() & ~Qt.KeyboardModifier.ShiftModifier
    if mods & ~Qt.KeyboardModifier.KeypadModifier:
        return False
    text, key, hit = event.text(), event.key(), canvas.hover
    if key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace) and hit.kind in ("arrow", "plus"):
        canvas.edit("Erase", lambda ch: edits.erase(ch, objects=[hit.id]))
    elif key in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
        if hit.kind == "atom":
            atoms = canvas.with_groups([hit.id])
            canvas.edit("Erase", lambda ch: edits.erase(ch, atoms=atoms))
        else:
            canvas.edit("Erase", lambda ch: edits.erase(ch, bonds=[hit.id]))
    elif hit.kind == "atom" and key in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
        canvas.edit_label(hit.id)
    elif hit.kind == "atom" and text in ELEMENT_KEYS:
        label = ELEMENT_KEYS[text]

        def apply(ch):
            canvas.drop_group(ch, hit.id)
            edits.set_element(ch, hit.id, label)

        canvas.edit(f"Set {label}", apply)
    elif hit.kind == "atom" and text in ("1", "2", "3"):
        order = BOND_KEYS[text]
        canvas.edit("Add bond", lambda ch: edits.bond_from_atom(ch, hit.id, order))
    elif hit.kind == "bond" and text in BOND_KEYS:
        order = BOND_KEYS[text]
        canvas.edit("Bond order", lambda ch: edits.set_bond_order(ch, hit.id, order))
    elif hit.kind == "atom" and text in ("=", "+", "-", "−"):
        delta = 1 if text in ("=", "+") else -1
        canvas.edit("Charge", lambda ch: edits.add_charge(ch, hit.id, delta))
    else:
        return False
    if canvas.mouse is not None:
        canvas.hover = canvas.hit_at(canvas.to_model(canvas.mouse))
    return True


def _tool_key(canvas: SketchCanvas, event: QKeyEvent) -> bool:
    """Without hovering, the same keys pick the matching tool (as in Ketcher)."""
    from chemsuite.apps.table.sketcher import tools

    if event.modifiers() & ~(
        Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.KeypadModifier
    ):
        return False
    text = event.text()
    if text in ELEMENT_KEYS:
        canvas.set_tool(tools.AtomTool(ELEMENT_KEYS[text]))
    elif text in ("1", "2", "3"):
        canvas.set_tool(tools.BondTool(BOND_KEYS[text]))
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
