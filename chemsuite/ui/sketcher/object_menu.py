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

"""The Object menu: how the selected atoms and bonds are drawn, and lining up molecules. The
color and bond style menus are on the right-click menu too."""

from __future__ import annotations

from collections.abc import Iterable
from typing import TYPE_CHECKING

from PySide6.QtGui import QColor, QIcon, QPixmap
from PySide6.QtWidgets import QColorDialog, QMenu

from chemsuite.chem.sketch import edits, style
from chemsuite.chem.sketch.model import Stereo

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import SketchCanvas


def fill(canvas: SketchCanvas, menu: QMenu) -> None:
    """The menu for what is selected now; colors go on the whole drawing when nothing is."""
    menu.clear()
    sketch = canvas.sketch
    bond_style(canvas, menu, canvas.selected_bonds)
    atoms, bonds = set(canvas.selected_atoms), set(canvas.selected_bonds)
    notes = canvas.selected_objects & set(sketch.annotations)
    if not atoms and not bonds and not notes:
        atoms, bonds, notes = set(sketch.atoms), set(sketch.bonds), set(sketch.annotations)
    color(canvas, menu, atoms, bonds, notes)
    menu.addSeparator()
    atoms, objects = set(canvas.selected_atoms), set(canvas.selected_objects)
    count = len(edits.pieces(sketch, atoms, objects))
    lines = menu.addMenu("&Align")
    lines.setEnabled(count > 1)
    for title, (axis, part) in edits.ALIGN.items():
        lines.addAction(
            title,
            lambda a=axis, p=part: canvas.edit(
                "Align", lambda ch: edits.align(ch, atoms, objects, a, p)
            ),
        )
    gaps = menu.addMenu("&Distribute")
    gaps.setEnabled(count > 2)
    for title, axis in (("Side to Side", 0), ("Up and Down", 1)):
        gaps.addAction(
            title,
            lambda a=axis: canvas.edit(
                "Distribute", lambda ch: edits.distribute(ch, atoms, objects, a)
            ),
        )


def bond_style(canvas: SketchCanvas, menu: QMenu, bonds: Iterable[int]) -> None:
    """Bond Style: plain, bold, dashed or hashed, for the bonds that can be drawn so."""
    drawn = canvas.sketch.bonds
    chosen = {bid: drawn[bid] for bid in bonds if drawn[bid].stereo is Stereo.NONE}
    now = {bond.look for bond in chosen.values()}
    sub = menu.addMenu("&Bond Style")
    sub.setEnabled(bool(chosen))
    for look, title in style.LOOKS.items():
        action = sub.addAction(
            title,
            lambda k=look, t=title: canvas.edit(
                f"{t} bond", lambda ch: style.set_look(ch, chosen, k)
            ),
        )
        action.setCheckable(True)
        action.setChecked(now == {look})
        action.setEnabled(any(style.takes(bond.order, look) for bond in chosen.values()))


def color(
    canvas: SketchCanvas,
    menu: QMenu,
    atoms: Iterable[int],
    bonds: Iterable[int],
    notes: Iterable[int] = (),
) -> None:
    atoms, bonds, notes = canvas.with_groups(atoms), set(bonds), set(notes)
    sketch = canvas.sketch
    now = {sketch.atoms[a].color for a in atoms} | {sketch.bonds[b].color for b in bonds}
    now |= {sketch.annotations[n].color for n in notes}

    def give(value: str) -> None:
        canvas.edit("Color", lambda ch: style.set_color(ch, atoms, bonds, value, notes))

    def pick() -> None:
        start = QColor(next(iter(now))) if len(now) == 1 and now != {""} else QColor()
        chosen = QColorDialog.getColor(start, canvas, "Color")
        if chosen.isValid():
            give(chosen.name().lower())

    sub = menu.addMenu("&Color")
    sub.setEnabled(bool(atoms or bonds or notes))
    for title, value in (("Default", ""), *style.COLORS.items()):
        action = sub.addAction(title, lambda v=value: give(v))
        action.setCheckable(True)
        action.setChecked(now == {value})
        if value:
            swatch = QPixmap(12, 12)
            swatch.fill(QColor(value))
            action.setIcon(QIcon(swatch))
    sub.addAction("More…", pick)
