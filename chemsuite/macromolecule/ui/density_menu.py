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
"""Display ▸ Density: how each density map over a shown protein is drawn.

With one map the menu holds its settings; with several, a submenu per map. Every change is to
the map's record in the document (:class:`~chemsuite.macromolecule.workspace.maps.Maps`), which
the layer redraws from and the document saves.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from typing import TYPE_CHECKING

from PySide6.QtGui import QActionGroup, QColor
from PySide6.QtWidgets import QColorDialog, QInputDialog, QMenu

from chemsuite.macromolecule.look import density as looks
from chemsuite.macromolecule.workspace.maps import (
    ATOMS,
    FOLLOW,
    PROTEIN,
    REACHES,
    MapRecord,
    Maps,
)

from .toggle_menu import ToggleMenu

if TYPE_CHECKING:
    from .panel import MacromoleculePanel


def shown_maps(panel: MacromoleculePanel) -> list[MapRecord]:
    """The maps of the proteins shown, in the order they were added."""
    if panel.maps is None:
        return []
    here = {d.id for d in panel.session.displays if d.visible}
    return [record for record in panel.maps if record.protein in here]


def fill_density(menu: ToggleMenu, panel: MacromoleculePanel) -> None:
    menu.clear()
    menu.setToolTipsVisible(True)
    records = shown_maps(panel)
    menu.setEnabled(bool(records))
    if len(records) == 1:
        _fill_one(menu, panel, records[0])
        return
    for record in records:
        one = ToggleMenu(record.name or record.key, menu)
        menu.addMenu(one)
        _fill_one(one, panel, record)


def _fill_one(menu: ToggleMenu, panel: MacromoleculePanel, record: MapRecord) -> None:
    maps: Maps = panel.maps
    key = record.key
    menu.setToolTipsVisible(True)

    def change(**changes: object) -> None:
        maps.change(key, **changes)

    def visible() -> bool:
        kept = maps.get(key)
        return kept is not None and kept.visible

    menu.toggle("Show", lambda: change(visible=not visible()), record.visible, visible)
    levels = menu.addMenu("Level")
    levels.setToolTipsVisible(True)
    _choices(levels, ((s, f"{s:g} σ") for s in looks.LEVELS), record.level,
             lambda s: change(level=s))  # fmt: skip
    levels.addSeparator()
    levels.addAction("Other…", lambda: _other_level(panel, record))
    _choices(menu.addMenu("Style"), looks.STYLES.items(), record.style, lambda s: change(style=s))
    color = menu.addAction("Color…", lambda: _pick(panel, record))
    color.setEnabled(not record.difference)
    if record.difference:
        color.setToolTip("A difference map is green above zero and red below")
    menu.addSeparator()
    session = panel.session
    carve = menu.addMenu("Carve Around Selection")
    carve.setToolTipsVisible(True)
    carve.setEnabled(session.selected_count() > 0)
    for distance in REACHES:
        carve.addAction(f"{distance:g} Å", lambda x=distance: _carve(panel, key, x)).setToolTip(
            f"Show only the density within {distance:g} Å of the selected atoms"
        )
    follow = menu.addAction("Follow Selection", lambda: change(around=FOLLOW, atoms=()))
    follow.setCheckable(True)
    follow.setChecked(record.around == FOLLOW)
    follow.setToolTip(
        "Show the density around the selection as it changes; with nothing selected, around "
        "the focused ligand, else the protein's ligands"
    )
    whole = menu.addAction("Around Whole Protein", lambda: change(around=PROTEIN, atoms=()))
    whole.setCheckable(True)
    whole.setChecked(record.around == PROTEIN)
    menu.addSeparator()
    remove = menu.addAction("Remove Map", lambda: maps.forget(key))
    remove.setToolTip(record.credit or record.path)


def _carve(panel: MacromoleculePanel, key: str, distance: float) -> None:
    atoms = tuple(
        (d.id, int(uid))
        for d in panel.session.displays
        if d.visible and d.selected.any()
        for uid in d.structure.uid[d.selected]
    )
    if atoms:
        panel.maps.change(key, around=ATOMS, atoms=atoms, reach=distance)


def _other_level(panel: MacromoleculePanel, record: MapRecord) -> None:
    sigmas, ok = QInputDialog.getDouble(
        panel, "Density Level", "Level (σ)", record.level, -20.0, 20.0, 2
    )
    if ok:
        panel.maps.change(record.key, level=sigmas)


def _pick(panel: MacromoleculePanel, record: MapRecord) -> None:
    chosen = QColorDialog.getColor(QColor.fromRgbF(*record.color), panel, "Density Color")
    if chosen.isValid():
        panel.maps.change(record.key, color=(chosen.redF(), chosen.greenF(), chosen.blueF()))


def _choices(
    menu: QMenu, items: Iterable[tuple[object, str]], current: object, apply: Callable
) -> QMenu:
    group = QActionGroup(menu)
    for value, title in items:
        action = menu.addAction(title, lambda v=value: apply(v))
        action.setCheckable(True)
        action.setChecked(value == current)
        group.addAction(action)
    return menu
