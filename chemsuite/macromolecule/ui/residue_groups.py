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
"""Residue groups in the viewer: their rows in the Structures list, after a protein's chains,
and the Residue Group menu that makes and edits them from the selection.

The groups are the session's (:mod:`~chemsuite.macromolecule.workspace.residue_groups`). A row's
swatch says whether its color is on the ribbon, as an annotated region's does (:mod:`.regions`),
and clicking it switches the color.
"""

from __future__ import annotations

import textwrap
from collections.abc import Mapping
from typing import TYPE_CHECKING

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import QColorDialog, QMenu, QTreeWidgetItem, QWidget

from chemsuite.app.shell import ask
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.structure.sequence import runs
from chemsuite.macromolecule.workspace import residue_groups as kept
from chemsuite.macromolecule.workspace.residue_groups import ALL, ResidueGroup
from chemsuite.macromolecule.workspace.session import WorkbenchSession

from .regions import RESIDUES, SHOWS, switch

if TYPE_CHECKING:
    from .tree import StructureTree

#: a residue group's key, held in its row's cell under this role
KEY = Qt.ItemDataRole.UserRole + 13
#: a row's protein, as every row of the list holds it
PROTEIN = Qt.ItemDataRole.UserRole
TIP_WIDTH = 300  # characters of a group's residues its tooltip gives


def key_of(item: QTreeWidgetItem) -> str:
    """The key of the residue group a row stands for; "" for any other row."""
    return str(item.data(0, KEY) or "")


def residue_text(structure: Structure, residues: np.ndarray) -> str:
    """Residues as runs, each chain's after its name where there are several."""
    chains = np.unique(structure.chain_of[residues])
    if len(chains) < 2:
        return runs(structure, residues)
    return "; ".join(
        f"{structure.chain_label(int(c))}: "
        f"{runs(structure, residues[structure.chain_of[residues] == c])}"
        for c in chains
    )


class GroupRows:
    """The residue groups' rows of a structures list."""

    def __init__(self, tree: StructureTree) -> None:
        self.tree = tree
        self.session = tree.session
        self._seen: set[str] | None = None  # the groups listed so far

    # -- rows ---------------------------------------------------------------------------------
    def fill(self, top: QTreeWidgetItem, protein: str, structure: Structure) -> None:
        """Put *protein*'s groups under its row, *top*."""
        for record in kept.present(self.session, protein):
            residues = kept.residues_of(structure, record)
            text = residue_text(structure, residues)
            item = QTreeWidgetItem([record.name])
            item.setData(0, KEY, record.key)
            item.setData(0, PROTEIN, protein)
            item.setData(0, RESIDUES, text)
            item.setToolTip(0, textwrap.shorten(f"{record.name} {text}", TIP_WIDTH,
                                                placeholder=" …"))  # fmt: skip
            self._show(item, record)
            top.addChild(item)

    def rows(self) -> list[QTreeWidgetItem]:
        return [i for i in self.tree.rows() if key_of(i)]

    def reveal(self) -> None:
        """Open the proteins that have a group the list has not shown before."""
        rows = {key_of(i): i for i in self.rows()}
        if self._seen is not None:
            for key in rows.keys() - self._seen:
                rows[key].parent().setExpanded(True)
        self._seen = {*(self._seen or ()), *rows}

    def refresh(self) -> None:
        """Read each swatch from the colors on the ribbon now."""
        with self.tree.filling():
            for item in self.rows():
                record = self.record(item)
                if record is not None:
                    self._show(item, record)

    def _show(self, item: QTreeWidgetItem, record: ResidueGroup) -> None:
        shows = kept.showing(self.session, record)
        item.setData(0, SHOWS, shows)
        item.setIcon(0, switch(QColor(*record.rgb), shows, self.tree.devicePixelRatioF()))

    def record(self, item: QTreeWidgetItem) -> ResidueGroup | None:
        return self.session.residue_groups.get(key_of(item))

    def atoms(self, item: QTreeWidgetItem) -> np.ndarray:
        """The atoms a row stands for, a mask over its protein's."""
        record = self.record(item)
        return np.zeros(0, bool) if record is None else kept.atoms_of(self.session, record)

    # -- acting -------------------------------------------------------------------------------
    def press(self, item: QTreeWidgetItem) -> None:
        """*item*'s swatch clicked: its color put on the ribbon, or taken off."""
        if item.data(0, SHOWS) == ALL:
            kept.hide(self.session, key_of(item))
        else:
            kept.show(self.session, key_of(item))

    def delete(self, item: QTreeWidgetItem) -> None:
        kept.delete(self.session, key_of(item))

    def fill_menu(self, menu: QMenu, item: QTreeWidgetItem) -> None:
        record = self.record(item)
        shown = self.session.display(record.protein) if record is not None else None
        if record is None or shown is None:
            return
        session, key = self.session, record.key
        mine = kept.residues_of(shown.structure, record)
        chosen = kept.selected(session).get(record.protein, np.zeros(0, np.int64))
        menu.addAction("Select", lambda: self.tree.select_item(item))
        menu.addAction("Frame", lambda: self.tree.frame_item(item))
        menu.addSeparator()
        add = menu.addAction("Add Selection", lambda: kept.add(session, key, chosen))
        add.setEnabled(bool(len(np.setdiff1d(chosen, mine))))
        remove = menu.addAction("Remove Selection", lambda: kept.remove(session, key, chosen))
        remove.setEnabled(bool(len(np.intersect1d(chosen, mine))))
        menu.addSeparator()
        on = item.data(0, SHOWS) == ALL
        colors = [
            menu.addAction("Hide Color" if on else "Show Color", lambda: self.press(item)),
            menu.addAction("Color…", lambda: self._pick(record)),
        ]
        for action in colors:
            action.setEnabled(bool(len(kept.ribboned(shown.structure, mine))))
        menu.addSeparator()
        menu.addAction("Rename…", lambda: self._rename(record))
        menu.addAction("Delete", lambda: kept.delete(session, key))

    def _pick(self, record: ResidueGroup) -> None:
        color = QColorDialog.getColor(QColor(*record.rgb), self.tree, "Color")
        if color.isValid():
            kept.recolor(self.session, record.key, (color.red(), color.green(), color.blue()))

    def _rename(self, record: ResidueGroup) -> None:
        taken = {r.name for r in self.session.residue_groups.of(record.protein)} - {record.name}
        name = ask.text(self.tree, "Rename Residue Group", "Name", record.name, action="Rename",
                        problem=lambda text: _taken(text, taken))  # fmt: skip
        if name is not None:
            kept.rename(self.session, record.key, name)


def _taken(name: str, taken: set[str]) -> str:
    return f"There is a residue group {name} already" if name in taken else ""


# -- from the selection --------------------------------------------------------------------------
def new_group(
    parent: QWidget,
    session: WorkbenchSession,
    residues: Mapping[str, np.ndarray],
    name: str = "",
) -> None:
    """Ask for a name, then make a group of *residues* in each protein."""
    taken = {r.name for protein in residues for r in session.residue_groups.of(protein)}
    if not name or name in taken:
        base, n = name or "Residue Group", 2 if name else 1
        while f"{base} {n}" in taken:
            n += 1
        name = f"{base} {n}"
    given = ask.text(parent, "New Residue Group", "Name", name, action="Create",
                     problem=lambda text: _taken(text, taken))  # fmt: skip
    if given is not None:
        kept.make(session, given, residues)


def fill(menu: QMenu, session: WorkbenchSession, parent: QWidget) -> None:
    """The Residue Group menu: the selected residues into a new group, into one of their
    proteins' groups, or out of one. Groups of one name in several proteins act as one."""
    chosen = kept.selected(session)
    menu.addAction("New…", lambda: new_group(parent, session, chosen))
    adding: dict[str, list[str]] = {}
    removing: dict[str, list[str]] = {}
    for protein, residues in chosen.items():
        shown = session.display(protein)
        for record in kept.present(session, protein):
            mine = kept.residues_of(shown.structure, record)
            if len(np.setdiff1d(residues, mine)):
                adding.setdefault(record.name, []).append(record.key)
            if len(np.intersect1d(residues, mine)):
                removing.setdefault(record.name, []).append(record.key)

    def change(act, keys: list[str]) -> None:
        for key in keys:
            record = session.residue_groups.get(key)
            if record is not None:
                act(session, key, chosen[record.protein])

    for title, named, act in (("Add to", adding, kept.add), ("Remove from", removing, kept.remove)):
        into = menu.addMenu(title)
        for name, keys in named.items():
            into.addAction(name.replace("&", "&&"), lambda a=act, k=keys: change(a, k))
        into.setEnabled(bool(named))
    menu.setEnabled(bool(chosen))
