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
"""Groups of proteins in the proteins list."""

from __future__ import annotations

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QMenu

from chemsuite.apps.viewer.ui import eyes
from chemsuite.apps.viewer.workspace import groups
from chemsuite.core.assets import AssetStore

from .test_protein_ui import add_protein


@pytest.fixture
def table() -> AssetStore:
    t = AssetStore()
    add_protein(t, "1ATP", "1atp.cif.gz")
    add_protein(t, "1CRN", "1crn.cif.gz")
    add_protein(t, "2CRN", "1crn.cif.gz")
    return t


@pytest.fixture
def panel(qtbot, table, monkeypatch):
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    widget = MacromoleculePanel(table)
    qtbot.addWidget(widget)
    widget.resize(900, 600)
    return widget


def _tops(panel) -> list[str]:
    tree = panel.tree
    return [tree.topLevelItem(i).text(0) for i in range(tree.topLevelItemCount())]


def _actions(menu: QMenu) -> dict[str, object]:
    return {a.text(): a for a in menu.actions() if a.text()}


def _group_menu(panel, protein: str) -> dict[str, object]:
    menu = panel.tree.menu_for(panel.tree.entry(protein))
    return _actions(_actions(menu)["Group"].menu())


def test_new_group_gathers_the_protein_and_those_with_atoms_selected(panel, monkeypatch):
    tree = panel.tree
    monkeypatch.setattr(tree, "ask_name", lambda title, text: "Crambins")
    tree.select_item(tree.entry("2CRN"))  # 2CRN has atoms selected
    _group_menu(panel, "1CRN")["New Group…"].trigger()
    assert _tops(panel) == ["1ATP", "Crambins"]
    folder = tree.folder("Crambins")
    assert [folder.child(k).text(0) for k in range(folder.childCount())] == ["1CRN", "2CRN"]
    assert folder.isExpanded() and eyes.state_of(folder) == eyes.ALL
    assert folder.child(0).childCount()  # a protein in a group keeps its chains and ligands
    # the group's menu, and the protein's
    assert set(_actions(tree.menu_for(folder))) == {"Show", "Hide", "Include", "Leave Out",
                                                   "Rename…", "Ungroup"}  # fmt: skip
    assert _group_menu(panel, "1ATP")["Crambins"].isEnabled()
    assert not _group_menu(panel, "1ATP")["Remove from Group"].isEnabled()  # not in a group
    assert _group_menu(panel, "1CRN")["Remove from Group"].isEnabled()


def test_a_groups_eye_shows_and_hides_its_proteins(panel) -> None:
    tree = panel.tree
    groups.make(panel.session, "Crambins", ["1CRN", "2CRN"])
    folder = tree.folder("Crambins")
    tree.press_eye(folder)
    assert [d.visible for d in panel.session.displays] == [True, False, False]
    assert eyes.state_of(folder.child(0)) == eyes.NONE
    tree.press_eye(folder.child(1))  # one shown again: the group's eye is half open
    assert eyes.state_of(folder) == eyes.SOME
    assert panel.session.display("2CRN").visible
    tree.reload()
    assert eyes.state_of(tree.folder("Crambins")) == eyes.SOME
    tree.press_eye(tree.folder("Crambins"))  # half open: a click shows them all
    assert [d.visible for d in panel.session.displays] == [True, True, True]


def test_clicking_a_group_selects_its_shown_proteins(panel) -> None:
    tree = panel.tree
    groups.make(panel.session, "Crambins", ["1CRN", "2CRN"])
    tree.select_item(tree.folder("Crambins"))
    picked = {d.id for d in panel.session.displays if d.selected.any()}
    assert picked == {"1CRN", "2CRN"}
    folder = tree.folder("Crambins")
    assert folder.background(0).style() != Qt.BrushStyle.NoBrush  # all of it: highlighted


def test_groups_rename_ungroup_and_keep_folded_across_reloads(panel, monkeypatch) -> None:
    tree = panel.tree
    groups.make(panel.session, "Crambins", ["1CRN", "2CRN"])
    tree.folder("Crambins").setExpanded(False)
    monkeypatch.setattr(tree, "ask_name", lambda title, text: "1ATP-like")
    _actions(tree.menu_for(tree.folder("Crambins")))["Rename…"].trigger()
    assert _tops(panel) == ["1ATP", "1ATP-like"]
    assert not tree.folder("1ATP-like").isExpanded()
    _group_menu(panel, "2CRN")["Remove from Group"].trigger()
    assert _tops(panel) == ["1ATP", "1ATP-like", "2CRN"]
    _actions(tree.menu_for(tree.folder("1ATP-like")))["Ungroup"].trigger()
    assert _tops(panel) == ["1ATP", "1CRN", "2CRN"]  # ungrouping deletes nothing
    assert [d.id for d in panel.session.displays] == ["1ATP", "1CRN", "2CRN"]


def test_dropping_a_structure_moves_it_into_a_group_or_out(panel) -> None:
    tree = panel.tree
    groups.make(panel.session, "Crambins", ["1CRN"])
    groups.make(panel.session, "Kinases", ["1ATP"])
    tree.move_to("2CRN", tree.folder("Crambins"))  # onto the group
    assert panel.session.groups.members("Crambins") == ["1CRN", "2CRN"]
    chain = tree.entry("1ATP").child(0)
    tree.move_to("2CRN", chain)  # onto a part of a structure in another group
    assert panel.session.groups.group_of("2CRN") == "Kinases"
    tree.move_to("1CRN", None)  # onto empty space: out of its group, which goes
    assert panel.session.groups.names() == ["Kinases"] and "1CRN" in _tops(panel)
    tree.move_to("2CRN", tree.entry("1CRN"))  # onto a structure in no group: out
    assert panel.session.groups.group_of("2CRN") is None


def test_a_drop_event_carries_the_structure(panel, qtbot) -> None:
    from PySide6.QtCore import QMimeData, QPointF
    from PySide6.QtGui import QDropEvent

    from chemsuite.apps.viewer.ui.tree import DRAGGED

    tree = panel.tree
    groups.make(panel.session, "Crambins", ["1CRN"])
    data = QMimeData()
    data.setData(DRAGGED, b"2CRN")
    at = QPointF(tree.visualItemRect(tree.folder("Crambins")).center())
    event = QDropEvent(at, Qt.DropAction.MoveAction, data, Qt.MouseButton.LeftButton,
                       Qt.KeyboardModifier.NoModifier)  # fmt: skip
    tree.dropEvent(event)
    qtbot.waitUntil(lambda: panel.session.groups.group_of("2CRN") == "Crambins")
    assert event.isAccepted()
