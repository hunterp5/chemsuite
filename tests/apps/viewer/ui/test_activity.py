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
"""The activity marks in the structures list, beside the eyes: a structure, a group or a part
included in Prepare, Minimize and Dock or left out, each one undoable step. A structure's mark
is over its parts', as its eye is over theirs."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import QEvent, QPoint, Qt
from PySide6.QtGui import QMouseEvent

from chemsuite.apps.viewer.ui import activity, eyes
from chemsuite.apps.viewer.workspace import groups
from chemsuite.core.assets import AssetStore

from .test_protein_ui import add_protein


@pytest.fixture
def table() -> AssetStore:
    t = AssetStore()
    add_protein(t, "1ATP", "1atp.cif.gz")
    add_protein(t, "1CRN", "1crn.cif.gz")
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


def _row(panel, text: str):
    top = panel.tree.entry("1ATP")
    return next(top.child(i) for i in range(top.childCount()) if top.child(i).text(0) == text)


def _atoms(panel, expression: str) -> np.ndarray:
    from chemsuite.apps.viewer.workspace import parts

    return parts.atoms_of(panel.session, "1ATP", expression)


def test_leaving_a_structure_out_leaves_its_parts_out_and_grays_its_name(panel, qtbot) -> None:
    tree = panel.tree
    top = tree.entry("1ATP")
    assert activity.state_of(top) == activity.ALL
    assert eyes.state_of(top) == eyes.ALL

    tree.press_activity(top)
    top = tree.entry("1ATP")
    assert activity.state_of(top) == activity.NONE
    assert not panel.session.display("1ATP").included.any()
    assert activity.state_of(_row(panel, "ATP E355")) == activity.NONE
    assert eyes.state_of(top) == eyes.ALL  # left out, and still on the screen
    gray = tree.palette().color(tree.palette().ColorGroup.Disabled, tree.palette().ColorRole.Text)
    assert top.foreground(0).color() == gray
    assert activity.state_of(tree.entry("1CRN")) == activity.ALL  # the other is untouched


def test_including_one_part_of_a_structure_left_out_leaves_the_rest_out(panel) -> None:
    tree = panel.tree
    tree.press_activity(tree.entry("1ATP"))
    ligand = _row(panel, "ATP E355")

    tree.press_activity(ligand)
    assert activity.state_of(_row(panel, "ATP E355")) == activity.ALL
    assert activity.state_of(tree.entry("1ATP")) == activity.SOME  # half: only the ligand
    assert activity.state_of(_row(panel, "Waters (103)")) == activity.NONE
    shown = panel.session.display("1ATP")
    assert shown.included[_atoms(panel, "resn ATP")].all()
    assert not shown.included[_atoms(panel, "water")].any()


def test_a_half_structure_is_included_whole_by_its_mark(panel) -> None:
    tree = panel.tree
    tree.press_activity(_row(panel, "Waters (103)"))
    assert activity.state_of(tree.entry("1ATP")) == activity.SOME

    tree.press_activity(tree.entry("1ATP"))  # half: a click includes the rest
    assert activity.state_of(tree.entry("1ATP")) == activity.ALL
    assert panel.session.display("1ATP").included.all()


def test_a_groups_mark_leaves_every_structure_in_it_out(panel, table) -> None:
    tree = panel.tree
    groups.make(panel.session, "Mine", ["1ATP", "1CRN"])
    folder = tree.folder("Mine")
    assert activity.state_of(folder) == activity.ALL

    tree.press_activity(folder)
    assert activity.state_of(tree.folder("Mine")) == activity.NONE
    assert not panel.session.display("1ATP").included.any()
    assert not panel.session.display("1CRN").included.any()
    table.undo()  # one step for both
    assert activity.state_of(tree.folder("Mine")) == activity.ALL
    assert panel.session.display("1ATP").included.any()


def test_the_menu_includes_and_leaves_out_a_row(panel) -> None:
    tree = panel.tree
    actions = {a.text(): a for a in tree.menu_for(tree.entry("1ATP")).actions() if a.text()}
    assert not actions["Include"].isEnabled() and actions["Leave Out"].isEnabled()
    actions["Leave Out"].trigger()
    assert not panel.session.display("1ATP").included.any()
    again = {a.text(): a for a in tree.menu_for(tree.entry("1ATP")).actions() if a.text()}
    assert again["Include"].isEnabled() and not again["Leave Out"].isEnabled()
    again["Include"].trigger()
    assert panel.session.display("1ATP").included.all()


def test_clicking_the_mark_neither_selects_the_row_nor_frames_it(panel, qtbot) -> None:
    """The mark is a control of its own, as the eye beside it is: a press on it selects
    nothing, and the two do not overlap."""
    tree = panel.tree
    tree.expandAll()
    row = _row(panel, "ATP E355")
    index = tree.indexFromItem(row)
    assert not activity.mark_rect(tree.visualRect(index)).intersects(
        eyes.eye_rect(tree.visualRect(index))
    )
    where = activity.mark_rect(tree.visualRect(index)).center()
    press = QMouseEvent(QEvent.Type.MouseButtonPress, QPoint(where), tree.viewport().mapToGlobal(
        where), Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier)  # fmt: skip
    tree.mousePressEvent(press)
    qtbot.waitUntil(lambda: activity.state_of(_row(panel, "ATP E355")) == activity.NONE)
    assert not panel.session.selected_count()
    assert eyes.state_of(_row(panel, "ATP E355")) == eyes.ALL  # the eye is untouched
