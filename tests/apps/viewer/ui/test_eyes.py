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

"""The eyes in the structures list: every row shown or hidden on its own, apart from the tick
box that includes a part in calculations, and kept with the document."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import QEvent, QPoint, Qt
from PySide6.QtGui import QMouseEvent

from chemsuite.apps.viewer.structure import parts as structure_parts
from chemsuite.apps.viewer.ui import eyes
from chemsuite.core.assets import AssetStore

from .test_protein_ui import add_protein


@pytest.fixture
def table() -> AssetStore:
    t = AssetStore()
    add_protein(t, "1ATP", "1atp.cif.gz")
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
    top = panel.tree.topLevelItem(0)
    return next(top.child(i) for i in range(top.childCount()) if top.child(i).text(0) == text)


def _atoms(panel, expression: str) -> np.ndarray:
    from chemsuite.apps.viewer.workspace import parts

    return parts.atoms_of(panel.session, "1ATP", expression)


def test_a_parts_eye_hides_it_without_touching_what_is_included(panel, table) -> None:
    session = panel.session
    row = _row(panel, "ATP E355")
    ligand = _atoms(panel, "resn ATP")
    assert eyes.state_of(row) == eyes.ALL
    assert row.checkState(0) == Qt.CheckState.Checked

    panel.tree.press_eye(row)
    assert eyes.state_of(_row(panel, "ATP E355")) == eyes.NONE
    assert not session.display("1ATP").active[ligand].any()
    assert _row(panel, "ATP E355").checkState(0) == Qt.CheckState.Checked  # still included
    asset = table.assets["1ATP"]
    assert not structure_parts.excluded(asset.meta, session.display("1ATP").structure).any()

    panel.tree.press_eye(_row(panel, "ATP E355"))
    assert eyes.state_of(_row(panel, "ATP E355")) == eyes.ALL
    assert session.display("1ATP").active[ligand].all()


def test_a_part_left_out_of_calculations_keeps_its_eye_open(panel, qtbot) -> None:
    session = panel.session
    row = _row(panel, "Chain I (20)")
    chain = _atoms(panel, "chain I and polymer")
    row.setCheckState(0, Qt.CheckState.Unchecked)
    qtbot.waitUntil(lambda: session.display("1ATP").excluded.any())
    row = _row(panel, "Chain I (20)")
    assert eyes.state_of(row) == eyes.ALL  # left out, and still drawn
    assert session.display("1ATP").active[chain].all()


def test_a_structures_eye_shows_and_hides_it(panel) -> None:
    top = panel.tree.topLevelItem(0)
    assert eyes.state_of(top) == eyes.ALL
    assert not (top.flags() & Qt.ItemFlag.ItemIsUserCheckable)  # a structure has no box
    panel.tree.press_eye(top)
    assert not panel.session.display("1ATP").visible
    assert eyes.state_of(panel.tree.topLevelItem(0)) == eyes.NONE
    panel.tree.press_eye(panel.tree.topLevelItem(0))
    assert panel.session.display("1ATP").visible


def test_clicking_the_eye_neither_selects_the_row_nor_frames_it(panel, qtbot) -> None:
    """The eye is a control of its own: a press on it selects nothing, as a swatch does not."""
    tree = panel.tree
    row = _row(panel, "ATP E355")
    tree.expandAll()
    where = eyes.eye_rect(tree.visualRect(tree.indexFromItem(row))).center()
    press = QMouseEvent(QEvent.Type.MouseButtonPress, QPoint(where), tree.viewport().mapToGlobal(
        where), Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier)  # fmt: skip
    tree.mousePressEvent(press)
    qtbot.waitUntil(lambda: eyes.state_of(_row(panel, "ATP E355")) == eyes.NONE)
    assert not panel.session.selected_count()


def test_the_menu_shows_and_hides_a_row(panel) -> None:
    tree = panel.tree
    row = _row(panel, "Waters (103)")
    assert eyes.state_of(row) == eyes.NONE  # a file's waters are not drawn when it opens
    actions = {a.text(): a for a in tree.menu_for(row).actions() if a.text()}
    assert not actions["Hide"].isEnabled() and actions["Show"].isEnabled()
    actions["Show"].trigger()
    assert eyes.state_of(_row(panel, "Waters (103)")) == eyes.ALL
    assert panel.session.display("1ATP").shown_atoms()[_atoms(panel, "water")].any()


def test_what_is_hidden_is_saved_with_the_document(panel, table, qtbot) -> None:
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel

    session = panel.session
    panel.tree.press_eye(_row(panel, "ATP E355"))
    ligand = _atoms(panel, "resn ATP")
    state = session.state()

    again = MacromoleculePanel(table)
    qtbot.addWidget(again)
    again.session.set_state(state)
    shown = again.session.display("1ATP")
    assert not shown.active[ligand].any()
    assert shown.included[ligand].all()
