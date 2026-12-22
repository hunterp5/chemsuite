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

"""The viewer's torsion mode: collars on each shown ligand, hover, a click for the details."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QMouseEvent

from chemsuite.core.table import Table
from chemsuite.macromolecule.ui.torsions import TORSIONS

from .test_protein_ui import action_in, add_protein, menu_of


@pytest.fixture
def panel(qtbot, monkeypatch):
    from chemsuite.app.shell import graphics
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    monkeypatch.setattr(graphics, "_problem", None)
    table = Table()
    add_protein(table, "3BE2", "3be2.cif.gz")  # VEGFR2 with a type II inhibitor
    widget = MacromoleculePanel(table)
    qtbot.addWidget(widget)
    widget.resize(900, 600)
    widget.view.resize(600, 400)
    return widget


def _release(x: float, y: float, modifiers=Qt.KeyboardModifier.NoModifier) -> QMouseEvent:
    return QMouseEvent(QEvent.Type.MouseButtonRelease, QPointF(x, y), QPointF(x, y),
                       Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton, modifiers)  # fmt: skip


def test_view_torsions_draws_a_collar_on_each_rotatable_bond_of_the_ligand(panel) -> None:
    assert TORSIONS not in panel.view.mesh_names
    action_in(menu_of(panel, "Ligand"), "Torsions").trigger()
    assert panel.torsions.on and len(panel.torsions.drawn) >= 5
    assert TORSIONS in panel.view.mesh_names
    assert action_in(menu_of(panel, "Ligand"), "Torsions").isChecked()
    assert not panel.torsions.pane.isVisibleTo(panel)  # nothing picked yet
    action_in(menu_of(panel, "Ligand"), "Torsions").trigger()
    assert TORSIONS not in panel.view.mesh_names and not panel.torsions.drawn


def test_a_click_on_a_collar_shows_the_bond_and_its_histogram(panel) -> None:
    panel.torsions.set_on(True)
    view = panel.view
    view.reset_view()
    centres = view._collars[0]
    xy, depth = view.camera.project(centres, view.width(), view.height())
    front = int(np.argmin(depth))
    assert view.collar_at(*xy[front]) == front
    picked = []
    view.collarClicked.connect(picked.append)
    assert view.claim_click(_release(*xy[front]), False) and picked == [front]
    shifted = _release(*xy[front], Qt.KeyboardModifier.ShiftModifier)
    assert not view.claim_click(shifted, False)  # Shift still selects through it
    collar = panel.torsions.drawn[front]
    assert panel.torsions.picked == collar.key
    assert panel.torsions.pane.isVisibleTo(panel)
    b, c = (str(collar.structure.name[a]) for a in collar.grades.bonds[collar.k])
    assert f"{b}–{c}" in panel.torsions.bond.text()
    assert "Total strain" in panel.torsions.summary.text()
    panel._escape()  # Escape puts the pick down before it clears a selection
    assert panel.torsions.picked is None and not panel.torsions.pane.isVisibleTo(panel)


def test_hovering_a_collar_names_its_bond_before_the_atom_under_it(panel) -> None:
    panel.torsions.set_on(True)
    panel.view.collarHovered.emit(0)
    bond = panel.status.detail.text()
    assert bond.startswith("A/") and "Strain" in bond
    atom = int(panel.torsions.drawn[0].grades.bonds[0][0])  # the pointer reaches an atom too
    panel.session.hover(atom)
    assert panel.status.detail.text() == bond
    panel.view.collarHovered.emit(-1)  # off the collar: the atom's line comes back
    assert panel.status.detail.text() == panel.atom_detail and "3BE2" in panel.atom_detail
    panel.session.hover(-1)
    assert panel.status.detail.text() == ""


def test_the_mode_and_the_bond_picked_are_kept_with_the_view(panel, qtbot) -> None:
    panel.torsions.set_on(True)
    panel.torsions.clicked(1)
    saved = panel.view_state()
    assert saved["torsions"] is True and saved["torsion_bond"] == list(panel.torsions.picked)
    panel.torsions.set_on(False)
    panel.set_view_state(saved)
    assert panel.torsions.on and list(panel.torsions.picked) == saved["torsion_bond"]
    assert panel.torsions.pane.isVisibleTo(panel)
    panel.set_view_state({**saved, "torsion_bond": ["3BE2", "x", 2]})  # not a bond: none picked
    assert panel.torsions.on and panel.torsions.picked is None


def test_a_pose_gets_collars_and_the_ligand_faded_behind_it_none(panel) -> None:
    from rdkit import Chem

    from chemsuite.macromolecule.chem import ligands

    s = panel.session.display("3BE2").structure
    (residue,) = ligands.ligand_residues(s)
    mol = Chem.AddHs(ligands.to_mol(s, int(residue)).mol, addCoords=True)
    panel.torsions.set_on(True)
    crystal = len(panel.torsions.drawn)
    assert panel.session.show_pose("3BE2", mol)
    shown = {c.protein for c in panel.torsions.drawn}
    assert shown == {panel.session.pose.id} and len(panel.torsions.drawn) == crystal
    assert not any(c.grades.guessed for c in panel.torsions.drawn)  # read with its SMILES
