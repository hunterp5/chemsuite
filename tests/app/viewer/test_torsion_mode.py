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
"""The Browser's torsion mode: collars graded on the structure, the bond list and histogram."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import Qt
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from tests.gui import gui

pytestmark = gui

ATOMS = {1: 14, 2: 14, 3: 12}  # each row's atoms, with every hydrogen


@pytest.fixture(autouse=True)
def gpu(monkeypatch):
    """The offscreen platform cannot draw 3D; the scene is built all the same."""
    from chemsuite.app.viewer.panel import StructureViewer

    monkeypatch.setattr(StructureViewer, "_failed", lambda self, *_: None)


def _posed(smiles: str, quad: tuple[int, int, int, int], angle: float) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    rdMolTransforms.SetDihedralDeg(mol.GetConformer(), *quad, angle)
    return mol


@pytest.fixture
def poses(window):
    """Rows: anti butane, eclipsed butane, trans N-methylacetamide, all in 3D."""
    from chemsuite.app.document.main_window import Workspace
    from chemsuite.core.mols import mol_to_blob
    from chemsuite.core.table import Table
    from chemsuite.core.table.columns import StructureColumn

    smiles = ["CCCC", "CCCC", "CC(=O)NC"]
    mols = [
        _posed("CCCC", (0, 1, 2, 3), 180.0),
        _posed("CCCC", (0, 1, 2, 3), 0.0),
        _posed("CC(=O)NC", (2, 1, 3, 4), 0.0),
    ]
    table = Table()
    table.add_rows({"ID": ["anti", "eclipsed", "amide"], "SMILES": smiles}, undoable=False)
    column = StructureColumn.from_parsed([mol_to_blob(m) for m in mols], smiles)
    table.add_column("Pose", column)
    table.history.mark_clean()
    window._install(Workspace(table))
    window.resize(1000, 700)
    window.show()
    return window


def _open(host, qtbot, oid: int = 1):
    from chemsuite.app.document.tools import ToolContext
    from chemsuite.tools.viewer.tool import open_viewer

    panel = open_viewer(ToolContext(host), "3d", at=oid, column="Pose")
    qtbot.waitUntil(lambda: panel.oid == oid and len(panel.renderer.scene) == ATOMS[oid])
    return panel


def _grades(panel) -> list[str]:
    model = panel.torsions.list.result_model
    return [model.value(row, 2) for row in range(model.rowCount())]


def _collars(panel) -> np.ndarray:
    """The last cylinders drawn: one collar per graded bond."""
    return panel.renderer.scene.cylinders[-len(panel.torsions.graded) :]


def test_the_mode_is_off_until_asked_for(poses, qtbot) -> None:
    panel = _open(poses, qtbot)
    assert not panel.torsions.on
    assert not panel.torsions.pane.isVisible()
    assert panel.torsions.graded == []


@pytest.mark.parametrize(("oid", "grade"), [(1, "Green"), (2, "Red"), (3, "Green")])
def test_each_bond_is_graded_and_its_collar_colored(poses, qtbot, oid: int, grade: str) -> None:
    from chemsuite.app.viewer.torsions import COLORS

    panel = _open(poses, qtbot, oid)
    before = len(panel.renderer.scene.cylinders)
    panel.torsions.action.setChecked(True)
    assert panel.torsions.pane.isVisible()
    assert _grades(panel) == [grade]
    assert len(panel.renderer.scene.cylinders) == before + 1  # one collar, no atoms added
    assert len(panel.renderer.scene) == ATOMS[oid]
    expected = COLORS[panel.torsions.graded[0].score.grade]
    assert np.allclose(_collars(panel)[0, 8:11], expected)


def test_picking_a_bond_widens_its_collar_and_shows_its_histogram(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 2)
    panel.torsions.action.setChecked(True)
    plain = float(_collars(panel)[0, 3])
    assert panel.torsions.plot.hist is None
    panel.torsions.list.selectRow(0)
    assert panel.torsions.picked_bond() == panel.torsions.graded[0].torsion.bond
    assert float(_collars(panel)[0, 3]) > plain
    assert panel.torsions.plot.hist is not None
    assert panel.torsions.plot.angle == pytest.approx(panel.torsions.graded[0].score.angle)


def test_the_bond_picked_is_dropped_on_another_row(poses, qtbot) -> None:
    """Rows 1 and 2 are both butane: the same atom indices are another molecule's bond."""
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    panel.torsions.list.selectRow(0)
    plain = float(_collars(panel)[0, 3])
    assert panel.torsions.picked_bond() is not None
    panel.go_by(1)
    qtbot.waitUntil(lambda: panel.oid == 2)
    panel.refresh()
    assert panel.torsions.picked_bond() is None
    assert panel.torsions.list.selected_data() == []
    assert float(_collars(panel)[0, 3]) < plain  # not widened
    assert panel.torsions.plot.hist is None


def test_collars_only_on_a_single_conformer(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    assert panel.torsions.graded
    panel.overlay_action.setChecked(True)
    panel.refresh()
    assert panel.torsions.graded == []
    assert panel.torsions.list.rowCount() == 0


def test_the_tooltip_names_atoms_as_the_list_does(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 3)
    panel.torsions.action.setChecked(True)
    scene = panel.renderer.scene
    first = next(i for i in range(len(scene.atom_index)) if int(scene.atom_index[i]) == 1)
    assert panel.describe_atom(first) == "C1"  # atom 1 of the amide, counted from zero
    listing = panel.torsions.list
    names = [listing.model().index(r, 0).data() for r in range(listing.rowCount())]
    assert names == ["C1–N3"]


def test_clicking_an_atom_picks_the_bond_through_it(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    scene = panel.renderer.scene
    atom = int(np.flatnonzero(scene.atom_index == 1)[0])  # butane's C1
    panel._clicked(atom, Qt.KeyboardModifier.NoModifier)
    assert set(panel.torsions.picked_bond()) == {1, 2}
    assert panel.torsions.list.selected_data() == [panel.torsions.picked_bond()]


def test_2d_hides_the_pane(poses, qtbot) -> None:
    panel = _open(poses, qtbot)
    panel.torsions.action.setChecked(True)
    panel.set_mode("2d")
    assert not panel.torsions.pane.isVisible()
    panel.set_mode("3d")
    assert panel.torsions.pane.isVisible()


def test_state_round_trip(poses, qtbot) -> None:
    from chemsuite.app.document.tools import ToolContext
    from chemsuite.tools.viewer.tool import open_viewer

    panel = _open(poses, qtbot, 3)
    panel.torsions.action.setChecked(True)
    panel.torsions.list.selectRow(0)
    state = panel.state()
    assert state["torsions"] is True and state["torsion_bond"] is not None
    bond = tuple(state["torsion_bond"])

    reopened = open_viewer(ToolContext(poses), "3d", state={**state, "torsion_bond": list(bond)})
    qtbot.waitUntil(lambda: len(reopened.renderer.scene) == ATOMS[3])
    reopened.refresh()
    assert reopened.torsions.on and reopened.torsions.pane.isVisible()
    assert reopened.torsions.picked_bond() == bond
