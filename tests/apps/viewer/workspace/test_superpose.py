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
"""Moving a protein with its docking runs: the poses' coordinates rewritten in place, one step
of the document's history."""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.structure import store as structure_store
from chemsuite.apps.viewer.workspace.poses import DockedPoses, Pose
from chemsuite.apps.viewer.workspace.superpose import move_ops, moved_molblock
from chemsuite.apps.viewer.workspace.workspace import MacromoleculeWorkspace
from chemsuite.core.assets import AssetStore

from .test_session import _add


def _transform(angle: float = 0.7, shift=(3.0, -2.0, 5.0)) -> np.ndarray:
    c, s = np.cos(angle), np.sin(angle)
    out = np.eye(4)
    out[:3, :3] = [[c, -s, 0], [s, c, 0], [0, 0, 1]]
    out[:3, 3] = shift
    return out


def _ethanol() -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    return mol


@pytest.mark.parametrize("v3000", [False, True])
def test_a_molblock_moves_and_keeps_its_atoms(v3000: bool) -> None:
    mol = _ethanol()
    block = Chem.MolToMolBlock(mol, forceV3000=v3000)
    t = _transform()
    moved = Chem.MolFromMolBlock(moved_molblock(block, t), removeHs=False)
    expected = mol.GetConformer().GetPositions() @ t[:3, :3].T + t[:3, 3]
    assert moved.GetNumAtoms() == mol.GetNumAtoms()
    assert moved.GetNumBonds() == mol.GetNumBonds()
    assert np.allclose(moved.GetConformer().GetPositions(), expected, atol=2e-4)


def test_the_protein_and_its_runs_move_in_one_step_and_undo_together() -> None:
    store = AssetStore()
    before = _add(store).payload
    workspace = MacromoleculeWorkspace(store)
    block = Chem.MolToMolBlock(_ethanol())
    workspace.add_docked(DockedPoses("1ATP", (Pose("ethanol", 1, -7.0, 0, 0, block),)))
    heard: list[str] = []
    workspace.runsChanged.connect(heard.append)
    t = _transform()
    store.edit("Superpose", move_ops(workspace, "1ATP", t))
    moved = structure_store.as_structure(store.assets["1ATP"].payload)
    assert np.allclose(moved.xyz(), before.xyz() @ t[:3, :3].T + t[:3, 3], atol=1e-3)
    assert workspace.runs("1ATP")[0].poses[0].molblock != block
    assert heard == ["1ATP"]
    store.undo()
    assert store.assets["1ATP"].payload is before
    assert workspace.runs("1ATP")[0].poses[0].molblock == block
    store.redo()
    assert workspace.runs("1ATP")[0].poses[0].molblock != block
    assert heard == ["1ATP"] * 3


def test_a_protein_not_in_the_document_gives_no_ops() -> None:
    assert move_ops(MacromoleculeWorkspace(AssetStore()), "nowhere", np.eye(4)) == []


def test_a_pharmacophore_moves_with_its_protein_and_comes_back_on_undo() -> None:
    from chemsuite.chem.pharmacophore.model import ACCEPTOR, Feature, Hypothesis

    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store)
    feature = Feature.make(ACCEPTOR, (1.0, 2.0, 3.0), (0.0, 0.0, 1.0))
    kept = workspace.pharmacophores.add("1ATP", Hypothesis(features=(feature,)))
    t = _transform()
    store.edit("Superpose", move_ops(workspace, "1ATP", t))
    (moved,) = workspace.pharmacophores.of("1ATP")
    assert moved.id == kept.id
    assert np.allclose(moved.hypothesis.features[0].point, t[:3, :3] @ feature.point + t[:3, 3])
    assert np.allclose(moved.hypothesis.features[0].vector, t[:3, :3] @ feature.vector)
    store.undo()
    assert workspace.pharmacophores.of("1ATP") == (kept,)
    store.redo()
    assert workspace.pharmacophores.of("1ATP")[0].hypothesis == moved.hypothesis


def test_the_pockets_found_in_a_protein_move_with_it_and_come_back_on_undo() -> None:
    from chemsuite.apps.viewer.pockets import Options, find_pockets
    from chemsuite.apps.viewer.workspace.pockets import box_points, record_of

    store = AssetStore()
    before = _add(store).payload
    workspace = MacromoleculeWorkspace(store)
    record = record_of("1ATP", find_pockets(before, Options(samples=200)))
    workspace.pockets.put(record)
    t = _transform()
    store.edit("Superpose", move_ops(workspace, "1ATP", t))
    moved = workspace.pockets.of("1ATP")
    assert moved is not None
    was = box_points(record.found[0])
    assert np.allclose(box_points(moved.found[0]), was @ t[:3, :3].T + t[:3, 3])
    assert moved.found[0].measures == record.found[0].measures, "only the spheres move"
    store.undo()
    assert np.allclose(box_points(workspace.pockets.of("1ATP").found[0]), was)
    store.redo()
    assert not np.allclose(box_points(workspace.pockets.of("1ATP").found[0]), was)


def test_a_protein_with_no_pockets_needs_no_op_for_them() -> None:
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store)
    kinds = [type(op).__name__ for op in move_ops(workspace, "1ATP", _transform())]
    assert "MovePockets" not in kinds


def test_a_density_map_moves_with_its_protein_and_comes_back_on_undo() -> None:
    from chemsuite.apps.viewer.workspace.maps import MapRecord

    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store)
    workspace.maps.add(MapRecord("m1", "1ATP", "C:/m.ccp4", True))
    t = _transform()
    store.edit("Superpose", move_ops(workspace, "1ATP", t))
    assert np.allclose(workspace.maps.get("m1").matrix, t)
    store.undo()
    assert np.allclose(workspace.maps.get("m1").matrix, np.eye(4))
    store.redo()
    assert np.allclose(workspace.maps.get("m1").matrix, t)
