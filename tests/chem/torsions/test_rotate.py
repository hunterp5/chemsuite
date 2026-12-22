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

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from chemsuite.chem.torsions.bonds import torsions
from chemsuite.chem.torsions.library import shipped
from chemsuite.chem.torsions.rotate import ensemble, side, turned


def _mol(smiles: str, count: int = 1) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, count, randomSeed=4)
    return mol


def test_a_turn_sets_the_angle_and_moves_only_the_smaller_side() -> None:
    mol = _mol("CCCc1ccccc1", 2)  # propylbenzene: the ethyl end is the smaller side
    second = mol.GetConformers()[1].GetId()
    out = turned(mol, second, (0, 1, 2, 3), 75.0)
    angle = rdMolTransforms.GetDihedralDeg(out.GetConformer(second), 0, 1, 2, 3)
    assert angle == pytest.approx(75.0, abs=1e-6)
    before = mol.GetConformer(second).GetPositions()
    after = out.GetConformer(second).GetPositions()
    ring = [a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()]
    assert np.allclose(before[ring], after[ring])  # the larger side stays
    assert not np.allclose(before[0], after[0])
    first = mol.GetConformers()[0].GetId()
    assert np.allclose(
        mol.GetConformer(first).GetPositions(), out.GetConformer(first).GetPositions()
    )
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    length = [
        np.linalg.norm(after[i] - after[j]) - np.linalg.norm(before[i] - before[j])
        for i, j in bonds
    ]
    assert np.allclose(length, 0.0, atol=1e-9)  # a rigid turn


def test_a_ring_bond_is_not_turned() -> None:
    mol = _mol("C1CCCCC1")
    assert 1 in side(mol, 0, 1) and 0 in side(mol, 0, 1)
    out = turned(mol, -1, (5, 0, 1, 2), 120.0)
    assert np.allclose(out.GetConformer().GetPositions(), mol.GetConformer().GetPositions())


def test_the_ensemble_reads_each_conformer() -> None:
    mol = _mol("CCCC", 3)
    for conformer, angle in zip(mol.GetConformers(), (180.0, 60.0, 0.0), strict=True):
        rdMolTransforms.SetDihedralDeg(conformer, 0, 1, 2, 3, angle)
    (torsion,) = torsions(mol)
    angles, rel = ensemble(mol, torsion, shipped())
    assert [round(float(a)) % 360 for a in angles] == [180, 60, 0]
    assert rel[0] > rel[2] and rel[1] > rel[2] and rel[2] < 0.02
