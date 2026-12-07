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
"""The redocking control: how far a pose landed from the pose it came from."""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.macromolecule.dock import control


def _mol(smiles: str = "CCO") -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    return mol


def _moved(mol: Chem.Mol, by: float) -> Chem.Mol:
    out = Chem.Mol(mol)
    conformer = out.GetConformer()
    positions = conformer.GetPositions() + np.array([by, 0.0, 0.0])
    for i, xyz in enumerate(positions):
        conformer.SetAtomPosition(i, xyz.tolist())
    return out


def test_a_pose_is_measured_where_it_stands() -> None:
    mol = _mol()
    assert control.pose_rmsd(mol, mol) == 0.0
    # the whole molecule a known distance off: that distance, not zero (nothing is aligned)
    assert control.pose_rmsd(_moved(mol, 1.5), mol) == pytest.approx(1.5)
    assert control.pose_rmsd(_moved(mol, 3.0), mol) > control.SUCCESS_RMSD


def test_hydrogens_and_symmetry_do_not_change_the_answer() -> None:
    mol = _mol()
    assert control.pose_rmsd(Chem.RemoveHs(_moved(mol, 1.5)), mol) == pytest.approx(1.5)
    # a ring flipped onto itself is the same pose: the atoms are matched by symmetry
    ring = _mol("c1ccccc1")
    flipped = Chem.RenumberAtoms(ring, [3, 4, 5, 0, 1, 2, 9, 10, 11, 6, 7, 8])
    assert control.pose_rmsd(flipped, ring) < 1e-6


def test_what_cannot_be_measured_is_none() -> None:
    mol = _mol()
    assert control.pose_rmsd(mol, _mol("CCCO")) is None  # a different molecule
    assert control.pose_rmsd(None, mol) is None
    assert control.pose_rmsd(Chem.MolFromSmiles("CCO"), mol) is None  # no conformer
