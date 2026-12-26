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
"""The bonds that came back are the bonds that went in (:mod:`chemsuite.chem.qm.intact`)."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

from chemsuite.chem.qm import intact


def _mol(smiles: str) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol


@pytest.mark.parametrize(
    "smiles",
    ["C1C2CC12", "C1C2CC1C2", "[NH3+]CC(=O)[O-]", "CS(=O)(=O)NC(F)(F)F", "Ic1ccccc1Br", "CSSC"],
)
def test_a_strained_or_crowded_molecule_is_still_itself(smiles) -> None:
    assert intact.changed(_mol(smiles)) == ""


def test_a_proton_that_crossed_is_named_with_both_its_bonds() -> None:
    mol = _mol("[NH3+]CC(=O)[O-]")
    held = mol.GetConformer()
    proton = next(a.GetIdx() for a in mol.GetAtomWithIdx(0).GetNeighbors() if a.GetSymbol() == "H")
    oxygen = held.GetAtomPosition(4)
    away = oxygen - held.GetAtomPosition(2)  # out along the C–O bond, clear of everything
    away.Normalize()
    held.SetAtomPosition(proton, oxygen + away * 0.97)
    assert intact.changed(mol) == f"N0–H{proton} broke, O4–H{proton} formed"


def test_a_metal_beside_an_anion_is_a_contact_and_not_a_bond() -> None:
    mol = Chem.MolFromSmiles("[Na+].[Cl-]")
    conformer = Chem.Conformer(2)
    conformer.SetAtomPosition(1, Point3D(2.36, 0.0, 0.0))
    mol.AddConformer(conformer)
    assert intact.changed(mol) == ""
