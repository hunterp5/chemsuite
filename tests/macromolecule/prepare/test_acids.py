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


"""The phosphorus and sulfonyl OH groups that lose their proton by rule."""

from __future__ import annotations

import pytest
from rdkit import Chem

from chemsuite.macromolecule.prepare import acids

ADP = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O"


@pytest.mark.parametrize(
    ("smiles", "charge", "left"),
    [
        (ADP, -3, 0),  # every phosphate OH, the terminal one's second too
        ("COP(=O)(O)O", -2, 0),  # a monoester: both OH
        ("CP(=O)(O)O", -2, 0),  # a phosphonate: both OH
        ("COP(=O)(O)OC", -1, 0),  # a diester
        ("CS(=O)(=O)O", -1, 0),  # a sulfonic acid
        ("COS(=O)(=O)O", -1, 0),  # a sulfate monoester
        ("CC(=O)O", 0, 1),  # a carboxylic acid is the model's
        ("COP(=O)([O-])O", -2, 0),  # one already ionized: the other goes
    ],
)
def test_every_phosphorus_and_sulfonyl_oh_goes(smiles, charge, left) -> None:
    mol = Chem.MolFromSmiles(smiles)
    done = acids.ionised(mol, acids.strong_acids(mol))
    assert Chem.GetFormalCharge(done) == charge
    oh = Chem.MolFromSmarts("[OX2H1]")
    ribose = 2 if smiles == ADP else 0  # the ribose's two OH are not acids
    assert len(done.GetSubstructMatches(oh)) == left + ribose
    # the oxygens made so are the ones the model is then told to hold
    assert set(acids.held(done)) >= set(acids.strong_acids(mol))


def test_an_oxygen_bonded_elsewhere_is_left_alone() -> None:
    mol = Chem.MolFromSmiles("COP(=O)(O)O")
    first, second = acids.strong_acids(mol)
    assert acids.strong_acids(mol, skip=[first]) == [second]
    every = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "O"]
    assert acids.strong_acids(mol, skip=every) == []
