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
from rdkit import Chem
from rdkit.Chem import rdDepictor

from chemsuite.apps.table.sar.cliff_depiction import cliff_depiction


def _xy(mol: Chem.Mol) -> np.ndarray:
    return mol.GetConformer().GetPositions()[:, :2]


def test_the_second_compound_is_laid_out_on_the_first() -> None:
    a = Chem.MolFromSmiles("Clc1ccc(cc1)C(=O)NCCN1CCOCC1")
    b = Chem.MolFromSmiles("Fc1ccc(cc1)C(=O)NCCN1CCOCC1")
    drawn = cliff_depiction(a, b)
    query = Chem.MolFromSmarts("c1ccc(cc1)C(=O)NCCN1CCOCC1")
    on_a = drawn.a.GetSubstructMatch(query)
    on_b = drawn.b.GetSubstructMatch(query)
    assert np.allclose(_xy(drawn.a)[list(on_a)], _xy(drawn.b)[list(on_b)], atol=1e-4)
    # the halogen is what differs, and the bond to it
    assert [drawn.a.GetAtomWithIdx(i).GetSymbol() for i in drawn.a_atoms] == ["Cl"]
    assert [drawn.b.GetAtomWithIdx(i).GetSymbol() for i in drawn.b_atoms] == ["F"]
    assert len(drawn.a_bonds) == len(drawn.b_bonds) == 1


def test_the_first_compound_keeps_its_own_drawing() -> None:
    a = Chem.MolFromSmiles("c1ccccc1CCO")
    rdDepictor.Compute2DCoords(a)
    before = _xy(a).copy()
    drawn = cliff_depiction(a, Chem.MolFromSmiles("c1ccccc1CCN"))
    assert np.allclose(_xy(drawn.a), before) and np.allclose(_xy(a), before)


def test_unrelated_compounds_are_drawn_as_usual_with_nothing_marked() -> None:
    drawn = cliff_depiction(Chem.MolFromSmiles("CCO"), Chem.MolFromSmiles("c1ccncc1"))
    assert drawn.b.GetNumConformers() == 1
    assert drawn.a_atoms == drawn.b_atoms == drawn.a_bonds == drawn.b_bonds == []


def test_the_app_s_coordgen_preference_is_left_as_it_was() -> None:
    prefer = rdDepictor.GetPreferCoordGen()
    try:
        rdDepictor.SetPreferCoordGen(True)
        cliff_depiction(Chem.MolFromSmiles("c1ccccc1CCO"), Chem.MolFromSmiles("c1ccccc1CCCO"))
        assert rdDepictor.GetPreferCoordGen()
    finally:
        rdDepictor.SetPreferCoordGen(prefer)
