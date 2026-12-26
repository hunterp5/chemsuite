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

"""Formula and masses of drawings against RDKit's of the same molecules, and by hand."""

from dataclasses import replace

import pytest
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from chemsuite.chem.sketch import composition, convert, library, salts, valence
from chemsuite.chem.sketch.model import RGROUP, Order, Sketch
from chemsuite.chem.sketch.reaction import from_text as reaction_from_text


def found(sketch: Sketch, atoms=None):
    return composition.of(sketch, valence.check(sketch), atoms)


SMILES = [
    *(entry.smiles for entry in (*salts.TABLE, *library.TABLE)),
    "CC(=O)Oc1ccccc1C(=O)O", "[13CH3]C([2H])([2H])O", "C[N+](C)(C)C", "[O-]C(=O)CC(=O)[O-]",
    "F[P-](F)(F)(F)(F)F", "[Ca+2]", "C[CH]C", "N->[Pt](Cl)(Cl)<-N",
]  # fmt: skip


@pytest.mark.parametrize("smiles", SMILES)
def test_a_molecule_gives_what_the_table_gives(smiles):
    mol = Chem.MolFromSmiles(smiles)
    got = found(convert.from_text(smiles))
    assert got.formula == rdMolDescriptors.CalcMolFormula(mol)
    assert got.weight == pytest.approx(Descriptors.MolWt(mol), abs=1e-9)
    assert got.exact == pytest.approx(Descriptors.ExactMolWt(mol), abs=1e-9)


def test_masses_by_hand():
    got = found(convert.from_text("O"))
    assert got.weight == pytest.approx(18.015, abs=1e-3)  # IUPAC 2021 weights
    assert got.exact == pytest.approx(18.010565, abs=1e-5)  # 2 x 1.00782503 + 15.99491462


def test_part_of_a_molecule_is_counted_as_drawn():
    sketch = convert.from_text("CCO")
    carbon, middle, oxygen = sorted(sketch.atoms)
    assert found(sketch, [carbon]).formula == "CH3"
    assert found(sketch, [middle, oxygen]).formula == "CH3O"
    whole = found(sketch).weight
    assert sum(found(sketch, [a]).weight for a in sketch.atoms) == pytest.approx(whole)


def test_hydrogens_that_are_drawn_are_counted_once():
    sketch = convert.from_mol(Chem.AddHs(Chem.MolFromSmiles("CO")))
    assert found(sketch).formula == "CH4O"


@pytest.mark.parametrize("symbol", [RGROUP, "A"])
def test_a_query_atom_has_none_but_the_rest_does(symbol):
    sketch = convert.from_text("CCC")
    first, *rest = sorted(sketch.atoms)
    sketch.atoms[first] = replace(sketch.atoms[first], symbol=symbol)
    assert found(sketch) is None
    assert found(sketch, rest) is not None
    assert found(Sketch()) is None


def test_a_bad_valence_and_a_query_bond_have_none():
    sketch = convert.from_text("CC(C)(C)C")
    bid = min(sketch.bonds)
    sketch.bonds[bid] = replace(sketch.bonds[bid], order=Order.DOUBLE)
    assert found(sketch) is None
    sketch.bonds[bid] = replace(sketch.bonds[bid], order=Order.ANY)
    assert found(sketch) is None


def test_a_reaction_has_none_but_its_components_do():
    sketch = reaction_from_text("CCO>>CC=O")
    assert found(sketch) is None
    side = sketch.fragment(min(sketch.atoms))
    assert found(sketch, side).formula == "C2H6O"
