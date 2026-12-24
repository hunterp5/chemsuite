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
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.qm import elements, molecule
from chemsuite.apps.viewer.qm.errors import QmError


def test_charge_and_spin_are_the_molecules_own(aspirin) -> None:
    prepared = molecule.prepared(aspirin)
    assert prepared.charge == -1  # the carboxylate, not a neutral default
    assert prepared.unpaired == 0
    assert prepared.atoms == aspirin.GetNumAtoms() == 20


def test_xyz_holds_every_atom_in_order(ethane) -> None:
    lines = molecule.to_xyz(ethane).splitlines()
    assert lines[0] == "8"
    assert lines[1] == ""  # never the molecule's name: a newline in one breaks parsers
    symbols = [line.split()[0] for line in lines[2:]]
    assert symbols == [atom.GetSymbol() for atom in ethane.GetAtoms()]
    written = np.array([[float(value) for value in line.split()[1:]] for line in lines[2:]])
    assert np.allclose(written, ethane.GetConformer().GetPositions(), atol=1e-9)


def test_geometry_comes_back_onto_the_same_molecule(aspirin) -> None:
    """The bond orders, charges and atom order are the caller's, not perceived afresh."""
    moved = molecule.from_xyz(molecule.to_xyz(aspirin), aspirin)
    assert Chem.MolToSmiles(moved) == Chem.MolToSmiles(aspirin)
    assert moved.GetConformer().Is3D()
    deviation = np.abs(
        moved.GetConformer().GetPositions() - aspirin.GetConformer().GetPositions()
    ).max()
    assert deviation < 1e-9
    assert moved is not aspirin  # a copy, so the pose the caller holds is not moved under it


def test_a_molecule_with_no_conformer_is_refused() -> None:
    with pytest.raises(QmError, match="no 3D conformer"):
        molecule.prepared(Chem.AddHs(Chem.MolFromSmiles("CC")))


def test_implicit_hydrogens_are_refused_not_added() -> None:
    """Adding them would change the geometry being measured, which is the caller's to decide."""
    mol = Chem.MolFromSmiles("CCO")
    assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
    with pytest.raises(QmError, match="6 implicit hydrogens"):
        molecule.prepared(mol)


def test_an_element_without_parameters_is_refused_by_name() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("[U]"))
    assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
    with pytest.raises(QmError, match="no parameters for U.*up to Rn"):
        molecule.prepared(mol)


def test_an_open_shell_molecule_is_refused() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("[CH3]"))
    assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
    assert molecule.unpaired_of(mol) == 1
    with pytest.raises(QmError, match="1 unpaired electron"):
        molecule.prepared(mol)


@pytest.mark.parametrize(
    ("text", "complaint"),
    [
        ("", "nothing in it"),
        ("two\n\nC 0 0 0\n", "atom count"),
        ("1\n\nC 0 0\n", "cannot read"),
        ("1\n\nC x 0 0\n", "cannot read"),
        ("2\n\nC 0 0 0\n", "says 2 atoms and has 1"),
    ],
)
def test_a_geometry_file_that_cannot_be_read_is_refused(ethane, text, complaint) -> None:
    with pytest.raises(QmError, match=complaint):
        molecule.from_xyz(text, ethane)


def test_a_geometry_for_a_different_molecule_is_refused(ethane, aspirin) -> None:
    with pytest.raises(QmError, match="20 atoms where the molecule has 8"):
        molecule.from_xyz(molecule.to_xyz(aspirin), ethane)
    swapped = molecule.to_xyz(ethane).replace("C  ", "N  ", 1)
    with pytest.raises(QmError, match="has N where the molecule has C"):
        molecule.from_xyz(swapped, ethane)


def test_what_gfn_covers() -> None:
    assert elements.covered(1) and elements.covered(elements.HEAVIEST_Z)
    assert not elements.covered(elements.HEAVIEST_Z + 1)
    assert not elements.covered(0)  # RDKit's dummy atom
    assert elements.uncovered([6, 92, 1, 92]) == [92]  # each once, in order
    assert elements.symbol(86) == "Rn"
    assert elements.symbol(0) == "a dummy atom"
