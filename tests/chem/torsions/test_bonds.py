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

from chemsuite.chem.torsions.bonds import dihedrals, torsions


def embedded(smiles: str) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    return mol


@pytest.mark.parametrize(
    ("smiles", "count"),
    [
        ("c1ccccc1-c1ccccc1", 1),  # biaryl
        ("CC(=O)NC", 1),  # the amide C-N is checked
        ("CCOC(=O)C", 2),  # ester: O-C(alkyl) and the C(=O)-O
        ("CCCC", 1),
        ("CC(C)(C)c1ccccc1", 0),  # tBu: turning it changes nothing
        ("FC(F)(F)c1ccccc1", 0),  # CF3 likewise
        ("C#CC(C)C", 0),  # next to a linear atom
        ("C1CCCCC1", 0),  # ring bonds
        ("CC", 0),  # nothing on either side
    ],
)
def test_rotatable_bonds(smiles: str, count: int) -> None:
    assert len(torsions(Chem.MolFromSmiles(smiles))) == count


def test_keys_do_not_depend_on_stored_hydrogens() -> None:
    plain = Chem.MolFromSmiles("CC(=O)Nc1ccc(O)cc1")
    assert [t.names for t in torsions(plain)] == [t.names for t in torsions(Chem.AddHs(plain))]


def test_tied_neighbors_are_all_measured() -> None:
    (biphenyl,) = torsions(Chem.MolFromSmiles("c1ccccc1-c1ccccc1"))
    assert [len(q) for q in biphenyl.quads] == [4, 4, 4, 4, 4]  # the ortho carbons are equivalent


def test_reference_atoms_come_from_the_local_environment() -> None:
    """A change three bonds away leaves the amide's level-2 reference atoms as they were."""
    near = Chem.MolFromSmiles("CC(=O)NCC")
    far = Chem.MolFromSmiles("CC(=O)NCCCl")
    for mol in (near, far):
        amide = next(t for t in torsions(mol) if {1, 3} == set(t.bond))
        ((a, _b, _c, _d),) = amide.quads[1]
        assert mol.GetAtomWithIdx(a).GetSymbol() == "O"  # the carbonyl O, in both
    key = {t.names[1] for t in torsions(near) if {1, 3} == set(t.bond)}
    assert key == {t.names[1] for t in torsions(far) if {1, 3} == set(t.bond)}


def test_the_coarse_level_merges_neighbors_that_differ_in_detail() -> None:
    """The ester O-CH2 of ethyl and propyl acetate: one shell sees CH3 against CH2 beyond the
    CH2, coarse neighbor types do not."""

    def ester(smiles: str, bond: tuple[int, int]):
        return next(t for t in torsions(Chem.MolFromSmiles(smiles)) if set(t.bond) == set(bond))

    ethyl, propyl = ester("CCOC(=O)C", (1, 2)), ester("CCCOC(=O)C", (2, 3))
    assert ethyl.names[1] != propyl.names[1]
    assert ethyl.names[2] == propyl.names[2]
    assert ethyl.names[2].startswith("2:")


def test_dihedrals_agree_with_rdkit() -> None:
    mol = embedded("CCOC(=O)c1ccccc1N")
    conf = mol.GetConformer()
    xyz = conf.GetPositions()
    quads = [q for t in torsions(mol) for level in t.quads for q in level]
    mine = dihedrals(xyz, quads)
    theirs = np.array([rdMolTransforms.GetDihedralDeg(conf, *q) % 360 for q in quads])
    diff = np.abs((mine - theirs + 180) % 360 - 180)
    assert diff.max() < 1e-6
