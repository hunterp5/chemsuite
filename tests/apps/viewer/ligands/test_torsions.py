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

"""A ligand's torsions graded where it sits in its protein (the viewer's torsion mode)."""

from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.ligands import molecules, poses
from chemsuite.apps.viewer.ligands.torsions import describe, grade_ligand, pose_smiles
from chemsuite.chem.torsions import histogram
from chemsuite.chem.torsions.library import shipped
from chemsuite.chem.torsions.rotate import turned
from chemsuite.chem.torsions.score import GREEN, RED

from ..conftest import load, only_ligand, without_file_components


def test_each_graded_bond_is_two_atoms_of_the_ligand() -> None:
    s = load("3be2.cif.gz")  # VEGFR2's type II inhibitor: ten rotatable bonds
    residue = only_ligand(s)
    grades = grade_ligand(s, residue, shipped())
    assert grades is not None and len(grades.graded) == len(grades.bonds) >= 5
    assert (s.residue_of[grades.bonds] == residue).all()
    bonded = {tuple(sorted(pair)) for pair in s.bonds.tolist()}
    assert all(tuple(sorted(pair)) in bonded for pair in grades.bonds.tolist())
    assert not grades.guessed  # the file defines its component


def test_a_bond_turned_to_its_rarest_angle_in_the_structure_reads_red() -> None:
    library = shipped()
    s = load("3htb.cif.gz")  # lysozyme with 2-propylphenol
    residue = only_ligand(s)
    before = grade_ligand(s, residue, library)
    assert before is not None
    k = next(i for i, g in enumerate(before.graded) if g.score.grade == GREEN and
             g.hist is not None)  # fmt: skip
    g = before.graded[k]
    rarest = (np.argmin(g.hist) + 0.5) * 360.0 / histogram.BINS
    mol = molecules.to_mol(s, residue).mol
    quad = g.torsion.quads[g.position][0]
    moved = turned(mol, -1, quad, rarest)
    xyz = s.xyz(0).copy()
    index = s.index_of_uid
    for atom, where in zip(mol.GetAtoms(), moved.GetConformer().GetPositions(), strict=True):
        xyz[index[atom.GetIntProp("uid")]] = where
    after = grade_ligand(s.with_coords(xyz), residue, library)
    assert after is not None
    same = next(x for x in after.graded if x.torsion.bond == g.torsion.bond)
    assert same.score.grade == RED


def test_a_ligand_whose_bond_orders_were_guessed_is_graded_and_says_so() -> None:
    s = without_file_components(load("3be2.cif.gz"))
    residue = only_ligand(s)
    grades = grade_ligand(s, residue, shipped())
    assert grades is not None and grades.guessed
    assert describe(s, grades, 0)[-1] == "Bond orders guessed"


def test_a_pose_keeps_its_own_bond_orders_through_its_smiles() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)Nc1ccc(OCC(=O)N(C)C)cc1"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    pose = poses.from_mol(Chem.RemoveHs(mol))
    library = shipped()
    guessed = grade_ligand(pose, 0, library)
    hinted = grade_ligand(pose, 0, library, smiles=pose_smiles(mol))
    assert guessed is not None and guessed.guessed
    assert hinted is not None and not hinted.guessed


def test_the_bond_line_names_atoms_by_the_structure_s_atom_names() -> None:
    s = load("3be2.cif.gz")
    grades = grade_ligand(s, only_ligand(s), shipped())
    assert grades is not None
    parts = describe(s, grades, 0)
    b, c = (str(s.name[a]) for a in grades.bonds[0])
    assert parts[0] == s.residue_label(grades.residue) and parts[1] == f"{b}–{c}"
    assert parts[2].endswith("°") and parts[4].startswith("Strain ")
