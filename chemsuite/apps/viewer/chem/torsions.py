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
"""A ligand's rotatable bonds graded against crystal statistics where it sits in its protein
(:mod:`chemsuite.chem.torsions`, docs/TORSION_PLAN.md): the Macromolecule Viewer's torsion mode.

The ligand is read with its bond orders by :func:`.ligands.to_mol` (heavy atoms; a SMILES hint
first, as a docked pose gives one), and each graded bond is given back by the structure's own
atoms, so it can be drawn on the structure and named by its atom names. A ligand whose bond
orders had to be guessed from its geometry is graded all the same and marked ``guessed``.

Qt-free: RDKit, numpy and the structure.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.chem.torsions.graded import BASIS, GRADE_NAMES, Graded, grade_conformer, signed
from chemsuite.chem.torsions.library import Library

from . import ligands


@dataclass(frozen=True)
class LigandGrades:
    """One ligand residue's rotatable bonds, worst first."""

    residue: int
    guessed: bool  # its bond orders were guessed from its geometry
    graded: tuple[Graded, ...]
    bonds: np.ndarray  # int64 (n, 2): each graded bond's two atoms, as structure atom indices
    #: the molecule the grades were read from, kept so a strain profile can be scanned on it
    #: (docs/TORSION_PLAN.md Q6c): every ``graded`` torsion indexes into this molecule, so
    #: nothing is rebuilt or remapped to turn one of its bonds
    mol: Chem.Mol

    @property
    def strain(self) -> float:
        return float(sum(g.score.strain for g in self.graded))

    def count(self, grade: str) -> int:
        return sum(g.score.grade == grade for g in self.graded)


def grade_ligand(
    structure: Structure,
    residue: int,
    library: Library,
    active: np.ndarray | None = None,
    model: int = 0,
    smiles: str | None = None,
) -> LigandGrades | None:
    """Ligand residue *residue* graded in model *model* (None: no rotatable bond, or RDKit
    could not read it)."""
    try:
        ligand = ligands.to_mol(structure, residue, smiles=smiles, active=active, model=model)
        graded = grade_conformer(ligand.mol, -1, library)
    except (ValueError, RuntimeError):
        return None
    if not graded:
        return None
    index = structure.index_of_uid
    atoms = [index[a.GetIntProp("uid")] for a in ligand.mol.GetAtoms()]
    bonds = np.array([[atoms[b], atoms[c]] for b, c in (g.torsion.bond for g in graded)],
                     np.int64)  # fmt: skip
    return LigandGrades(residue, ligand.guessed, tuple(graded), bonds, ligand.mol)


def describe(structure: Structure, grades: LigandGrades, k: int) -> list[str]:
    """Bond *k*'s line in parts: the ligand and the bond by atom names, the angle, the grade,
    the strain, what its histogram was read at, and whether the bond orders were guessed."""
    g = grades.graded[k]
    b, c = (str(structure.name[a]) for a in grades.bonds[k])
    s = g.score
    parts = [
        structure.residue_label(grades.residue),
        f"{b}–{c}",
        f"{round(signed(s.angle))}°",
        GRADE_NAMES[s.grade],
        f"Strain {s.strain:.2f}",
    ]
    if s.level >= 0:
        parts.append(f"{BASIS[s.level]}, {round(s.count):,} seen")
    if grades.guessed:
        parts.append("Bond orders guessed")
    return parts


def pose_smiles(mol: Chem.Mol) -> str:
    """A pose's SMILES as the hint its grading reads it with, so its own bond orders hold."""
    return Chem.MolToSmiles(Chem.RemoveHs(mol, sanitize=False))
