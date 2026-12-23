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

"""A ligand's rotatable bonds, as dihedrals to follow over a run (MD_ANALYSIS_PLAN, T3).

The ligand is read with its bond orders by :func:`chemsuite.apps.viewer.ligands.molecules.to_mol`
(heavy atoms). A bond is rotatable when RDKit's ``RotatableBondSmarts`` matches it (single,
not in a ring, neither end terminal nor in a triple bond), except:

- an amide's C(=O)–N, whose partial double bond holds it planar;
- a bond to a symmetric end, whose other neighbors are all terminal atoms of one element
  (CF3, C(CH3)3, CO2⁻, NO2): turning it gives the same molecule.

Each torsion is read through the lowest-indexed heavy neighbor on each side, and named by its
middle atoms (``Torsion C5'–O5'``).

Qt-free: RDKit, numpy and the structure.
"""

from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem.Lipinski import RotatableBondSmarts

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.structure.model import Structure

_AMIDE = Chem.MolFromSmarts("[CX3](=[OX1])-[#7]")


def _symmetric(atom: Chem.Atom, other: int) -> bool:
    """Whether every neighbor of *atom* but *other* is a terminal atom of one element."""
    rest = [n for n in atom.GetNeighbors() if n.GetIdx() != other]
    return bool(rest) and all(n.GetDegree() == 1 for n in rest) and (
        len({n.GetAtomicNum() for n in rest}) == 1)  # fmt: skip


def rotatable(
    s: Structure, residue: int, active=None, ccd=None
) -> list[tuple[str, tuple[int, int, int, int]]]:
    """The rotatable bonds of ligand *residue* of *s*: each torsion's name and its four atoms
    (indices into *s*)."""
    mol = molecules.to_mol(s, residue, active=active, ccd=ccd).mol
    index = s.indices(np.array([atom.GetIntProp("uid") for atom in mol.GetAtoms()], np.int64))
    amides = {frozenset(m[:1] + m[2:]) for m in mol.GetSubstructMatches(_AMIDE)}
    out = []
    for b, c in sorted(mol.GetSubstructMatches(RotatableBondSmarts)):
        if frozenset((b, c)) in amides:
            continue
        atom_b, atom_c = mol.GetAtomWithIdx(b), mol.GetAtomWithIdx(c)
        if _symmetric(atom_b, c) or _symmetric(atom_c, b):
            continue
        a = min(n.GetIdx() for n in atom_b.GetNeighbors() if n.GetIdx() != c)
        d = min(n.GetIdx() for n in atom_c.GetNeighbors() if n.GetIdx() != b)
        quartet = tuple(int(index[k]) for k in (a, b, c, d))
        if min(quartet) < 0:
            continue
        name = f"Torsion {s.name[quartet[1]]}–{s.name[quartet[2]]}"
        out.append((name, quartet))
    return out
