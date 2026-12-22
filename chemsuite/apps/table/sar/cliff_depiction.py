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

"""The two compounds of an activity cliff, drawn to be compared at a glance.

The second compound is laid out on the first: the largest substructure they share (whole rings
only, elements and bond orders alike) keeps the first compound's coordinates, so the two are
drawn the same way round, and in each the atoms outside it, where they differ, are marked.
Unlike a matched pair (:func:`chemsuite.apps.table.sar.mmp.pair_depiction`) a cliff has no known
constant part, so the shared part is found (RDKit's FMCS), within :data:`MCS_TIMEOUT_S`.
"""

from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem, rdBase
from rdkit.Chem import rdFMCS
from rdkit.Geometry import Point2D

from chemsuite.apps.table.model.depict import depiction_mol, pinned_layout

#: a shared part not found in this long is not used: each compound is drawn as usual
MCS_TIMEOUT_S = 1
#: a shared part of fewer heavy atoms says nothing about how to lay the two out alike
MIN_SHARED = 3


@dataclass(frozen=True)
class CliffDrawing:
    """Both compounds with 2D coordinates, and the atoms and bonds of each that differ."""

    a: Chem.Mol
    a_atoms: list[int]
    a_bonds: list[int]
    b: Chem.Mol
    b_atoms: list[int]
    b_bonds: list[int]


def _outside(mol: Chem.Mol, matched: set[int]) -> tuple[list[int], list[int]]:
    """The atoms not in *matched*, and the bonds that touch one."""
    atoms = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in matched]
    bonds = [
        bond.GetIdx()
        for bond in mol.GetBonds()
        if bond.GetBeginAtomIdx() not in matched or bond.GetEndAtomIdx() not in matched
    ]
    return atoms, bonds


def cliff_depiction(mol_a: Chem.Mol, mol_b: Chem.Mol) -> CliffDrawing:
    """*mol_a* drawn as usual and *mol_b* laid out on it (see the module docstring)."""
    a = depiction_mol(mol_a)
    b = Chem.Mol(depiction_mol(mol_b))
    params = rdFMCS.MCSParameters()
    params.AtomTyper = rdFMCS.AtomCompare.CompareElements
    params.BondTyper = rdFMCS.BondCompare.CompareOrder
    params.BondCompareParameters.RingMatchesRingOnly = True
    params.BondCompareParameters.CompleteRingsOnly = True
    params.Timeout = MCS_TIMEOUT_S
    with rdBase.BlockLogs():
        found = rdFMCS.FindMCS([a, b], params)
    query = Chem.MolFromSmarts(found.smartsString) if found.numAtoms >= MIN_SHARED else None
    if query is None:
        return CliffDrawing(a, [], [], b, [], [])
    with rdBase.BlockLogs():
        match_a = a.GetSubstructMatch(query)
        match_b = b.GetSubstructMatch(query)
    if not match_a or not match_b:
        return CliffDrawing(a, [], [], b, [], [])
    positions = a.GetConformer().GetPositions()
    pinned = {
        j: Point2D(float(positions[i][0]), float(positions[i][1]))
        for i, j in zip(match_a, match_b, strict=True)
    }
    try:
        pinned_layout(b, pinned)
    except (ValueError, RuntimeError):
        b = Chem.Mol(depiction_mol(mol_b))
    a_atoms, a_bonds = _outside(a, set(match_a))
    b_atoms, b_bonds = _outside(b, set(match_b))
    return CliffDrawing(a, a_atoms, a_bonds, b, b_atoms, b_bonds)
