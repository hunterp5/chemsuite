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

"""The changing groups of matched pairs, laid out so a "from" and a "to" read as one change.

Every group is drawn the same way round: its attachment point on the left, the bond from it
pointing right, and any branch off that line above it rather than below. H → Me is then two
atoms in the same place. A "to" group is laid out on its "from" group where the two share a
shape: the largest part they have in common from the attachment point (atoms of any element,
so the Cl of 3-Cl-phenyl and the F of 3-F-phenyl count as the same place) keeps the "from"
group's coordinates, and the rest is drawn around it.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor, rdFMCS
from rdkit.Geometry import Point2D

#: a shared part that takes longer than this to find is not used (groups are small)
MCS_TIMEOUT_S = 1
_FLAT = 1e-3  # Å: an atom this close to the attachment line is on it


def _parse(group: str) -> Chem.Mol | None:
    """*group* (``[*:1]C``) as a molecule with its map numbers left out and its hydrogen
    kept (the hydrogen group is ``[*:1][H]``)."""
    params = Chem.SmilesParserParams()
    params.removeHs = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(group, params)
    if mol is None:
        return None
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return mol


def _attachment(mol: Chem.Mol) -> int | None:
    """The attachment point: the one dummy atom with one neighbor."""
    dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 1 or mol.GetAtomWithIdx(dummies[0]).GetDegree() != 1:
        return None
    return dummies[0]


def _compute(mol: Chem.Mol, pinned: dict[int, Point2D] | None = None) -> None:
    """RDKit's own 2D layout, which keeps *pinned* atoms exactly where they are put. The app
    prefers CoordGen for depiction (``core.depict``), which treats them as a rough guide, so
    that preference is lifted meanwhile."""
    prefer = rdDepictor.GetPreferCoordGen()
    rdDepictor.SetPreferCoordGen(False)
    try:
        with rdBase.BlockLogs():
            if pinned:
                rdDepictor.Compute2DCoords(mol, coordMap=pinned, canonOrient=False)
            else:
                rdDepictor.Compute2DCoords(mol)
    finally:
        rdDepictor.SetPreferCoordGen(prefer)


def _set_positions(mol: Chem.Mol, xy: np.ndarray) -> None:
    conformer = mol.GetConformer()
    for i, (x, y) in enumerate(xy):
        conformer.SetAtomPosition(i, (float(x), float(y), 0.0))


def _orient(mol: Chem.Mol, attach: int) -> None:
    """Turn *mol*'s 2D layout so the attachment is at the origin with its bond pointing
    right, then mirror it top to bottom if more of it hangs below that line than above."""
    xy = mol.GetConformer().GetPositions()[:, :2]
    xy = xy - xy[attach]
    neighbor = mol.GetAtomWithIdx(attach).GetNeighbors()[0].GetIdx()
    angle = float(np.arctan2(xy[neighbor, 1], xy[neighbor, 0]))
    turn = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
    xy = xy @ turn.T
    below = xy[:, 1] < -_FLAT
    above = xy[:, 1] > _FLAT
    if below.sum() > above.sum() or (below.sum() == above.sum() and xy[:, 1].sum() < -_FLAT):
        xy[:, 1] = -xy[:, 1]
    _set_positions(mol, xy)


def _layout(group: str) -> Chem.Mol | None:
    """*group* on its own, laid out the standard way round (see the module docstring)."""
    mol = _parse(group)
    if mol is None:
        return None
    attach = _attachment(mol)
    _compute(mol)
    if attach is not None:
        _orient(mol, attach)
    return mol


def _shared(reference: Chem.Mol, mol: Chem.Mol) -> list[tuple[int, int]]:
    """Atom pairs (reference, mol) of the largest part the two groups share from their
    attachment points, matched on shape (any element, any bond); [] if it is only that."""
    ref_attach, attach = _attachment(reference), _attachment(mol)
    if ref_attach is None or attach is None:
        return []
    params = rdFMCS.MCSParameters()
    params.AtomTyper = rdFMCS.AtomCompare.CompareAny
    params.BondTyper = rdFMCS.BondCompare.CompareAny
    params.BondCompareParameters.RingMatchesRingOnly = True
    params.BondCompareParameters.CompleteRingsOnly = True
    params.Timeout = MCS_TIMEOUT_S
    with rdBase.BlockLogs():
        found = rdFMCS.FindMCS([reference, mol], params)
    if found.canceled or found.numAtoms < 2:
        return []
    query = Chem.MolFromSmarts(found.smartsString)
    if query is None:
        return []
    with rdBase.BlockLogs():
        on_reference = reference.GetSubstructMatches(query, uniquify=False, maxMatches=200)
        on_mol = mol.GetSubstructMatches(query, uniquify=False, maxMatches=200)
    # The attachment points must meet. Among such matches: the most atoms of the same
    # element, then neighbor counts closest (a CH2 on a CH2 rather than on a CH3 branch), then
    # the reference's atoms highest up (branches above the line, as each group is drawn).
    best: list[tuple[int, int]] = []
    best_alike: tuple[float, ...] = (-1.0, -math.inf, -math.inf)
    height = reference.GetConformer().GetPositions()[:, 1]
    for ref_match in on_reference:
        if ref_attach not in ref_match:
            continue
        at = ref_match.index(ref_attach)
        for match in on_mol:
            if match[at] != attach:
                continue
            atoms = [
                (reference.GetAtomWithIdx(r), mol.GetAtomWithIdx(m))
                for r, m in zip(ref_match, match, strict=True)
            ]
            alike = (
                sum(a.GetAtomicNum() == b.GetAtomicNum() for a, b in atoms),
                -sum(abs(a.GetDegree() - b.GetDegree()) for a, b in atoms),
                round(float(height[list(ref_match)].sum()), 3),
            )
            if alike > best_alike:
                best, best_alike = list(zip(ref_match, match, strict=True)), alike
    return best


@lru_cache(maxsize=4096)
def group_layout(group: str, reference: str | None = None) -> Chem.Mol | None:
    """*group* (a matched pair's changing part, ``[*:1]C``) with 2D coordinates for drawing:
    the attachment on the left, pointing right. With *reference* (the "from" group of the
    pair), the part the two share is placed where *reference* has it. None if it cannot be
    read. The molecule is shared: copy it before changing it."""
    if reference is None or reference == group:
        return _layout(group)
    mol, ref = _parse(group), _layout(reference)
    if mol is None:
        return None
    pairs = _shared(ref, mol) if ref is not None else []
    if not pairs:
        return _layout(group)
    positions = ref.GetConformer().GetPositions()
    pinned = {m: Point2D(float(positions[r][0]), float(positions[r][1])) for r, m in pairs}
    try:
        _compute(mol, pinned)
    except (ValueError, RuntimeError):
        return _layout(group)
    attach = _attachment(mol)
    on_line = all(abs(positions[r][1]) <= _FLAT for r, _m in pairs)
    if attach is not None and on_line:  # nothing off the line pins which side the rest is on
        _orient(mol, attach)
    return mol
