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
"""Turning one rotatable bond of a conformer, for the Browser's what-if, and reading a bond's
angle across every conformer, for its ensemble."""

from __future__ import annotations

import numpy as np
from rdkit import Chem

from . import histogram
from .bonds import Torsion, dihedrals
from .library import Library


def side(mol: Chem.Mol, b: int, c: int) -> list[int]:
    """The atoms on *c*'s side of the bond b–c (*c* included), reached without crossing it."""
    seen, todo = {c}, [c]
    while todo:
        atom = todo.pop()
        for n in mol.GetAtomWithIdx(atom).GetNeighbors():
            j = n.GetIdx()
            if j not in seen and not (atom == c and j == b):
                seen.add(j)
                todo.append(j)
    return sorted(seen)


def turned(mol: Chem.Mol, conf_id: int, quad, angle: float) -> Chem.Mol:
    """A copy of *mol* whose conformer *conf_id* has the dihedral *quad* (a, b, c, d) at
    *angle* degrees. The smaller side of the bond moves; the other conformers are untouched."""
    a, b, c, d = (int(i) for i in quad)
    moved = side(mol, b, c)
    if b in moved:  # the bond is in a ring: it cannot be turned
        return Chem.Mol(mol)
    if 2 * len(moved) > mol.GetNumAtoms():  # move the other side, measured the other way
        a, b, c, d = d, c, b, a
        moved = side(mol, b, c)
    out = Chem.Mol(mol)
    conf = out.GetConformer(conf_id)
    xyz = np.asarray(conf.GetPositions(), np.float64)
    now = float(dihedrals(xyz, [(a, b, c, d)])[0])
    theta = np.radians(angle - now)
    axis = xyz[c] - xyz[b]
    axis /= max(np.linalg.norm(axis), 1e-12)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    rot = np.eye(3) + np.sin(theta) * k + (1 - np.cos(theta)) * (k @ k)  # Rodrigues
    xyz[moved] = (xyz[moved] - xyz[c]) @ rot.T + xyz[c]
    for i in moved:
        conf.SetAtomPosition(i, xyz[i].tolist())
    return out


def ensemble(mol: Chem.Mol, torsion: Torsion, library: Library) -> tuple[np.ndarray, np.ndarray]:
    """For each conformer of *mol*, in stored order: the bond's angle (as its score reads it,
    on [0, 360)) and its relative frequency (NaN without statistics)."""
    conformers = mol.GetConformers()
    if not conformers:
        return np.empty(0), np.empty(0)
    xyz = np.stack([np.asarray(c.GetPositions(), np.float64) for c in conformers])
    match = library.match(torsion)
    if match is None:
        angles = dihedrals(xyz, torsion.quads[-1][:1])[:, 0]
        return angles, np.full(len(angles), np.nan)
    every = dihedrals(xyz, torsion.quads[match.position])  # (conformers, quads)
    rel = histogram.at(library.hist[match.row].astype(np.float64), every).mean(axis=1)
    return every[:, 0], rel
