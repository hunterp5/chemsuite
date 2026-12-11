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
"""Rotatable bonds and their angles.

A bond is rotatable when it is a single bond outside any ring between two heavy atoms, neither
linear (sp), each with another heavy neighbor, and turning it moves something (not a CF3 or
tBu-like rotor). Amide C–N bonds count, so a cis amide is checked like any other torsion.
Angles are in degrees on [0, 360).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from .keys import Environment, key_hash


@dataclass(frozen=True)
class Torsion:
    """One rotatable bond b–c: its key at each level (most specific first, as text and hashed)
    and the atom quadruples its angle is measured from at that level."""

    bond: tuple[int, int]
    names: tuple[str, ...]
    keys: tuple[int, ...]
    quads: tuple[tuple[tuple[int, ...], ...], ...]


def torsions(mol: Chem.Mol) -> list[Torsion]:
    """The rotatable bonds of a sanitized molecule, in bond order."""
    env = Environment(mol)
    out = []
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.SINGLE or bond.IsInRing():
            continue
        b, c = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        atoms = (mol.GetAtomWithIdx(b), mol.GetAtomWithIdx(c))
        if any(a.GetAtomicNum() <= 1 for a in atoms):
            continue
        if any(a.GetHybridization() == Chem.HybridizationType.SP for a in atoms):
            continue
        if not env.side(b, c) or not env.side(c, b):
            continue
        if env.symmetric_rotor(b, c) or env.symmetric_rotor(c, b):
            continue
        names, quads = env.keys(b, c)
        out.append(Torsion((b, c), names, tuple(key_hash(n) for n in names), quads))
    return out


def dihedrals(xyz: np.ndarray, quads) -> np.ndarray:
    """The dihedral angle of each (a, b, c, d) row of *quads* in coordinates *xyz*, in degrees on
    [0, 360). *xyz* is (atoms, 3), or (conformers, atoms, 3) for every conformer at once
    (then the result is (conformers, quads))."""
    q = np.asarray(quads, np.int64).reshape(-1, 4)
    p0, p1, p2, p3 = (xyz[..., q[:, k], :] for k in range(4))
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.maximum(np.linalg.norm(b1, axis=-1), 1e-12)[..., None]
    v = b0 - (b0 * b1n).sum(axis=-1)[..., None] * b1n
    w = b2 - (b2 * b1n).sum(axis=-1)[..., None] * b1n
    x = (v * w).sum(axis=-1)
    y = (np.cross(b1n, v) * w).sum(axis=-1)
    return np.degrees(np.arctan2(y, x)) % 360.0
