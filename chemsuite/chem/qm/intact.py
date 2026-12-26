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
"""Whether the molecule xtb handed back is the molecule it was given.

A tight-binding method knows nothing of bonds: it is given atoms and walks downhill, and where
downhill leads through a reaction it reacts. In the gas phase a zwitterion's does, nearly every
time — the ammonium's proton crosses to the carboxylate, or the chain comes apart — and xtb
exits 0 with a converged geometry and a good energy **of another molecule** (measured
2026-12-25, ``docs/qm/x4-review.md``). So every optimization is read back against the bonds that
went in, and one that changed them is refused by name.

Lengths are judged against the sum of the two covalent radii. The bounds sit in the empty space
between a strained bond and a broken one; ``docs/qm/x4-review.md`` says how empty it was measured
to be. **Metals are not judged**: a sodium beside a carboxylate is a contact and not a bond that
formed, and nothing says how long a drawn metal bond should be.
"""

from __future__ import annotations

import numpy as np
from rdkit import Chem

#: a bond longer than this many times its covalent radii has broken
BROKEN = 1.3
#: two atoms with no bond between them that are closer than this many times theirs have formed one
FORMED = 1.15

_NONMETALS = frozenset(
    {1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 52, 53, 54, 85, 86}
)


def ratios(mol: Chem.Mol, conformer: int = -1) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Every pair of nonmetal atoms (n, 2), whether each is bonded, and its distance as a
    multiple of the pair's covalent radii."""
    table = Chem.GetPeriodicTable()
    numbers = [atom.GetAtomicNum() for atom in mol.GetAtoms()]
    judged = np.array([number in _NONMETALS for number in numbers], bool)
    radii = np.array([table.GetRcovalent(number) for number in numbers], np.float64)
    first, second = np.triu_indices(len(numbers), 1)
    kept = judged[first] & judged[second]
    first, second = first[kept], second[kept]
    xyz = np.asarray(mol.GetConformer(conformer).GetPositions(), np.float64)
    apart = np.linalg.norm(xyz[first] - xyz[second], axis=1)
    bonded = Chem.GetAdjacencyMatrix(mol).astype(bool)[first, second]
    return np.column_stack([first, second]), bonded, apart / (radii[first] + radii[second])


def changed(mol: Chem.Mol, conformer: int = -1) -> str:
    """What *mol*'s geometry has done to its bonds (``N0–H8 broke, O4–H8 formed``), or ""."""
    pairs, bonded, ratio = ratios(mol, conformer)
    broke = pairs[bonded & (ratio > BROKEN)]
    formed = pairs[~bonded & (ratio < FORMED)]

    def name(pair: np.ndarray) -> str:
        return "–".join(f"{mol.GetAtomWithIdx(int(i)).GetSymbol()}{int(i)}" for i in pair)

    return ", ".join([f"{name(p)} broke" for p in broke] + [f"{name(p)} formed" for p in formed])
