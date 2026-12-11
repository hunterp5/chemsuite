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
"""A rotatable bond's environment key, at five levels, and the atoms its angle is measured from.

Levels, most specific first (:data:`LEVELS`):

- 4: the two bond atoms, their heavy neighbors and those neighbors' heavy neighbors;
- 3: the two bond atoms and their heavy neighbors;
- 2: the two bond atoms and their heavy neighbors, the neighbors typed coarsely;
- 1: the two bond atoms;
- 0: the bond atoms' hybridization only.

An atom's type (:func:`atom_types`) is its element, aromaticity, heavy degree, total hydrogen
count, charge and ring membership, so a structure keys the same whether its hydrogens are
stored as atoms or not. Its coarse type (:func:`coarse_types`) is its element and whether it is
aromatic, unsaturated or neither. The angle at a level is measured from each side's highest-ranked
neighbor, ranked by what that level's key sees of it and nothing further away: two molecules
with the same key always measure from equivalent atoms. Neighbors that tie are equivalent at
that level, so every combination of them is measured (all neighbors at levels 1 and 0).
"""

from __future__ import annotations

import hashlib
from itertools import product

from rdkit import Chem

LEVELS = (4, 3, 2, 1, 0)
#: levels that see the bond's neighbors
WITH_NEIGHBORS = (4, 3, 2)
Quads = tuple[tuple[int, ...], ...]
_HYBRID = {
    Chem.HybridizationType.SP: "sp",
    Chem.HybridizationType.SP2: "sp2",
    Chem.HybridizationType.SP3: "sp3",
}


def heavy_neighbors(atom: Chem.Atom) -> list[int]:
    return [n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() > 1]


def atom_types(mol: Chem.Mol) -> list[str]:
    """Each atom's local type; hydrogens get an empty type (they are never keyed)."""
    out = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() <= 1:
            out.append("")
            continue
        charge = atom.GetFormalCharge()
        out.append(
            f"{atom.GetSymbol()}{'a' if atom.GetIsAromatic() else ''}"
            f"{len(heavy_neighbors(atom))}h{atom.GetTotalNumHs(includeNeighbors=True)}"
            f"{f'{charge:+d}' if charge else ''}{'r' if atom.IsInRing() else ''}"
        )
    return out


def coarse_types(mol: Chem.Mol) -> list[str]:
    """Each atom's element, with ``a`` when aromatic or ``u`` when it has a multiple bond."""
    out = []
    for atom in mol.GetAtoms():
        if atom.GetIsAromatic():
            mark = "a"
        elif any(
            b.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE) for b in atom.GetBonds()
        ):
            mark = "u"
        else:
            mark = ""
        out.append(f"{atom.GetSymbol()}{mark}")
    return out


def hybridization(atom: Chem.Atom) -> str:
    return _HYBRID.get(atom.GetHybridization(), "x")


class Environment:
    """Types and neighbor lists of one molecule, worked out once for all its bonds."""

    def __init__(self, mol: Chem.Mol) -> None:
        self.mol = mol
        self.types = atom_types(mol)
        self.coarse = coarse_types(mol)
        self.neighbors = [heavy_neighbors(a) for a in mol.GetAtoms()]

    def rank3(self, a: int, toward: int) -> str:
        """Neighbor *a* of bond atom *toward*: its type and its own other neighbors' types."""
        rest = sorted(self.types[x] for x in self.neighbors[a] if x != toward)
        return f"{self.types[a]}({','.join(rest)})"

    def side(self, b: int, c: int) -> list[int]:
        return [a for a in self.neighbors[b] if a != c]

    def symmetric_rotor(self, b: int, c: int) -> bool:
        """A side that turning changes nothing on: three identical terminal groups (CF3, tBu)."""
        side = self.side(b, c)
        if len(side) != 3 or any(len(self.neighbors[a]) != 1 for a in side):
            return False
        return len({self.rank3(a, b) for a in side}) == 1

    def keys(self, b: int, c: int) -> tuple[tuple[str, ...], tuple[Quads, ...]]:
        """Bond b–c's key at each level (:data:`LEVELS` order) and the atom quadruples
        (a, b, c, d) its angle is measured from there."""
        sb, sc = self.side(b, c), self.side(c, b)
        keys: list[str] = []
        quads: list[Quads] = []
        for level in LEVELS:
            if level == 4:
                rb = {a: self.rank3(a, b) for a in sb}
                rc = {d: self.rank3(d, c) for d in sc}
            elif level == 3:
                rb = {a: self.types[a] for a in sb}
                rc = {d: self.types[d] for d in sc}
            elif level == 2:
                rb = {a: self.coarse[a] for a in sb}
                rc = {d: self.coarse[d] for d in sc}
            else:
                rb, rc = dict.fromkeys(sb, ""), dict.fromkeys(sc, "")
            if level == 0:
                one = hybridization(self.mol.GetAtomWithIdx(b))
                two = hybridization(self.mol.GetAtomWithIdx(c))
            elif level == 1:
                one, two = self.types[b], self.types[c]
            else:
                one = f"{self.types[b]}[{','.join(sorted(rb.values()))}]"
                two = f"{self.types[c]}[{','.join(sorted(rc.values()))}]"
            keys.append(f"{level}:{min(one, two)}~{max(one, two)}")
            top_b, top_c = max(rb.values()), max(rc.values())
            ends_b = [a for a, r in rb.items() if r == top_b]
            ends_c = [d for d, r in rc.items() if r == top_c]
            quads.append(tuple((a, b, c, d) for a, d in product(ends_b, ends_c)))
        return tuple(keys), tuple(quads)


def key_hash(key: str) -> int:
    """A key as the 64-bit number the library is indexed by."""
    return int.from_bytes(hashlib.blake2b(key.encode(), digest_size=8).digest(), "little")
