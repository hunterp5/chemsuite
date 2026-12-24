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

"""Atoms, bonds and places on the paper made into a molecule.

Ported from MolScribe (Qian et al., J. Chem. Inf. Model. 2023, 63, 1925-1934; MIT,
``data/LICENSE-MolScribe.txt``) and checked to give its SMILES (``docs/extractor/m2-review.md``),
but for two things done better here: an R-group keeps its number, and a group in the middle of a
molecule (the NMe of a ring) gives up a hydrogen for each bond beyond the first.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence

from rdkit import Chem, rdBase

from .symbols import ABBREVIATIONS, RGROUPS, smiles_of

log = logging.getLogger(__name__)

#: bond kinds as the network numbers them; WEDGE and HASH point away from the first atom
SINGLE, DOUBLE, TRIPLE, AROMATIC, WEDGE, HASH = range(1, 7)
Bond = tuple[int, int, int]  # first atom, second atom, kind

_ORDERS = {
    SINGLE: Chem.BondType.SINGLE,
    DOUBLE: Chem.BondType.DOUBLE,
    TRIPLE: Chem.BondType.TRIPLE,
    AROMATIC: Chem.BondType.AROMATIC,
    WEDGE: Chem.BondType.SINGLE,
    HASH: Chem.BondType.SINGLE,
}
_WAYS = {WEDGE: Chem.BondDir.BEGINWEDGE, HASH: Chem.BondDir.BEGINDASH}
#: what RDKit raises for a molecule it cannot make sense of
_NOT_CHEMISTRY = (ValueError, RuntimeError, TypeError, KeyError)


#: C60 has 31
MOST_RINGS = 60
#: on an atom of the molecule made: which one of the drawing it is
SOURCE = "_drawnAtom"


def smiles_from(labels: list[str], places: list, bonds: list[Bond], shape: float = 1.0) -> str:
    """The SMILES of a drawing; "" when it is no molecule. *places* are 0 to 1 across the picture
    and down it, *shape* is its width over its height. Abbreviations are written out."""
    mol = molecule_from(labels, places, bonds, shape)
    if mol is None:
        return ""
    try:
        return Chem.MolToSmiles(mol)
    except _NOT_CHEMISTRY as error:  # a tangle of more rings than SMILES has numbers for
        log.info("no SMILES: %s", str(error).strip().splitlines()[:1])
        return ""


def molecule_from(
    labels: list[str], places: list, bonds: list[Bond], shape: float = 1.0
) -> Chem.Mol | None:
    """The same as a molecule, not sanitized where RDKit objects; its atoms that stand in the
    drawing have its index as ``SOURCE``."""
    if is_tangle(labels, bonds):
        return None
    with rdBase.BlockLogs():
        try:
            mol = _drawn(labels, bonds)
            points = [(x * shape * 10, y * 10) for x, y in places]
            return _expanded(_with_stereo(mol, points, bonds))
        except _NOT_CHEMISTRY as error:
            log.info("not a molecule: %s", str(error).strip().splitlines()[:1])
            return None


def is_tangle(labels: Sequence[str], bonds: Sequence[Bond]) -> bool:
    """Whether it has more rings than any molecule that is drawn: lettering or a picture, read as
    atoms that are all joined. RDKit cannot write such a one, and can crash on it."""
    return len(bonds) - len(labels) >= MOST_RINGS


def agree(one: str, other: str) -> bool:
    """Whether two SMILES are the same molecule, stereochemistry and R-group numbers aside: the
    recognizer misses both too often to count against a match."""
    plain = _plain(one)
    return plain is not None and plain == _plain(other)


def _plain(smiles: str) -> str | None:
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        if mol is None:
            return None
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
            if atom.GetAtomicNum() == 0:
                atom.SetIsotope(0)
        Chem.RemoveStereochemistry(mol)
        return Chem.MolToSmiles(Chem.RemoveHs(mol))


def _drawn(labels: list[str], bonds: list[Bond]) -> Chem.RWMol:
    mol = Chem.RWMol()
    for label in labels:
        name = label[1:-1] if label[0] == "[" else label
        atom = None
        if name not in RGROUPS and name not in ABBREVIATIONS:
            atom = Chem.AtomFromSmiles(label)
        if atom is None:
            atom = Chem.Atom("*")
            if name in RGROUPS and name[1:].isdigit():
                atom.SetIsotope(int(name[1:]))
            Chem.SetAtomAlias(atom, name)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetIntProp(SOURCE, mol.GetNumAtoms())
        mol.AddAtom(atom)
    for first, second, kind in bonds:
        mol.AddBond(first, second, _ORDERS[kind])
        if kind in _WAYS:
            mol.GetBondBetweenAtoms(first, second).SetBondDir(_WAYS[kind])
    return mol


def _with_stereo(mol: Chem.RWMol, points: list, bonds: list[Bond]) -> Chem.Mol:
    """The molecule with the stereochemistry its wedges and double bonds show. When RDKit objects
    on the way, what was worked out until then stands, as in MolScribe."""
    try:
        plain = mol.GetMol()
        Chem.SanitizeMol(plain)
        centers = [i for i, _ in Chem.FindMolChiralCenters(
            plain, includeUnassigned=True, includeCIP=False,
            useLegacyImplementation=False)]  # fmt: skip
        for bond in mol.GetBonds():
            if bond.GetBondType() == Chem.BondType.SINGLE:
                bond.SetBondDir(Chem.BondDir.NONE)
        # E and Z come from the places as if in space, the centers from the flat drawing
        mol.AddConformer(_conformer(points, flat=False))
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistryFrom3D(mol)
        mol.RemoveAllConformers()
        mol.AddConformer(_conformer(points, flat=True))
        Chem.SanitizeMol(mol)
        Chem.AssignChiralTypesFromBondDirs(mol)
        Chem.AssignStereochemistry(mol, force=True)
        wedges = _wedges(bonds)
        for center in centers:  # each wedge redrawn from its center
            for other, way in sorted(wedges.get(center, {}).items()):
                mol.RemoveBond(center, other)
                mol.AddBond(center, other, Chem.BondType.SINGLE)
                mol.GetBondBetweenAtoms(center, other).SetBondDir(way)
            Chem.AssignChiralTypesFromBondDirs(mol)
            Chem.AssignStereochemistry(mol, force=True)
        for atom in mol.GetAtoms():
            if atom.GetSymbol() != "C":
                atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    except _NOT_CHEMISTRY as error:
        log.info("stereochemistry not worked out: %s", str(error).strip().splitlines()[:1])
    return mol


def _conformer(points: list, *, flat: bool) -> Chem.Conformer:
    made = Chem.Conformer(len(points))
    made.Set3D(not flat)
    for i, (x, y) in enumerate(points):
        made.SetAtomPosition(i, (x, 1 - y, 0.0))
    return made


def _wedges(bonds: list[Bond]) -> dict[int, dict[int, Chem.BondDir]]:
    """Every wedge as seen from either end: a wedge from one is a hash from the other."""
    seen: dict[int, dict[int, Chem.BondDir]] = {}
    for first, second, kind in bonds:
        if kind in _WAYS:
            back = HASH if kind == WEDGE else WEDGE
            seen.setdefault(first, {})[second] = _WAYS[kind]
            seen.setdefault(second, {})[first] = _WAYS[back]
    return seen


def _bond_goes_last(center: Chem.Atom, other: int) -> None:
    """Keep the handedness of *center*, which RDKit counts by the order of its bonds, when the
    bond to *other* is about to be made anew. MolScribe does not, and turns such centers over."""
    order = [bond.GetOtherAtomIdx(center.GetIdx()) for bond in center.GetBonds()]
    if (len(order) - 1 - order.index(other)) % 2:
        center.InvertChirality()


def _expanded(mol: Chem.Mol) -> Chem.Mol:
    """The molecule with abbreviations and condensed formulas written out as atoms."""
    named = [a.GetIdx() for a in mol.GetAtoms() if Chem.GetAtomAlias(a)]
    if not named:
        return mol
    made = Chem.RWMol(mol)
    for atom in made.GetAtoms():
        atom.SetNumRadicalElectrons(0)
    gone = []
    for index in named:
        atom = made.GetAtomWithIdx(index)
        label = Chem.GetAtomAlias(atom)
        if label in RGROUPS or label.rstrip("*").isdigit():
            continue
        orders = {b.GetOtherAtomIdx(index): b.GetBondType() for b in atom.GetBonds()}
        count = int(sum(b.GetBondTypeAsDouble() for b in atom.GetBonds()))
        smiles = smiles_of(label, count)
        group = Chem.MolFromSmiles(smiles) if smiles else None
        if group is None:
            atom.SetIsotope(0)
            continue
        first = made.GetNumAtoms()
        for other in orders:
            _bond_goes_last(made.GetAtomWithIdx(other), index)
            made.RemoveBond(index, other)
        made = Chem.RWMol(Chem.CombineMols(made, group))
        for other, order in orders.items():
            made.AddBond(other, first, order)
        for atom in list(made.GetAtoms())[first:]:
            atom.SetNumRadicalElectrons(0)
        joined = made.GetAtomWithIdx(first)
        joined.SetNumExplicitHs(max(0, joined.GetNumExplicitHs() - max(0, count - 1)))
        gone.append(index)
    for index in sorted(gone, reverse=True):
        made.RemoveAtom(index)
    return made.GetMol()
