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

"""Stereocenters left open: which atoms and double bonds still need a configuration.

RDKit's ``FindPotentialStereo`` works on the graph, so it also names atoms of a cage that has
only one form: the bridgeheads of adamantane, cubane or memantine. Here a center is open only if
two isomers that differ there are different molecules, and, where a bridged ring is involved,
only if both can be built in three dimensions.
"""

from __future__ import annotations

import itertools
from functools import lru_cache

from rdkit import Chem, rdBase
from rdkit.Chem import rdDistGeom, rdMolDescriptors

from chemsuite.chem.sketch.convert import SketchError, atom_order, to_rdkit
from chemsuite.chem.sketch.model import Sketch, Stereo

#: With more open atoms than this (2 to the power of it isomers) not every isomer is tried.
MOST = 5
CW, CCW = Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW
Tags = tuple[Chem.ChiralType, ...]


def undefined(sketch: Sketch) -> tuple[set[int], set[int]]:
    """Stereocenters without a configuration, and double bonds that are neither E nor Z, as atom
    and bond ids. Wavy and crossed bonds say that it is unknown, so they are not open."""
    try:
        mol = to_rdkit(sketch)
    except SketchError:
        return set(), set()
    with rdBase.BlockLogs():
        potential = list(Chem.FindPotentialStereo(mol))
    missing = Chem.StereoSpecified.Unspecified
    order, bond_ids = atom_order(sketch), sorted(sketch.bonds)
    centers = [
        s.centeredOn
        for s in potential
        if s.type == Chem.StereoType.Atom_Tetrahedral and s.specified == missing
    ]
    bonds = set()
    for s in potential:
        if s.type == Chem.StereoType.Bond_Double and s.specified != Chem.StereoSpecified.Specified:
            bid = bond_ids[s.centeredOn]  # a bond drawn in line with its double bond is unknown too
            if not _said_unknown(sketch, bid):
                bonds.add(bid)
    if not centers:
        return set(), bonds
    numbered = Chem.Mol(mol)
    numbered.RemoveAllConformers()
    found = _open(numbered.ToBinary(), tuple(centers))
    return {order[i] for i in found}, bonds


def _said_unknown(sketch: Sketch, bid: int) -> bool:
    bond = sketch.bonds[bid]
    beside = [b for end in (bond.begin, bond.end) for _, b in sketch.bonds_of(end)]
    return any(b.stereo is Stereo.EITHER for b in beside)  # itself included


@lru_cache(maxsize=64)
def _open(packed: bytes, centers: tuple[int, ...]) -> frozenset[int]:
    """Which of *centers* tell the isomers that can exist apart."""
    mol = Chem.Mol(packed)

    def isomer(tags: Tags) -> tuple[str, Chem.Mol]:
        made = Chem.Mol(mol)
        for i, tag in zip(centers, tags, strict=True):
            made.GetAtomWithIdx(i).SetChiralTag(tag)
        # read back, so that tags that mean nothing are gone
        clean = Chem.MolFromSmiles(Chem.MolToSmiles(made))
        return ("", made) if clean is None else (Chem.MolToSmiles(clean), made)

    if len(centers) > MOST:
        base = (CW,) * len(centers)
        name = isomer(base)[0]
        turned = (base[:k] + (CCW,) + base[k + 1 :] for k in range(len(centers)))
        return frozenset(i for i, t in zip(centers, turned, strict=True) if isomer(t)[0] != name)

    names = {tags: isomer(tags) for tags in itertools.product((CW, CCW), repeat=len(centers))}
    cage = _cage(mol)
    if cage & set(centers):
        unset = Chem.ChiralType.CHI_UNSPECIFIED
        free = all(mol.GetAtomWithIdx(i).GetChiralTag() == unset for i in cage)
        exists: dict[Tags, bool] = {}  # by the configuration of the cage alone
        kept = {}
        for tags, (name, made) in names.items():
            key = tuple(tag for i, tag in zip(centers, tags, strict=True) if i in cage)
            if key not in exists:
                exists[key] = _can_exist(_cut_out(made, cage))
                if free:  # its mirror image can be built just as well
                    exists[tuple(CCW if tag == CW else CW for tag in key)] = exists[key]
            if exists[key]:
                kept[tags] = (name, made)
        names = kept or names  # when none could be built, that proves nothing
    return frozenset(centers[k] for k in _deciding({tags: n for tags, (n, _) in names.items()}))


def _deciding(names: dict[Tags, str]) -> set[int]:
    """The fewest places whose turning gives every isomer, all of them when there are several
    ways: both ends of 1,4-dimethylcyclohexane, but of quinuclidin-3-ol only the alcohol."""
    base, every = next(iter(names)), set(names.values())
    places = range(len(base))
    turned = {
        tags: frozenset(k for k in places if tags[k] != base[k]) for tags in names
    }  # which places differ from the base
    for size in range(len(base) + 1):
        enough = [
            set(chosen)
            for chosen in itertools.combinations(places, size)
            if {names[tags] for tags, at in turned.items() if at <= set(chosen)} == every
        ]
        if enough:
            return set().union(*enough)
    return set(places)


def _cage(mol: Chem.Mol) -> set[int]:
    """The atoms of the fused rings that hold a bridgehead."""
    bridgeheads: list[int] = []
    rdMolDescriptors.CalcNumBridgeheadAtoms(mol, atoms=bridgeheads)
    rings = [set(ring) for ring in mol.GetRingInfo().AtomRings()]
    out: set[int] = set(bridgeheads)
    grew = bool(out)
    while grew:
        more = out.union(*(ring for ring in rings if len(ring & out) > 1))
        grew = more != out
        out = more
    return out


def _cut_out(mol: Chem.Mol, cage: set[int]) -> Chem.Mol:
    """The cage with a methyl for each substituent."""
    part = Chem.RWMol(mol)
    beside = {n.GetIdx() for i in cage for n in mol.GetAtomWithIdx(i).GetNeighbors()} - cage
    for bond in mol.GetBonds():
        ends = {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
        if ends <= beside:
            part.RemoveBond(*ends)
        elif ends & beside and ends & cage:
            part.GetBondBetweenAtoms(*ends).SetBondType(Chem.BondType.SINGLE)
    for i in beside:
        part.ReplaceAtom(i, Chem.Atom(6))
    for i in sorted(set(range(mol.GetNumAtoms())) - cage - beside, reverse=True):
        part.RemoveAtom(i)
    return part.GetMol()


def _can_exist(part: Chem.Mol) -> bool:
    """Whether a configuration of a cage can be built in 3D."""
    params = rdDistGeom.ETKDGv3()
    params.randomSeed = 7
    params.maxIterations = 10  # with 5, quinuclidine is not always built
    with rdBase.BlockLogs():
        try:
            Chem.SanitizeMol(part)
            return rdDistGeom.EmbedMolecule(Chem.AddHs(part), params) >= 0
        except (ValueError, RuntimeError):  # cut out of an aromatic system it cannot be without
            return True
