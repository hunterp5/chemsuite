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
"""What the atoms of a structure can do: donate or accept a hydrogen bond, carry a charge,
stack, lie hydrophobic, give a halogen bond or a metal's coordination.

Amino acids get their features from atom names; ligands and other small molecules from their
RDKit molecule with bond orders (:func:`.molecules.to_mol`); waters are donors and acceptors.
:mod:`.interactions` reads them on both sides of every pair it judges.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem

from ..structure.model import AMINO, ION, WATER, Structure
from . import molecules

# Amino-acid features by atom name ("*": every amino acid)
_DONORS = {"*": {"N"}, "ARG": {"NE", "NH1", "NH2"}, "ASN": {"ND2"}, "GLN": {"NE2"},
           "HIS": {"ND1", "NE2"}, "LYS": {"NZ"}, "SER": {"OG"}, "THR": {"OG1"}, "TYR": {"OH"},
           "TRP": {"NE1"}, "CYS": {"SG"}}  # fmt: skip
_ACCEPTORS = {"*": {"O", "OXT"}, "ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}, "ASN": {"OD1"},
              "GLN": {"OE1"}, "HIS": {"ND1", "NE2"}, "SER": {"OG"}, "THR": {"OG1"},
              "TYR": {"OH"}, "MET": {"SD"}, "CYS": {"SG"}}  # fmt: skip
_POSITIVE = {"ARG": {"NE", "NH1", "NH2"}, "LYS": {"NZ"}}
_NEGATIVE = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}, "*": {"OXT"}}
_BENZENE = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
_RINGS = {
    "PHE": (_BENZENE,),
    "TYR": (_BENZENE,),
    "HIS": (("CG", "ND1", "CD2", "CE1", "NE2"),),
    "TRP": (("CG", "CD1", "NE1", "CE2", "CD2"), ("CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2")),
}
#: Li Na Mg K Ca Mn Fe Co Ni Cu Zn Cd Hg
METALS = {3, 11, 12, 19, 20, 25, 26, 27, 28, 29, 30, 48, 80}
_HALOGENS = {17, 35, 53}  # Cl Br I (fluorine makes no halogen bond)
_POSITIVE_SMARTS = [
    Chem.MolFromSmarts(s)
    for s in (
        "[NX3;H2,H1;!$(N-[C,S,P]=[O,S,N]);!$(N-a);!$(N-[#7,#8])]",  # primary, secondary amines
        "[NX3;H0;!$(N-[C,S,P]=[O,S,N]);!$(N-a);!$(N-[#7,#8]);!$(N-C=C)]",  # tertiary amines
        "[NX3][CX3](=[NX2;!a])[NX3]",  # guanidine
        "[CX3;!$(C-[NX3]-[#6]=O)](=[NX2;!a])[NX3;!a]",  # amidine
        "[#7+;!$([#7+]-[O-]);!$([#7+]=O)]",
    )
]
_NEGATIVE_SMARTS = [
    Chem.MolFromSmarts(s)
    for s in (
        "[CX3](=O)[OX2H1,OX1-]",  # carboxylic acid
        "[SX4,PX4](=O)[OX2H1,OX1-]",  # sulfonic, phosphonic, phosphate
        "c1nn[nH]n1",  # tetrazole
        "[#8-,#16-;!$([#8-]-[#7+])]",
    )
]


@dataclass
class Features:
    """What a set of atoms can do (atom indices into the structure)."""

    donors: set[int] = field(default_factory=set)
    acceptors: set[int] = field(default_factory=set)
    positive: dict[int, int] = field(default_factory=dict)  # atom → charged group
    negative: dict[int, int] = field(default_factory=dict)
    rings: list[tuple[int, ...]] = field(default_factory=list)
    hydrophobic: set[int] = field(default_factory=set)
    halogens: set[int] = field(default_factory=set)
    metals: set[int] = field(default_factory=set)
    waters: set[int] = field(default_factory=set)


# -- features -----------------------------------------------------------------------------------


def features(
    structure: Structure,
    atoms: np.ndarray,
    active: np.ndarray | None = None,
    model: int = 0,
    smiles: dict[int, str] | None = None,
) -> Features:
    """The features of ``atoms`` (a bool mask): amino acids by name, waters, ions, and other
    residues through RDKit. ``smiles`` gives a residue's bond orders when known."""
    s = structure
    if active is None:
        active = s.active()
    atoms = atoms & active & (s.element != 1)
    out = Features()
    neighbors = heavy_neighbors(s)
    for residue in np.unique(s.residue_of[atoms]).tolist():
        span = s.atoms_of(residue)
        mine = span.start + np.flatnonzero(atoms[span])
        kind = int(s.res_kind[residue])
        if kind == AMINO:
            _amino(s, residue, mine, out)
        elif kind == WATER:
            out.waters.update(i for i in mine.tolist() if s.element[i] == 8)
        elif kind == ION:
            out.metals.update(i for i in mine.tolist() if int(s.element[i]) in METALS)
        else:
            _small_molecule(s, residue, mine, active, model, (smiles or {}).get(residue), out)
    for i in np.flatnonzero(atoms).tolist():
        element = int(s.element[i])
        near = neighbors.get(i, ())
        if element == 6 and all(s.element[j] in (1, 6) for j in near):
            out.hydrophobic.add(i)
        elif element in _HALOGENS:
            out.hydrophobic.add(i)
            if any(s.element[j] == 6 for j in near):
                out.halogens.add(i)
    return out


def _amino(s: Structure, residue: int, mine: np.ndarray, out: Features) -> None:
    name = str(s.res_name[residue])
    by_name = {str(s.name[i]): i for i in mine.tolist()}
    for table, target in ((_DONORS, out.donors), (_ACCEPTORS, out.acceptors)):
        for atom_name in table.get("*", set()) | table.get(name, set()):
            if atom_name in by_name and not (name == "PRO" and atom_name == "N"):
                target.add(by_name[atom_name])
    for table, charged in ((_POSITIVE, out.positive), (_NEGATIVE, out.negative)):
        for atom_name in table.get("*", set()) | table.get(name, set()):
            if atom_name in by_name:
                charged[by_name[atom_name]] = residue
    for ring in _RINGS.get(name, ()):
        if all(n in by_name for n in ring):
            out.rings.append(tuple(by_name[n] for n in ring))


def _small_molecule(s, residue, mine, active, model, smiles, out: Features) -> None:
    try:
        mol = molecules.to_mol(s, residue, smiles=smiles, active=active, model=model).mol
    except (ValueError, RuntimeError):
        return
    index = [s.index_of_uid[a.GetIntProp("uid")] for a in mol.GetAtoms()]
    keep = set(mine.tolist())
    _polar(mol, index, keep, out)
    _charged_groups(mol, index, keep, residue, out)
    for ring in mol.GetRingInfo().AtomRings():
        members = tuple(index[m] for m in ring)
        aromatic = all(mol.GetAtomWithIdx(m).GetIsAromatic() for m in ring)
        if len(ring) in (5, 6) and aromatic and all(m in keep for m in members):
            out.rings.append(members)


def _polar(mol: Chem.Mol, index: list[int], keep: set[int], out: Features) -> None:
    """Donors: N and O with a hydrogen. Acceptors: O, and N with a free lone pair (no
    hydrogen, fewer than three neighbors), neither positively charged."""
    for atom in mol.GetAtoms():
        i = index[atom.GetIdx()]
        element, hydrogens = atom.GetAtomicNum(), atom.GetTotalNumHs()
        if i not in keep or element not in (7, 8):
            continue
        if hydrogens:
            out.donors.add(i)
        lone_pair = element == 8 or (not hydrogens and atom.GetDegree() < 3)
        if lone_pair and atom.GetFormalCharge() <= 0:
            out.acceptors.add(i)


def _charged_groups(mol, index, keep, residue: int, out: Features) -> None:
    """Groups charged at pH 7 (amines, amidines, acids…), each its own group number
    (negative, so never equal to an amino acid's residue index)."""
    group = 0
    for patterns, charged in ((_POSITIVE_SMARTS, out.positive), (_NEGATIVE_SMARTS, out.negative)):
        for pattern in patterns:
            for match in mol.GetSubstructMatches(pattern):
                group += 1
                for m in match:
                    element = mol.GetAtomWithIdx(m).GetAtomicNum()
                    if element in (7, 8, 16) and index[m] in keep:
                        charged.setdefault(index[m], -(residue * 64 + group) - 1)


def heavy_neighbors(s: Structure) -> dict[int, list[int]]:
    out: dict[int, list[int]] = {}
    heavy = s.element != 1
    for a, b in s.bonds.tolist():
        if heavy[a] and heavy[b]:
            out.setdefault(a, []).append(b)
            out.setdefault(b, []).append(a)
    return out


class Hydrogens:
    """Which heavy atoms carry hydrogens, where a structure has any.

    ``on(atom)`` gives an atom's hydrogens, and ``protonated(atom)`` whether its residue
    carries hydrogens at all: a residue that does, with none on this atom, is not a donor
    there. Deciding per residue rather than per structure keeps a prepared protein with an
    unprepared ligand (or the other way about) honest on each side.
    """

    def __init__(self, s: Structure, active: np.ndarray) -> None:
        hydrogen = (s.element == 1) & active
        self._on: dict[int, list[int]] = {}
        for a, b in s.bonds.tolist():
            for heavy, light in ((a, b), (b, a)):
                if hydrogen[light] and not hydrogen[heavy]:
                    self._on.setdefault(heavy, []).append(light)
        self._residues = np.zeros(s.n_residues, bool)
        self._residues[s.residue_of[hydrogen]] = True
        self._residue_of = s.residue_of

    def on(self, atom: int) -> list[int]:
        return self._on.get(atom, [])

    def protonated(self, atom: int) -> bool:
        return bool(self._residues[self._residue_of[atom]])
