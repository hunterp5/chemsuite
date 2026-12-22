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
"""The features of a molecule in 3D: what a conformer could do, before any receptor is involved.

Perception is SMARTS, adapted from RDKit's ``BaseFeatures.fdef`` and shipped as
``data/features.json`` with RDKit's BSD-3 licence beside it. Each definition says which of its
matched atoms carry the feature and where it sits: ``each`` one feature an atom, ``center`` one
at the centroid of a group, ``ring`` the same with the ring's normal as its direction. Because
the positive and negative patterns match a group's neutral form as well as its ionized one, a
molecule's protonation state does not change the feature set and the pKa model is not needed
here; a state chosen at a pH (Chemistry ▸ Ionisation) is the caller's business.

Directions are geometry, not SMARTS: a donor's is where its hydrogen points, or, with no
hydrogen placed and for a hydroxyl or thiol whose hydrogen turns freely, the bisector away from
its heavy neighbors — the same proxy ``apps/viewer/chem/interactions.py`` uses; an acceptor's
is its lone pair by the same rule; a halogen-bond donor's runs along C–X, where the σ-hole is
(Auffinger et al., *PNAS* 2004, 101, 16789); an aromatic ring's is its normal.

Two features of the same type on the same atoms are one feature. A single-atom hydrophobe inside
a lumped one (a ring, a *tert*-butyl) is dropped, so a phenyl is one H and not six.

:func:`projected` puts a feature where the **partner** of an interaction would sit, out along
its direction by :data:`~.model.REACH` — only where that place is known. A ligand read from a
PDB file has no hydrogens, so the bisector of a one-neighbor atom is its bond axis, while a
hydroxyl's partner sits some 70° off it: such an atom gets no projected point, where a guess
would put a sphere where no partner is. What does get one: a donor or acceptor with two or more
heavy neighbors (along the bisector), a donor's placed hydrogens that are not free rotors, an
sp atom (along its axis), a one-neighbor sp2 atom with two positions to fill in the plane of
its neighbor's substituents (a carbonyl's or carboxylate's two lone pairs, an amide's or
aniline's two hydrogens, each 120° from the bond), a ring (either way along its normal) and a
halogen-bond donor (along C–X).
"""

from __future__ import annotations

import json
from collections.abc import Collection
from dataclasses import dataclass
from functools import cache
from importlib import resources

import numpy as np
from rdkit import Chem

from .model import (
    ACCEPTOR,
    ANGLE,
    DIRECTED,
    DONOR,
    FROM_LIGAND,
    FROM_SELECTION,
    HALOGEN,
    NAMES,
    PROJECTABLE,
    REACH,
    RING,
    WIDE_ANGLE,
    Feature,
    Hypothesis,
)

EACH = "each"
CENTER = "center"
RING_PLACE = "ring"

#: a lone pair or a hydrogen is taken to point away from an atom's heavy neighbors unless they
#: leave it nothing (a planar atom with three of them), as ``interactions._points_at`` has it
_FLAT = 0.2


@dataclass(frozen=True)
class Definition:
    """One SMARTS definition from ``data/features.json``."""

    name: str
    kind: str
    pattern: Chem.Mol
    atoms: tuple[int, ...]
    place: str


@cache
def definitions() -> tuple[Definition, ...]:
    """``data/features.json``, compiled once."""
    data = resources.files("chemsuite.apps.viewer.pharmacophore").joinpath("data/features.json")
    out = []
    for entry in json.loads(data.read_text(encoding="utf-8"))["definitions"]:
        pattern = Chem.MolFromSmarts(entry["smarts"])
        if pattern is None:
            raise ValueError(f"{entry['name']}: {entry['smarts']!r} is not SMARTS")
        if entry["kind"] not in NAMES:
            raise ValueError(f"{entry['name']}: unknown feature type {entry['kind']!r}")
        if entry["place"] not in (EACH, CENTER, RING_PLACE):
            raise ValueError(f"{entry['name']}: unknown placement {entry['place']!r}")
        out.append(
            Definition(
                name=str(entry["name"]),
                kind=str(entry["kind"]),
                pattern=pattern,
                atoms=tuple(int(a) for a in entry["atoms"]),
                place=str(entry["place"]),
            )
        )
    return tuple(out)


def perceive(mol: Chem.Mol, conformer: int = -1) -> tuple[Feature, ...]:
    """Every feature of *mol*'s conformer, in the order the definitions are listed."""
    return tuple(feature for feature, _atoms in located(mol, conformer))


def located(mol: Chem.Mol, conformer: int = -1) -> tuple[tuple[Feature, tuple[int, ...]], ...]:
    """Every feature with the atoms it was perceived on, which is how a receptor-based hypothesis
    puts its features where this molecule's own are (:mod:`.receptor`)."""
    if not mol.GetNumConformers():
        raise ValueError("a pharmacophore needs a molecule with 3D coordinates")
    xyz = np.array(mol.GetConformer(conformer).GetPositions(), float)
    neighbors = _neighbors(mol)
    hydrogens = _hydrogens(mol)
    heavy, index = _heavy(mol)
    found: dict[tuple[str, tuple[int, ...]], Feature] = {}
    for definition in definitions():
        for hit in heavy.GetSubstructMatches(definition.pattern, uniquify=True):
            match = tuple(index[i] for i in hit)
            for atoms, center, direction in _places(definition, match, xyz):
                key = (definition.kind, atoms)
                if key in found:
                    continue
                if direction is None and definition.kind in DIRECTED:
                    direction = _direction(definition.kind, atoms, mol, xyz, neighbors, hydrogens)
                found[key] = Feature.make(
                    definition.kind,
                    center,
                    direction,
                    angle=cone(definition.kind, atoms[0], neighbors),
                    label=NAMES[definition.kind],
                    origin=definition.name,
                )
    return tuple((feature, key[1]) for key, feature in _without_lumped_members(found).items())


def hypothesis(
    mol: Chem.Mol, conformer: int = -1, name: str = "Pharmacophore", source: str = ""
) -> Hypothesis:
    """A hypothesis of everything *mol*'s conformer can do: the starting point a chemist then
    prunes. It carries no exclusion spheres, which only a receptor knows."""
    return Hypothesis(name=name, features=perceive(mol, conformer), made=FROM_LIGAND, source=source)


def within(
    mol: Chem.Mol,
    atoms: Collection[int],
    conformer: int = -1,
    name: str = "Pharmacophore",
    source: str = "",
) -> Hypothesis:
    """A hypothesis of what the part of *mol* in *atoms* can do: the features every one of whose
    atoms is in *atoms* (a ring's feature needs the whole ring, an acceptor its one atom), which
    is what picking part of a ligand in the viewer asks for. No exclusion spheres, as
    :func:`hypothesis` has none."""
    chosen = set(atoms)
    features = tuple(feature for feature, on in located(mol, conformer) if chosen.issuperset(on))
    return Hypothesis(name=name, features=features, made=FROM_SELECTION, source=source)


def projected(mol: Chem.Mol, conformer: int = -1) -> tuple[tuple[Feature, tuple[int, ...]], ...]:
    """Every projected feature of *mol*'s conformer, with the atoms of the feature it is
    projected from (see the module's notes on where a partner's place is known)."""
    if not mol.GetNumConformers():
        raise ValueError("a pharmacophore needs a molecule with 3D coordinates")
    xyz = np.array(mol.GetConformer(conformer).GetPositions(), float)
    neighbors = _neighbors(mol)
    hydrogens = _hydrogens(mol)
    out: list[tuple[Feature, tuple[int, ...]]] = []
    for feature, atoms in located(mol, conformer):
        if feature.kind not in PROJECTABLE:
            continue
        for along in _partner_directions(feature, atoms, mol, xyz, neighbors, hydrogens):
            point = feature.point + REACH[feature.kind] * along
            out.append((Feature.make(feature.kind, point, along, projected=True,
                                     origin=feature.origin), atoms))  # fmt: skip
    return tuple(out)


def _partner_directions(
    feature: Feature,
    atoms: tuple[int, ...],
    mol: Chem.Mol,
    xyz: np.ndarray,
    neighbors: dict[int, list[int]],
    hydrogens: dict[int, list[int]],
) -> list[np.ndarray]:
    """The unit vectors a partner of *feature* is known to lie along; none where it is not."""
    if feature.kind == RING:
        return [] if feature.vector is None else [feature.vector, -feature.vector]
    if feature.kind == HALOGEN:
        return [] if feature.vector is None else [feature.vector]
    atom = atoms[0]
    near = neighbors.get(atom, [])
    placed = hydrogens.get(atom, [])
    if feature.kind == DONOR and placed and not _free_rotor(atom, mol, neighbors, hydrogens):
        units = (_unit_or_none(xyz[h] - xyz[atom]) for h in placed)
        return [unit for unit in units if unit is not None]
    if len(near) >= 2:
        return [] if feature.vector is None else [feature.vector]
    if len(near) != 1:
        return []
    found = mol.GetAtomWithIdx(atom)
    if found.GetHybridization() == Chem.HybridizationType.SP:
        return [] if feature.vector is None else [feature.vector]
    if _two_in_plane(feature.kind, found, mol):
        return _in_plane(atom, near[0], xyz, neighbors)
    return []


def _two_in_plane(kind: str, atom: Chem.Atom, mol: Chem.Mol) -> bool:
    """Whether a one-neighbor atom has two positions to fill in its neighbor's plane: an
    acceptor with a double bond to it, or a charged oxygen whose neighbor has one to another
    oxygen or sulfur (a carboxylate, a nitro group); a donor that is sp2 with two hydrogens (an
    amide's or an aniline's NH2)."""
    if kind == DONOR:
        return (atom.GetHybridization() == Chem.HybridizationType.SP2
                and atom.GetTotalNumHs() == 2)  # fmt: skip
    (bond,) = [b for b in atom.GetBonds() if b.GetOtherAtom(atom).GetAtomicNum() != 1]
    if bond.GetBondType() == Chem.BondType.DOUBLE:
        return True
    if atom.GetFormalCharge() >= 0:
        return False
    other = bond.GetOtherAtom(atom)
    return any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(other).GetAtomicNum() in (8, 16)
        for b in other.GetBonds()
    )


def _in_plane(
    atom: int, neighbor: int, xyz: np.ndarray, neighbors: dict[int, list[int]]
) -> list[np.ndarray]:
    """The two directions 120° from the bond to *neighbor*, in the plane of *neighbor*'s other
    substituents; none where it has no other to give the plane."""
    others = [n for n in neighbors.get(neighbor, ()) if n != atom]
    if not others:
        return []
    axis = _unit_or_none(xyz[atom] - xyz[neighbor])
    side = xyz[others[0]] - xyz[neighbor]
    if axis is None:
        return []
    across = _unit_or_none(side - (side @ axis) * axis)
    if across is None:
        return []
    # 60° off the bond's extension, either side of it
    half = np.cos(np.radians(60.0)) * axis
    wide = np.sin(np.radians(60.0)) * across
    return [half + wide, half - wide]


def _unit_or_none(vector: np.ndarray) -> np.ndarray | None:
    length = float(np.linalg.norm(vector))
    return None if length < 1e-9 else vector / length


# -- matching -----------------------------------------------------------------------------------


def _heavy(mol: Chem.Mol) -> tuple[Chem.Mol, list[int]]:
    """*mol* without its hydrogens, and the original index of each atom left.

    The fdef's definitions count an atom's neighbors with ``D``, which counts the hydrogens a
    molecule spells out, so a conformer (hydrogens placed) and a drawing (hydrogens implied)
    would otherwise perceive differently: a methyl is ``D1`` in one and ``D4`` in the other.
    Matching on the hydrogen-suppressed copy, whose hydrogen *counts* are still right, makes
    perception the same for both.
    """
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp("_pharmIdx", atom.GetIdx())
    copy = Chem.RemoveHs(copy)
    return copy, [atom.GetIntProp("_pharmIdx") for atom in copy.GetAtoms()]


# -- placing a match ----------------------------------------------------------------------------


def _places(definition: Definition, match: tuple[int, ...], xyz: np.ndarray):
    """``(atoms, center, direction)`` for each feature this match makes."""
    atoms = tuple(match[i] for i in definition.atoms)
    if definition.place == EACH:
        for atom in atoms:
            yield (atom,), xyz[atom], None
    elif definition.place == CENTER:
        yield tuple(sorted(atoms)), xyz[list(atoms)].mean(axis=0), None
    else:
        points = xyz[list(atoms)]
        center = points.mean(axis=0)
        yield tuple(sorted(atoms)), center, np.linalg.svd(points - center)[2][2]


def _without_lumped_members(found: dict) -> dict:
    """A one-atom feature that sits inside a group feature of its own type is dropped: a phenyl
    is one hydrophobe and not six, and a carboxylate one negative and not the group and its
    oxygen both. Two types on the same atom are two features, which is right — a hydroxyl both
    donates and accepts."""
    lumped: dict[str, set[int]] = {}
    for kind, atoms in found:
        if len(atoms) > 1:
            lumped.setdefault(kind, set()).update(atoms)
    return {
        key: feature
        for key, feature in found.items()
        if not (len(key[1]) == 1 and key[1][0] in lumped.get(key[0], ()))
    }


# -- directions ---------------------------------------------------------------------------------


def cone(kind: str, atom: int, neighbors: dict[int, list[int]]) -> float:
    """How wide a cone a directed feature's direction stands for: a polar atom with one heavy
    neighbor only says which half of space its hydrogen or lone pair is in
    (:data:`~.model.WIDE_ANGLE`), where two or more place it (:data:`~.model.ANGLE`)."""
    default = ANGLE.get(kind, 45.0)
    if kind in (DONOR, ACCEPTOR) and len(neighbors.get(atom, ())) < 2:
        return WIDE_ANGLE
    return default


def _neighbors(mol: Chem.Mol) -> dict[int, list[int]]:
    """Each heavy atom's heavy neighbors."""
    out: dict[int, list[int]] = {}
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        if a.GetAtomicNum() != 1 and b.GetAtomicNum() != 1:
            out.setdefault(a.GetIdx(), []).append(b.GetIdx())
            out.setdefault(b.GetIdx(), []).append(a.GetIdx())
    return out


def _hydrogens(mol: Chem.Mol) -> dict[int, list[int]]:
    """Each heavy atom's explicit hydrogens, where the molecule carries any."""
    out: dict[int, list[int]] = {}
    for bond in mol.GetBonds():
        for heavy, light in ((bond.GetBeginAtom(), bond.GetEndAtom()),
                             (bond.GetEndAtom(), bond.GetBeginAtom())):  # fmt: skip
            if light.GetAtomicNum() == 1 and heavy.GetAtomicNum() != 1:
                out.setdefault(heavy.GetIdx(), []).append(light.GetIdx())
    return out


def _direction(
    kind: str,
    atoms: tuple[int, ...],
    mol: Chem.Mol,
    xyz: np.ndarray,
    neighbors: dict[int, list[int]],
    hydrogens: dict[int, list[int]],
) -> np.ndarray | None:
    atom = atoms[0]
    if kind == HALOGEN:
        carbons = [n for n in neighbors.get(atom, ()) if mol.GetAtomWithIdx(n).GetAtomicNum() == 6]
        return None if not carbons else xyz[atom] - xyz[carbons[0]]
    if kind == DONOR and not _free_rotor(atom, mol, neighbors, hydrogens):
        on = hydrogens.get(atom, [])
        if on:
            return _mean_unit(xyz[on] - xyz[atom])
    if kind in (DONOR, ACCEPTOR):
        return _bisector(atom, xyz, neighbors)
    return None


def _free_rotor(
    atom: int, mol: Chem.Mol, neighbors: dict[int, list[int]], hydrogens: dict[int, list[int]]
) -> bool:
    """Whether the atom's hydrogens turn freely about its one bond — a hydroxyl, a thiol or an
    ammonium — so where they were placed says nothing about where the bond would go."""
    if len(neighbors.get(atom, ())) != 1:
        return False
    element = mol.GetAtomWithIdx(atom).GetAtomicNum()
    return element in (8, 16) or (element == 7 and len(hydrogens.get(atom, ())) >= 3)


def _bisector(atom: int, xyz: np.ndarray, neighbors: dict[int, list[int]]) -> np.ndarray | None:
    """Away from every heavy neighbor: where a lone pair or a placed hydrogen points. ``None``
    for an atom with no neighbor to measure from, or a planar one with three, which has nothing
    left to give."""
    near = neighbors.get(atom, ())
    if not near:
        return None
    direction = _mean_unit(xyz[atom] - xyz[list(near)])
    return None if direction is None else direction


def _mean_unit(vectors: np.ndarray) -> np.ndarray | None:
    """The sum of the unit vectors, or ``None`` when they cancel."""
    lengths = np.maximum(np.linalg.norm(vectors, axis=1, keepdims=True), 1e-9)
    total = (vectors / lengths).sum(axis=0)
    return None if float(np.linalg.norm(total)) < _FLAT else total
