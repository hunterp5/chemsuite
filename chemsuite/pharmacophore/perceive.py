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
its heavy neighbors — the same proxy ``macromolecule/chem/interactions.py`` uses; an acceptor's
is its lone pair by the same rule; a halogen-bond donor's runs along C–X, where the σ-hole is
(Auffinger et al., *PNAS* 2004, 101, 16789); an aromatic ring's is its normal.

Two features of the same type on the same atoms are one feature. A single-atom hydrophobe inside
a lumped one (a ring, a *tert*-butyl) is dropped, so a phenyl is one H and not six.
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
    data = resources.files("chemsuite.pharmacophore").joinpath("data/features.json")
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
