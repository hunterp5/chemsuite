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

"""The water and ions solvation added, as a structure the viewer draws beside its protein.

A solvated system holds the complex's atoms first and then everything ``addSolvent`` added, each
with no uid (:data:`~.trajectory.ADDED`): :func:`solvent_structure` takes those atoms, residue by
residue, as a :class:`~chemsuite.macromolecule.structure.model.Structure` of waters and ions. It
is drawn where the complex is shown (:func:`placement`: the complex's atoms in the system fitted
onto the protein's), and each molecule is moved to its image nearest the complex
(:func:`~.periodic.nearest_images`), so the water fills the box's own shape about the protein.
No OpenMM.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.macromolecule.structure.model import COIL, ION, WATER, Structure
from chemsuite.superpose import kabsch

from .periodic import nearest_images
from .spec import WATER as WATER_KIND
from .spec import SystemSpec
from .trajectory import ADDED

#: the chain the added solvent is drawn as
CHAIN = "S"
#: the fewest atoms of the complex a placement is fitted on
MIN_FIT = 3


@dataclass(frozen=True)
class Solvent:
    """The added solvent of a system: its structure, the system's atoms it holds (indices into
    the system, which a frame's atoms are too) and where each molecule starts in it."""

    structure: Structure
    atoms: np.ndarray  # int64 (m,): the system's atoms, in order
    starts: np.ndarray  # int64 (r + 1,): where each molecule starts in ``atoms``


def solvent_structure(system: SystemSpec, xyz: np.ndarray) -> Solvent | None:
    """The waters and ions of *system* that solvation added, at *xyz* (the system's positions,
    Å), as a structure of their own; None when nothing was added. A virtual site (a four-site
    water's charge, element 0) is left out: it is not an atom to draw."""
    uid = np.asarray(system.uid, np.int64)
    element = np.asarray(system.element, np.int64)
    residues = [r for r in system.residues if r.count and uid[r.first] == ADDED]
    if not residues:
        return None
    atoms_of = [np.arange(r.first, r.first + r.count) for r in residues]
    atoms_of = [a[element[a] > 0] for a in atoms_of]
    kept = [(r, a) for r, a in zip(residues, atoms_of, strict=True) if len(a)]
    atoms = np.concatenate([a for _r, a in kept])
    counts = np.array([len(a) for _r, a in kept], np.int64)
    starts = np.concatenate([[0], np.cumsum(counts)]).astype(np.int64)
    n, r = len(atoms), len(kept)
    index = np.full(system.n_atoms, -1, np.int64)
    index[atoms] = np.arange(n)
    pairs = [(index[i], index[j], order) for i, j, order in system.bonds
             if index[i] >= 0 and index[j] >= 0]  # fmt: skip
    bonds = np.array([sorted(p[:2]) for p in pairs], np.int32).reshape(-1, 2)
    names = np.asarray(system.name, dtype="<U4")[atoms]
    formal = np.asarray(system.formal, np.int64)[atoms]
    structure = Structure(
        uid=np.arange(n, dtype=np.int64),
        coords=np.asarray(xyz, np.float32)[atoms].reshape(1, n, 3),
        element=element[atoms].astype(np.uint8),
        name=names,
        altloc=np.full(n, "", dtype="<U1"),
        occupancy=np.ones(n, np.float32),
        b=np.zeros(n, np.float32),
        charge=formal.astype(np.int8),
        res_start=starts.astype(np.int32),
        res_name=np.array([res.name for res, _a in kept], dtype="<U5"),
        res_seq=np.arange(1, r + 1, dtype=np.int32),
        icode=np.full(r, "", dtype="<U1"),
        res_kind=np.array(
            [WATER if res.kind == WATER_KIND else ION for res, _a in kept], np.uint8
        ),  # fmt: skip
        ss=np.full(r, COIL, np.uint8),
        seqres=np.full(r, -1, np.int32),
        label_asym=np.full(r, "", dtype="<U4"),
        entity=np.full(r, -1, np.int16),
        chain_start=np.array([0, r], np.int32),
        chain_name=np.array([CHAIN], dtype="<U4"),
        chain_segment=np.array([""], dtype="<U4"),
        entity_id=np.zeros(0, dtype="<U8"),
        entity_seq=np.zeros(0, dtype="<U5"),
        entity_seq_start=np.zeros(1, np.int32),
        bonds=bonds,
        order=np.array([p[2] for p in pairs], np.int8),
        next_uid=n,
    )
    return Solvent(structure, atoms, starts)


def placement(
    complex_xyz: np.ndarray, complex_uid: np.ndarray, shown: Structure, shown_xyz: np.ndarray
) -> np.ndarray:
    """The 4×4 transform that puts a system's complex (*complex_xyz*, its atoms' uids
    *complex_uid*) where *shown* is drawn (*shown_xyz*): a fit on the atoms both have, by uid,
    the α-carbons where there are enough. The identity when too few atoms match."""
    uid = np.asarray(complex_uid, np.int64)
    found = shown.indices(uid)
    mine = np.flatnonzero(found >= 0)
    if len(mine) < MIN_FIT:
        return np.eye(4)
    theirs = found[mine]
    trace = np.isin(shown.name[theirs], ("CA", "C4'"))
    if trace.sum() >= MIN_FIT:
        mine, theirs = mine[trace], theirs[trace]
    probe = np.asarray(complex_xyz, np.float64)[mine]
    reference = np.asarray(shown_xyz, np.float64)[theirs]
    transform, _rmsd = kabsch.fit(probe, reference)
    return transform


def moved(xyz: np.ndarray, transform: np.ndarray) -> np.ndarray:
    """Points *xyz* (n, 3) put through the 4×4 *transform*."""
    xyz = np.asarray(xyz, np.float64).reshape(-1, 3)
    return xyz @ transform[:3, :3].T + transform[:3, 3]


def wrapped(solvent: Solvent, xyz: np.ndarray, vectors: np.ndarray, center: np.ndarray):
    """The solvent's atoms of *xyz* (the system's positions), each molecule at its image
    nearest *center* in the box *vectors* (3, 3), as float32 (m, 3)."""
    own = np.asarray(xyz, np.float64)[solvent.atoms]
    return nearest_images(own, solvent.starts, vectors, center).astype(np.float32)


@dataclass(frozen=True)
class Placed:
    """A system put where its protein is drawn: the solvent (None when nothing was added), each
    molecule at its image nearest the complex and in the view's frame, and the cell — its
    vectors, center (the complex's, in the system's frame) and the transform into the view's."""

    solvent: Structure | None
    vectors: np.ndarray  # (3, 3) Å
    center: np.ndarray  # (3,) Å
    transform: np.ndarray  # (4, 4)


def place(system: SystemSpec, xyz: np.ndarray, shown: Structure, shown_xyz: np.ndarray) -> Placed:
    """*system* at *xyz* (its positions, Å) put where *shown* is drawn at *shown_xyz*. The system
    has a box (``system.periodic``)."""
    if system.box is None:
        raise ValueError("Only a solvated system has a box to draw")
    xyz = np.asarray(xyz, np.float64)
    uid = np.asarray(system.uid, np.int64)
    own = np.flatnonzero(uid != ADDED)
    center = xyz[own].mean(axis=0) if len(own) else np.zeros(3)
    transform = placement(xyz[own], uid[own], shown, shown_xyz)
    vectors = np.asarray(system.box, np.float64)
    found = solvent_structure(system, xyz)
    if found is None:
        return Placed(None, vectors, center, transform)
    drawn = moved(wrapped(found, xyz, vectors, center), transform).astype(np.float32)
    structure = found.structure.with_coords(drawn)
    return Placed(structure, vectors, center, transform)
