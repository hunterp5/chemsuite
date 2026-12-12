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

"""Selections read again on every frame (MD_ANALYSIS_PLAN, T4c).

A dynamic :class:`~chemsuite.macromolecule.workspace.md_measures.AtomSet` is compiled once and
evaluated on each frame's coordinates (:func:`chemsuite.macromolecule.structure.select.evaluate`),
so ``water and within 3.5 of resn ATP`` holds the waters near the ligand in that frame. On a run
read with its solvent, the frames are those of the structure extended by the run's water
oxygens (:func:`.contacts.with_water_pool`, T2's), so such a text finds the run's own waters,
not only the structure's.

What is measured with them:

* a **Count**: the atoms, residues or waters the selection holds in each frame;
* a **distance, angle or dihedral** between centroids recomputed in each frame (NaN in a frame
  where a set is empty), and a distance between the two sets' **nearest** atoms, which a fixed
  set can use too;
* a **radius of gyration** of the atoms the selection holds in each frame.

The masks are made one frame at a time and not kept: 10,000 frames of 20,000 atoms would be
200 MB.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace

import numpy as np
from scipy.spatial import cKDTree

from chemsuite.core.jobs import CancelToken, check
from chemsuite.macromolecule.structure import select
from chemsuite.macromolecule.structure.model import WATER, Structure

from . import geometry, stability
from .contacts import with_water_pool

#: what a Count counts
ATOMS, RESIDUES, WATERS = "atoms", "residues", "waters"


@dataclass(frozen=True)
class Frames:
    """A run's frames as a dynamic selection reads them: the structure (with the run's water
    oxygens after its own atoms, when they were read), its saved selections and the atoms that
    were in the run, padded to match."""

    structure: Structure
    frames: np.ndarray  # (k, n, 3) of the structure's own atoms
    water: np.ndarray | None  # (k, w, 3) the run's water oxygens
    named: Mapping[str, np.ndarray]
    active: np.ndarray  # (n + w,)

    @classmethod
    def of(
        cls,
        s: Structure,
        frames: np.ndarray,
        water: np.ndarray | None = None,
        named: Mapping[str, np.ndarray] | None = None,
        active: np.ndarray | None = None,
    ) -> Frames:
        w = 0 if water is None else water.shape[1]
        pad = np.zeros(w, bool)
        padded = {k: np.concatenate([np.asarray(v, bool), pad]) for k, v in (named or {}).items()}
        ran = np.ones(s.n_atoms, bool) if active is None else np.asarray(active, bool)
        return cls(_pooled(s, w), frames, water, padded,
                   np.concatenate([ran, np.ones(w, bool)]))  # fmt: skip

    def __len__(self) -> int:
        return len(self.frames)

    def xyz(self, t: int) -> np.ndarray:
        """Frame *t*'s every atom, the run's waters after the structure's."""
        if self.water is None:
            return self.frames[t]
        return np.concatenate([self.frames[t], self.water[t]])

    def masks(self, compiled, cancel: CancelToken | None = None):
        """The atoms *compiled* holds in each frame, one frame at a time (with each frame's
        coordinates)."""
        for t in range(len(self)):
            if t % 64 == 0:
                check(cancel)
            xyz = self.xyz(t)
            yield select.evaluate(compiled, self.structure, xyz, self.named) & self.active, xyz


#: a set of a measure: fixed atoms (indices of the structure) or a compiled selection
Atoms = np.ndarray | Callable


def count(view: Frames, compiled, what: str, cancel: CancelToken | None = None) -> np.ndarray:
    """How many atoms, residues or waters (water residues) *compiled* holds in each frame."""
    s = view.structure
    out = np.zeros(len(view))
    water = s.res_kind == WATER
    for t, (mask, _xyz) in enumerate(view.masks(compiled, cancel)):
        if what == ATOMS:
            out[t] = mask.sum()
            continue
        residues = np.unique(s.residue_of[mask])
        out[t] = water[residues].sum() if what == WATERS else len(residues)
    return out


def centroids(view: Frames, atoms: Atoms, cancel: CancelToken | None = None) -> np.ndarray:
    """*atoms*' centroid in each frame ``(k, 3)``; NaN where a selection holds nothing."""
    if isinstance(atoms, np.ndarray):
        return geometry.centroids(view.frames, atoms)
    out = np.full((len(view), 3), np.nan)
    for t, (mask, xyz) in enumerate(view.masks(atoms, cancel)):
        if mask.any():
            out[t] = xyz[mask].astype(np.float64).mean(axis=0)
    return out


def between(view: Frames, sets: Sequence[Atoms], cancel: CancelToken | None = None):
    """A distance (two sets), angle (three) or dihedral (four) between centroids found in each
    frame; NaN in a frame where a set holds nothing."""
    points = [centroids(view, atoms, cancel) for atoms in sets]
    with np.errstate(invalid="ignore"):
        if len(points) == 2:
            return geometry.distance(*points)
        if len(points) == 3:
            return geometry.angle(*points)
        return geometry.dihedral(*points)


def nearest(view: Frames, a: Atoms, b: Atoms, cancel: CancelToken | None = None) -> np.ndarray:
    """The distance between the closest atom of *a* and the closest of *b* in each frame (Å):
    0 where they share an atom, NaN where a selection holds nothing."""
    out = np.full(len(view), np.nan)
    for t in range(len(view)):
        if t % 64 == 0:
            check(cancel)
        xyz = view.xyz(t)
        one, two = (_at(view, atoms, xyz) for atoms in (a, b))
        if len(one) and len(two):
            found, _ = cKDTree(xyz[two]).query(xyz[one], k=1)
            out[t] = float(np.min(found))
    return out


def radius_of_gyration(
    view: Frames, compiled, masses: bool, cancel: CancelToken | None = None
) -> np.ndarray:
    """The radius of gyration of what *compiled* holds in each frame, mass-weighted or not (as
    :func:`.stability.radius_of_gyration`); NaN where it holds nothing."""
    s = view.structure
    out = np.full(len(view), np.nan)
    for t, (mask, xyz) in enumerate(view.masks(compiled, cancel)):
        if mask.any():
            weights = stability.masses(s.element[mask]) if masses else None
            out[t] = stability.radius_of_gyration(xyz[mask][None], weights)[0]
    return out


def _pooled(s: Structure, w: int) -> Structure:
    """*s* with *w* run waters after its atoms, numbered on from its highest residue number (as
    a deposited file numbers its waters), so ``resi 82`` never also means the 82nd run water."""
    pooled = with_water_pool(s, w)
    if not w:
        return pooled
    start = int(s.res_seq.max()) + 1 if s.n_residues else 1
    seq = pooled.res_seq.copy()
    seq[s.n_residues :] = start + np.arange(w, dtype=seq.dtype)
    return replace(pooled, res_seq=seq)


def _at(view: Frames, atoms: Atoms, xyz: np.ndarray) -> np.ndarray:
    """*atoms*' indices in a frame at *xyz*."""
    if isinstance(atoms, np.ndarray):
        return atoms
    return np.flatnonzero(select.evaluate(atoms, view.structure, xyz, view.named) & view.active)
