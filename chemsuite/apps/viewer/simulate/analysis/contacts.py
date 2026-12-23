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

"""Interactions between two sets of atoms, frame by frame (MD_ANALYSIS_PLAN, T2).

Each frame's interactions of set A are found by
:func:`chemsuite.apps.viewer.ligands.interactions.find` (PLIP's criteria, as for a pose), and
those whose partner is in set B are kept, keyed by their kind and the two residues (or atoms)
they join. The share of frames a key holds in is its **occupancy**.

A **water bridge** is two hydrogen bonds through one water: it is keyed by the residues (or
atoms) at its two ends, the water left out, so a bridge counts however often its water is
exchanged. The structure's own waters bridge in every run. A run whose frames kept its solvent
gives its own waters too: each frame's waters within :data:`WATER_REACH` of set A are put into
a pool of water oxygens added to the structure once (:func:`with_water_pool`), so the water's
hydrogens are not needed — a water's legs are judged from its partners' hydrogens and lone
pairs, as for a crystal water.

Qt-free: numpy, scipy and the structure.
"""

from __future__ import annotations

from collections.abc import Callable, Collection
from dataclasses import dataclass, replace

import numpy as np
from scipy.spatial import cKDTree

from chemsuite.apps.viewer.ligands import interactions as found_in
from chemsuite.apps.viewer.structure.model import COIL, WATER, Structure
from chemsuite.apps.viewer.workspace.md_measures import ALL_KINDS
from chemsuite.core.jobs import CancelToken, check

#: Å: a run's water this near a heavy atom of set A can bridge (the legs reach 3.5 Å)
WATER_REACH = 3.6
#: the kinds a measure's ``kinds`` setting names (``md_measures.CONTACT_KINDS``)
KIND_KEYS = {
    "hbond": found_in.HBOND,
    "salt": found_in.SALT_BRIDGE,
    "pi": found_in.PI_STACK,
    "cation_pi": found_in.CATION_PI,
    "hydrophobic": found_in.HYDROPHOBIC,
    "halogen": found_in.HALOGEN,
    "metal": found_in.METAL,
    "water": found_in.WATER_BRIDGE,
    "clash": found_in.CLASH,
}
#: the chain the pool's waters are in
POOL_CHAIN = "~"
#: far from anything: where a pool water nobody needs this frame waits
AWAY = 1.0e6


def kinds_of(text: str) -> frozenset[int]:
    """The interaction kinds a measure's ``kinds`` setting names: ``all``, or keys joined by
    commas. Raises :exc:`ValueError` for an unknown key."""
    if text.strip() in ("", ALL_KINDS):
        return frozenset(KIND_KEYS.values())
    out = set()
    for key in (k.strip() for k in text.split(",")):
        if key not in KIND_KEYS:
            raise ValueError(f"no interaction kind {key!r}")
        out.add(KIND_KEYS[key])
    return frozenset(out)


@dataclass(frozen=True)
class Pair:
    """An interaction that held in some frames: its kind and the two ends' labels."""

    kind: int
    a: str  # set A's residue (or atom)
    b: str  # set B's
    a_residue: int  # residue indices, for colors
    b_residue: int

    @property
    def title(self) -> str:
        return f"{found_in.NAMES[self.kind]} {self.a} – {self.b}"


@dataclass(frozen=True)
class Held:
    """Which pairs held in which frames, the most held first."""

    pairs: tuple[Pair, ...]
    frames: np.ndarray  # bool (pairs, frames)

    @property
    def occupancy(self) -> np.ndarray:
        return self.frames.mean(axis=1) if self.frames.size else np.zeros(len(self.pairs))

    def count(self) -> np.ndarray:
        """How many pairs held in each frame."""
        return self.frames.sum(axis=0).astype(float)

    def by_residue(self) -> dict[int, float]:
        """Each residue's highest occupancy among the pairs it is in."""
        out: dict[int, float] = {}
        for pair, share in zip(self.pairs, self.occupancy, strict=True):
            for residue in (pair.a_residue, pair.b_residue):
                out[residue] = max(out.get(residue, 0.0), float(share))
        return out


def with_water_pool(s: Structure, n: int) -> Structure:
    """*s* with *n* water oxygens added at the end, a residue each, in a chain of their own:
    the places a run's waters are put in, frame by frame."""
    if n <= 0:
        return s
    r = s.n_residues
    return replace(
        s,
        uid=np.concatenate([s.uid, s.next_uid + np.arange(n, dtype=np.int64)]),
        coords=np.concatenate([s.coords, np.full((s.n_models, n, 3), AWAY, np.float32)], 1),
        element=np.concatenate([s.element, np.full(n, 8, np.uint8)]),
        name=np.concatenate([s.name, np.full(n, "O", s.name.dtype)]),
        altloc=np.concatenate([s.altloc, np.full(n, "", s.altloc.dtype)]),
        occupancy=np.concatenate([s.occupancy, np.ones(n, np.float32)]),
        b=np.concatenate([s.b, np.zeros(n, np.float32)]),
        charge=np.concatenate([s.charge, np.zeros(n, np.int8)]),
        res_start=np.concatenate([s.res_start, s.res_start[-1] + 1 + np.arange(n)]).astype(
            np.int32
        ),
        res_name=np.concatenate([s.res_name, np.full(n, "HOH", s.res_name.dtype)]),
        res_seq=np.concatenate([s.res_seq, np.arange(1, n + 1, dtype=np.int32)]),
        icode=np.concatenate([s.icode, np.full(n, "", s.icode.dtype)]),
        res_kind=np.concatenate([s.res_kind, np.full(n, WATER, np.uint8)]),
        ss=np.concatenate([s.ss, np.full(n, COIL, np.uint8)]),
        seqres=np.concatenate([s.seqres, np.full(n, -1, np.int32)]),
        label_asym=np.concatenate([s.label_asym, np.full(n, "", s.label_asym.dtype)]),
        entity=np.concatenate([s.entity, np.full(n, -1, np.int16)]),
        chain_start=np.concatenate([s.chain_start, [r + n]]).astype(np.int32),
        chain_name=np.concatenate([s.chain_name, np.array([POOL_CHAIN])]),
        chain_segment=np.concatenate([s.chain_segment, np.array([""])]),
        next_uid=s.next_uid + n,
    )


def held(
    s: Structure,
    frames: np.ndarray,
    a: np.ndarray,
    b: np.ndarray,
    active: np.ndarray,
    kinds: Collection[int],
    *,
    by_atom: bool = False,
    water: np.ndarray | None = None,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> Held:
    """The interactions of the atoms *a* with the atoms *b* in each of *frames* ``(k, n, 3)``,
    of *kinds*, keyed by residue (or atom with *by_atom*). *water* ``(k, m, 3)`` is each
    frame's run waters' oxygens (None: the structure's own waters alone)."""
    k = len(frames)
    query = np.zeros(s.n_atoms, bool)
    query[a] = True
    partner = np.zeros(s.n_atoms, bool)
    partner[b] = True
    heavy = a[s.element[a] != 1]
    pool, slots = s, 0
    if water is not None and water.shape[1] and found_in.WATER_BRIDGE in kinds:
        slots = max((len(_near_waters(f[heavy], w)) for f, w in zip(frames, water, strict=True)),
                    default=0)  # fmt: skip
        pool = with_water_pool(s, slots)
    on = np.concatenate([active, np.ones(slots, bool)])
    query_all = np.concatenate([query, np.zeros(slots, bool)])
    seen: dict[Pair, set[int]] = {}
    for f in range(k):
        check(cancel)
        if progress is not None:
            progress(f, k)
        xyz = frames[f]
        if slots:
            placed = np.full((slots, 3), AWAY, np.float32)
            near = _near_waters(xyz[heavy], water[f])
            placed[: len(near)] = water[f][near]
            xyz = np.concatenate([xyz, placed])
        got = found_in.find(pool.with_coords(xyz), query_all, on)
        for pair in _pairs(s, got, query, partner, kinds, by_atom):
            seen.setdefault(pair, set()).add(f)
    order = sorted(seen, key=lambda p: (-len(seen[p]), p.title))
    table = np.zeros((len(order), k), bool)
    for row, pair in enumerate(order):
        table[row, sorted(seen[pair])] = True
    return Held(tuple(order), table)


def _near_waters(heavy_xyz: np.ndarray, oxygens: np.ndarray) -> np.ndarray:
    """The waters (indices into *oxygens*) within :data:`WATER_REACH` of a heavy atom."""
    if not len(heavy_xyz) or not len(oxygens):
        return np.zeros(0, int)
    d, _ = cKDTree(heavy_xyz).query(oxygens, distance_upper_bound=WATER_REACH)
    return np.flatnonzero(np.isfinite(d))


def _pairs(s, got, query, partner, kinds, by_atom: bool) -> set[Pair]:
    """The pairs one frame's interactions make, those of *kinds* with a partner in set B."""
    out: set[Pair] = set()
    n = s.n_atoms

    def pair(kind: int, i: int, j: int) -> Pair:
        ri, rj = int(s.residue_of[i]), int(s.residue_of[j])
        if by_atom:
            return Pair(kind, s.atom_label(i), s.atom_label(j), ri, rj)
        return Pair(kind, s.residue_label(ri), s.residue_label(rj), ri, rj)

    legs: dict[int, tuple[set[int], set[int]]] = {}  # water → (A's ends, B's ends)
    for kind, i, j in zip(got.kind.tolist(), got.a.tolist(), got.b.tolist(), strict=True):
        if kind == found_in.WATER_BRIDGE:
            if found_in.WATER_BRIDGE not in kinds:
                continue
            if i < n and query[i]:  # A's leg: (A atom, water)
                legs.setdefault(j, (set(), set()))[0].add(i)
            elif j < n:  # the partner's leg: (water, partner atom)
                legs.setdefault(i, (set(), set()))[1].add(j)
            continue
        if kind in kinds and j < n and partner[j] and not query[j]:
            out.add(pair(kind, i, j))
    for mine, theirs in legs.values():
        for i in mine:
            for j in theirs:
                if partner[j] and not query[j]:
                    out.add(pair(found_in.WATER_BRIDGE, i, j))
    return out
