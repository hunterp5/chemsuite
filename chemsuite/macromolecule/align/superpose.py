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
"""Superposing proteins by their sequences: Cα pairs from an alignment, fitted by Kabsch with
outlier rejection (as PyMOL's ``align`` does: refit without the pairs further apart than
``cutoff`` times the RMSD, for at most ``cycles`` rounds)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.superpose.kabsch import fit as kabsch_fit

from ..structure.model import AMINO, NUCLEIC, Structure
from ..structure.sequence import ChainSequence
from . import pairwise

#: the atom that stands for a residue: Cα for amino acids, C4' for nucleotides
ANCHOR = {AMINO: "CA", NUCLEIC: "C4'"}
#: PyMOL's defaults: reject pairs beyond 2 × RMSD, five rounds
CUTOFF, CYCLES = 2.0, 5
#: a pair closer than this (Å) is never rejected, so a near-perfect fit (an RMSD of rounding
#: noise) keeps its pairs
KEEP_WITHIN = 0.5
#: the fewest pairs a fit is made from
MIN_PAIRS = 3
#: a pocket is the reference residues with an atom this close to the ligand or selection (Å)
POCKET_RADIUS = 6.0


@dataclass(frozen=True, eq=False)
class Fit:
    transform: np.ndarray  # (4, 4): moves the mobile coordinates onto the reference
    rmsd: float  # over the pairs kept
    used: int  # pairs kept after outlier rejection
    total: int  # pairs the alignment offered
    kept: np.ndarray  # bool (total,): which of the offered pairs were kept


def anchors(structure: Structure, chain: ChainSequence, model: int = 0) -> np.ndarray:
    """(positions, 3) the anchor atom of each sequence position, NaN where the residue is not
    modelled or has no anchor (its first location when it has several)."""
    out = np.full((len(chain.residue_at), 3), np.nan)
    xyz = structure.xyz(model)
    for position, residue in enumerate(chain.residue_at.tolist()):
        if residue < 0:
            continue
        name = ANCHOR.get(int(structure.res_kind[residue]))
        if name is None:
            continue
        span = structure.atoms_of(residue)
        hits = np.flatnonzero(structure.name[span] == name)
        if len(hits):
            out[position] = xyz[span.start + hits[0]]
    return out


def fit(
    mobile: np.ndarray, reference: np.ndarray, *, cutoff: float = CUTOFF, cycles: int = CYCLES
) -> Fit:
    """The rigid fit of paired points (``mobile[k]`` onto ``reference[k]``), dropping outliers
    for up to ``cycles`` rounds; ``cycles=0`` fits every pair. Raises ``ValueError`` with fewer
    than :data:`MIN_PAIRS` pairs."""
    total = len(mobile)
    kept = np.ones(total, bool)
    if total < MIN_PAIRS:
        raise ValueError(f"{total} residue pairs: at least {MIN_PAIRS} are needed")
    transform, rmsd = kabsch_fit(mobile, reference)
    for _ in range(cycles):
        moved = mobile @ transform[:3, :3].T + transform[:3, 3]
        distance = np.linalg.norm(moved - reference, axis=1)
        keep = kept & (distance <= max(cutoff * rmsd, KEEP_WITHIN))
        if keep.sum() == kept.sum() or keep.sum() < MIN_PAIRS:
            break
        kept = keep
        transform, rmsd = kabsch_fit(mobile[kept], reference[kept])
    return Fit(transform, rmsd, int(kept.sum()), total, kept)


def pairs(
    mobile_rows: np.ndarray, reference_rows: np.ndarray, mobile_xyz: np.ndarray,
    reference_xyz: np.ndarray, reference_scope: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:  # fmt: skip
    """The anchor pairs an alignment offers: columns where both rows hold a position and both
    anchors exist (and, with ``reference_scope``, a bool mask over the reference's positions,
    the reference position is in it). Returns the mobile and reference positions of
    those columns."""
    both = (mobile_rows >= 0) & (reference_rows >= 0)
    m, r = mobile_rows[both], reference_rows[both]
    ok = ~np.isnan(mobile_xyz[m]).any(axis=1) & ~np.isnan(reference_xyz[r]).any(axis=1)
    if reference_scope is not None:
        ok &= reference_scope[r]
    return m[ok], r[ok]


def superpose_chains(
    reference: Structure, reference_chain: ChainSequence, mobile: Structure,
    mobile_chain: ChainSequence, *, scope: np.ndarray | None = None,
    matrix: str = "BLOSUM62", cutoff: float = CUTOFF, cycles: int = CYCLES, model: int = 0,
) -> tuple[Fit, pairwise.PairAlignment]:  # fmt: skip
    """Align two chains' sequences (free end gaps) and fit the mobile chain's anchors onto the
    reference's. ``scope`` is a bool mask over the reference's residues (a pocket); pairs
    outside it are left out of the fit."""
    alignment = pairwise.align(reference_chain.letters, mobile_chain.letters, matrix=matrix)
    ref_xyz = anchors(reference, reference_chain, model)
    mob_xyz = anchors(mobile, mobile_chain, model)
    position_scope = None
    if scope is not None:
        at = reference_chain.residue_at
        position_scope = np.zeros(len(at), bool)
        position_scope[at >= 0] = scope[at[at >= 0]]
    m, r = pairs(alignment.b, alignment.a, mob_xyz, ref_xyz, position_scope)
    return fit(mob_xyz[m], ref_xyz[r], cutoff=cutoff, cycles=cycles), alignment


def pocket(structure: Structure, points: np.ndarray, radius: float = POCKET_RADIUS,
           model: int = 0) -> np.ndarray:  # fmt: skip
    """Bool over the residues: those with an atom within ``radius`` of any of ``points``."""
    xyz = structure.xyz(model).astype(np.float64)
    points = np.asarray(points, dtype=np.float64).reshape(-1, 3)
    near = np.zeros(structure.n_atoms, bool)
    for start in range(0, len(points), 256):
        chunk = points[start : start + 256]
        d2 = ((xyz[:, None, :] - chunk[None, :, :]) ** 2).sum(axis=2)
        near |= (d2 <= radius * radius).any(axis=1)
    out = np.zeros(structure.n_residues, bool)
    out[structure.residue_of[near]] = True
    return out


def transformed(structure: Structure, transform: np.ndarray) -> Structure:
    """The structure with every model's coordinates moved by the 4×4 ``transform``."""
    coords = structure.coords.astype(np.float64)
    moved = coords @ transform[:3, :3].T + transform[:3, 3]
    return structure.with_coords(moved)
