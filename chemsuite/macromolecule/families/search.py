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
"""Search chains for family members and read each hit's regions off its alignment.

For each chain and each profile of a family, a local alignment (Smith & Waterman) gives the
score whose E-value decides membership. The best passing hit is then aligned again with free
chain ends but charged profile ends, in a window around the local hit, so a weakly conserved
end of the domain (a kinase's N-lobe) is still placed rather than trimmed away. That second
alignment gives each position its reference number. The hit is masked and the chain searched
again, so a chain with two domains (JAK's JH2 and JH1) gets both. Where hits of two families lie
over each other, the one with the better E-value is kept.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np

from ..align import matrices, pairwise
from ..structure import sequence
from ..structure.model import AMINO, Structure
from . import data, generic
from .model import SEGMENT, ChainHit, DomainHit, Family, Profile, Region, RegionDef

#: profile ends cost this share of an inner gap when the chain stops short of them (a fragment
#: of the domain is still placed, but the ends are not dropped for nothing)
END_SHARE = 0.25
#: residues either side of a local hit that the full alignment may still reach
WINDOW = 80
#: masked residues score this in every column, so a found domain is not found again
MASKED = -20.0
#: at most this many domains per chain
MAX_DOMAINS = 4
#: hits of two families that share more than this of the shorter one are the same domain
OVERLAP = 0.5
#: a stretch numbered apart from the rest of its chain is a fused protein from this many
#: residues; the numbers either side of it may skip up to as many (a loop cut out for it)
FUSED = 60
#: a chain shorter than this is not searched
MIN_LENGTH = 30


def families() -> tuple[Family, ...]:
    return data.families()


def search(
    structure: Structure,
    which: Sequence[str] | None = None,
    *,
    cancel: Callable[[], bool] | None = None,
) -> list[ChainHit]:
    """Every protein chain of ``structure`` searched against the families ``which`` (keys;
    all when None). Chains with no hit come back with no domains."""
    chosen = [f for f in families() if which is None or f.key in which]
    out = []
    for chain in sequence.chain_sequences(structure):
        if cancel is not None and cancel():
            break
        modeled = chain.residue_at[chain.residue_at >= 0]
        if not len(modeled) or not (structure.res_kind[modeled] == AMINO).all():
            continue
        letters = chain.letters
        found: list[tuple[Family, np.ndarray, Hit]] = []
        fused = fused_in(structure, chain.residue_at)
        if len(letters) >= MIN_LENGTH:
            for family in chosen:
                # helices are counted along the chain, so a protein fused into it is cut out
                at = np.flatnonzero(~fused) if family.generic else np.arange(len(letters))
                own = "".join(letters[k] for k in at)
                for numbering, hit in scan(own, family):
                    hit.first, hit.last = int(at[hit.first]), int(at[hit.last])
                    found.append((family, numbering, hit))
        domains = [_domain(family, hit, numbering, letters, chain.residue_at, fused)
                   for family, numbering, hit in apart(found)]  # fmt: skip
        domains.sort(key=lambda d: d.first)
        out.append(ChainHit(chain.chain, str(structure.chain_name[chain.chain]), letters,
                            tuple(domains)))  # fmt: skip
    return out


@dataclass(slots=True, eq=False)
class Hit:
    """A raw hit of one profile on a sequence, before regions are read: its score, E-value and
    the first and last positions it spans."""

    profile: Profile
    score: float
    evalue: float
    first: int
    last: int


def fused_in(structure: Structure, residue_at: np.ndarray) -> np.ndarray:
    """Which of a chain's positions belong to a protein fused into it, as the file numbers it:
    a stretch of :data:`FUSED` residues or more whose numbers all lie outside those of the
    residues on either side (T4 lysozyme as 1002–1161 between 230 and 263 of 2RH1). A fusion
    numbered along with the rest cannot be told from it."""
    out = np.zeros(len(residue_at), bool)
    modeled = np.flatnonzero(residue_at >= 0)
    numbers = structure.res_seq[residue_at[modeled]].astype(np.int64)
    # each stretch starts where the numbers jump, and ends where they come back
    k = 0
    while k + 1 < len(numbers):
        here = numbers[k]
        if here < numbers[k + 1] <= here + FUSED:
            k += 1
            continue
        back = np.flatnonzero((numbers[k + 1 :] > here) & (numbers[k + 1 :] <= here + FUSED))
        if len(back) and back[0] >= FUSED:
            end = k + 1 + int(back[0])
            inside = numbers[k + 1 : end]
            if ((inside < here) | (inside > numbers[end])).all():
                out[modeled[k + 1] : modeled[end - 1] + 1] = True
                k = end
                continue
        k += 1
    return out


def apart(found: list[tuple[Family, np.ndarray, Hit]]) -> list[tuple[Family, np.ndarray, Hit]]:
    """*found* without the hits that lie over a better one of another family, by E-value: over
    half of the shorter of the two shared. Neighbors that only touch are both kept."""
    kept: list[tuple[Family, np.ndarray, Hit]] = []
    for one in sorted(found, key=lambda f: f[2].evalue):
        hit = one[2]
        length = hit.last - hit.first + 1
        for family, _, other in kept:
            shared = min(hit.last, other.last) - max(hit.first, other.first) + 1
            shorter = min(length, other.last - other.first + 1)
            if family is not one[0] and shared > OVERLAP * shorter:
                break
        else:
            kept.append(one)
    return kept


def scan(letters: str, family: Family) -> list[tuple[np.ndarray, Hit]]:
    """Each domain of ``family`` in ``letters``: its numbering (each position's reference
    number, -1 for none) and the hit, best first."""
    codes = matrices.matrix().encode(letters)
    n = len(codes)
    masked = np.zeros(n, bool)
    found: list[tuple[np.ndarray, Hit]] = []
    while len(found) < MAX_DOMAINS and (~masked).sum() >= MIN_LENGTH:
        hit = best_hit(codes, masked, family)
        if hit is None or hit.evalue > family.threshold:
            break
        window = np.ones(n, bool)
        window[max(hit.first - WINDOW, 0) : hit.last + 1 + WINDOW] = False
        numbering = number(hit.profile, codes, masked | window, family)
        placed = np.flatnonzero(numbering >= 0)
        lo = min(hit.first, int(placed[0])) if len(placed) else hit.first
        hi = max(hit.last, int(placed[-1])) if len(placed) else hit.last
        hit.first, hit.last = lo, hi
        found.append((numbering, hit))
        masked[lo : hi + 1] = True
    return found


def best_hit(codes: np.ndarray, masked: np.ndarray, family: Family) -> Hit | None:
    """The best local hit of any of the family's profiles, by E-value."""
    best = None
    for profile in family.profiles:
        score, first, last = local_score(profile, codes, masked, family)
        if last < first:
            continue
        hit = Hit(profile, score, profile.evalue(score, len(codes)), first, last)
        if best is None or hit.evalue < best.evalue:
            best = hit
    return best


def local_score(
    profile: Profile, codes: np.ndarray, masked: np.ndarray, family: Family
) -> tuple[float, int, int]:
    """The local score of ``profile`` on the sequence, and the first and last residue the
    local alignment holds (last < first when nothing aligns)."""
    score, rows, cols = align(profile, codes, masked, family, local=True)
    held = cols[(rows >= 0) & (cols >= 0)]
    if not len(held):
        return 0.0, 0, -1
    return score, int(held.min()), int(held.max())


def number(profile: Profile, codes: np.ndarray, masked: np.ndarray, family: Family) -> np.ndarray:
    """Each position's reference number under ``profile`` (-1 where none), aligned with free
    chain ends and charged profile ends."""
    _, rows, cols = align(profile, codes, masked, family, local=False)
    out = np.full(len(codes), -1, np.int64)
    both = (rows >= 0) & (cols >= 0)
    keep = both & ~masked[np.maximum(cols, 0)]
    out[cols[keep]] = profile.ref_number[rows[keep]]
    return out


def _matrix(profile: Profile, codes: np.ndarray, masked: np.ndarray) -> np.ndarray:
    scores = profile.scores[:, codes]
    if masked.any():
        scores = scores.copy()
        scores[:, masked] = MASKED
    return scores


def align(
    profile: Profile, codes: np.ndarray, masked: np.ndarray, family: Family, *, local: bool
) -> tuple[float, np.ndarray, np.ndarray]:
    """``(score, rows, cols)``: the profile's columns (rows) against the sequence's residues
    (columns), -1 for a gap, in the alignment's order."""
    width, n = profile.width, len(codes)
    gap_open, gap_extend = family.gap_open, family.gap_extend
    row_open = profile.insert_open.astype(np.float64).copy()  # inserting residues
    if profile.insert_extend is None:
        row_extend = np.full(width + 1, gap_extend)
    else:
        row_extend = profile.insert_extend.astype(np.float64).copy()
    col_open = np.full(n + 1, gap_open)  # deleting profile columns
    col_extend = np.full(n + 1, gap_extend)
    # the chain may run on past either end of the domain for nothing
    row_open[0] = row_open[-1] = row_extend[0] = row_extend[-1] = 0.0
    # the domain's own ends, missing from the chain, cost a share of an inner gap
    col_open[0] *= END_SHARE
    col_open[-1] *= END_SHARE
    col_extend[0] *= END_SHARE
    col_extend[-1] *= END_SHARE
    return pairwise.gotoh(
        _matrix(profile, codes, masked), row_open, row_extend, col_open, col_extend,
        row_occ=profile.delete_occ, local=local,
    )  # fmt: skip


def _domain(family: Family, hit: Hit, numbering: np.ndarray, letters: str,
            residue_at: np.ndarray, fused: np.ndarray) -> DomainHit:  # fmt: skip
    """*hit* with its regions. A generic family's *numbering* is over the chain without the
    residues *fused* into it; the domain's is over the whole chain."""
    whole = letters
    at = np.arange(len(letters))
    if family.generic:
        at = np.flatnonzero(~fused)
        letters = "".join(letters[k] for k in at)
        residue_at = residue_at[at]
    aligned = numbering >= 0
    reference, offset = family.reference, family.offset
    same = sum(letters[k] == reference[numbering[k] - offset] for k in np.flatnonzero(aligned))
    cuts = (np.flatnonzero(np.diff(at) > 1) + 1).tolist()
    tags = generic.labels(numbering, family, cuts) if family.generic else None
    helices = generic.segments(numbering, family, cuts) if family.generic else {}
    identity = same / int(aligned.sum()) if aligned.any() else 0.0
    regions = tuple(_region(r, numbering, letters, residue_at, at, tags, helices, identity)
                    for r in family.regions)  # fmt: skip
    flags = tuple(f"{r.title}: not found" for r in regions if not r.found)
    everywhere = np.full(len(whole), -1, np.int64)
    everywhere[at] = numbering
    if family.generic:
        flags += tuple(f"no residue at {x50}" for x50 in generic.missing(numbering, family))
    return DomainHit(
        family=family.key,
        profile=hit.profile.name,
        first=hit.first,
        last=hit.last,
        score=hit.score,
        evalue=hit.evalue,
        identity=identity,
        numbering=everywhere,
        regions=regions,
        flags=flags,
    )


def _positions(definition: RegionDef, numbering: np.ndarray,
               helices: dict[str, tuple[int, int, int]]) -> np.ndarray:  # fmt: skip
    """The chain positions *definition* covers."""
    if definition.segment:  # a helix as counted from its x.50
        _, lo, hi = helices.get(definition.segment, (0, 0, -1))
        return np.arange(lo, hi + 1)
    if definition.between is not None:  # a loop: what lies between two counted helices
        a, b = (helices.get(name) for name in definition.between)
        return np.arange(a[2] + 1, b[1]) if a is not None and b is not None else np.arange(0)
    positions = np.flatnonzero(np.isin(numbering, np.array(definition.numbers, np.int64)))
    if definition.kind == SEGMENT and len(positions):  # a stretch keeps residues inserted in it
        positions = np.arange(int(positions[0]), int(positions[-1]) + 1)
    return positions


def _region(definition: RegionDef, numbering: np.ndarray, letters: str,
            residue_at: np.ndarray, at: np.ndarray, tags: list[str] | None = None,
            helices: dict[str, tuple[int, int, int]] | None = None,
            identity: float = 1.0) -> Region:  # fmt: skip
    """One region: *at* gives each position's place in the whole chain, whose jumps are the
    fused proteins cut out."""
    positions = _positions(definition, numbering, helices or {})
    foreign = 0
    ends = [(helices or {}).get(name) for name in definition.between or ()]
    if len(ends) == 2 and ends[0] is not None and ends[1] is not None:
        before, after = ends[0][2], ends[1][1]
        foreign = int(at[after] - at[before]) - (after - before)
    modeled = positions[residue_at[positions] >= 0]
    missing = len(positions) - len(modeled)
    found_motif = ""
    notes = []
    if definition.motif and identity >= definition.near:
        at = {int(numbering[k]): letters[k] for k in positions}
        found_motif = "".join(at.get(n, "-") for n in definition.numbers[: len(definition.motif)])
        if len(positions) and not _matches(found_motif, definition.motif):
            notes.append(f"{found_motif} for {definition.motif}")
    if foreign:
        notes.append(f"a fused protein left out: {foreign}")
    if not len(positions):
        if not foreign:
            notes.append("not found")
    elif missing:
        notes.append(f"not modeled: {missing}")
    return Region(
        key=definition.key,
        title=definition.title,
        kind=definition.kind,
        rgb=definition.rgb,
        residues=tuple(int(residue_at[k]) for k in modeled),
        numbers=tuple(int(numbering[k]) for k in modeled),
        missing=missing,
        found_motif=found_motif,
        note="; ".join(notes),
        labels=tuple(tags[k] for k in modeled) if tags is not None else (),
    )


def _matches(found: str, motif: str) -> bool:
    return all(m == "x" or f == m for f, m in zip(found, motif, strict=True))
