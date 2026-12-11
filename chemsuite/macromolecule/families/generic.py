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
"""A generic numbering counted along the chain: Ballesteros–Weinstein for GPCRs
(FAMILY_PLAN, F4).

J. A. Ballesteros and H. Weinstein, Methods Neurosci. 25 (1995) 366–428: in each helix the
most conserved residue is x.50 (N1.50, D2.50, R3.50, W4.50, P5.50, P6.50, P7.50; H8's F8.50 as
GPCRdb extends it), and every other residue of the helix is labeled by its distance from that
one along the sequence, so 3.32 is eighteen residues before R3.50. The labels are counted on the
chain itself, not copied from the reference: an insertion or deletion inside a helix shifts the
labels after it, as the scheme intends.

A family's ``generic`` segments give each helix's x.50 and its extent in reference numbers. A
chain's helix runs from its first to its last residue aligned inside that extent, residues
inserted between them included. Only a residue that keeps its place counts: one whose distance
from x.50 along the chain is within :data:`SHIFT` of the reference's (a helix gains or loses a
residue or two, a bulge, never dozens); an alignment that has to put something in every column
can otherwise lay a protein fused into a loop over a helix's first columns.

At the two outer ends, the start of the first helix and the end of the last, the family's
profile may stop short (Pfam's 7tm_1 starts halfway along TM1):
there the helix is counted out from its x.50 by the reference helix's own reach. Inside the
domain it never is, so a protein fused into a loop (T4 lysozyme in ICL3) is not numbered as
helix. A helix whose x.50 has no chain residue aligned to it is not counted: it is reported
missing, never guessed.
"""

from __future__ import annotations

import numpy as np

from .model import Family

#: how far (residues) a helix residue may sit from its reference place, counted from x.50
SHIFT = 4


def segments(numbering: np.ndarray, family: Family) -> dict[str, tuple[int, int, int]]:
    """Each counted helix: (its x.50's chain position, first, last position), in order."""
    found: dict[str, tuple[int, int, int]] = {}
    for name, (x50, first, last) in family.generic.items():
        anchor = np.flatnonzero(numbering == x50)
        if len(anchor):
            at = int(anchor[0])
            inside = np.flatnonzero((numbering >= first) & (numbering <= last))
            kept = inside[np.abs((inside - at) - (numbering[inside] - x50)) <= SHIFT]
            found[name] = (at, int(kept[0]), int(kept[-1]))
    if not found:
        return {}
    names = list(found)
    head, tail = names[0], names[-1]
    at, lo, hi = found[head]
    x50, first, _ = family.generic[head]
    found[head] = (at, max(min(lo, at - (x50 - first)), 0), hi)
    at, lo, hi = found[tail]
    x50, _, last = family.generic[tail]
    found[tail] = (at, lo, min(max(hi, at + (last - x50)), len(numbering) - 1))
    out: dict[str, tuple[int, int, int]] = {}
    before = -1
    for name in names:  # a helix never runs into the one before it
        at, lo, hi = found[name]
        lo = max(lo, before + 1)
        if lo <= at <= hi:
            out[name] = (at, lo, hi)
            before = hi
    return out


def labels(numbering: np.ndarray, family: Family) -> list[str]:
    """Each chain position's generic label (``"3.50"``), "" where it has none."""
    out = [""] * len(numbering)
    for name, (at, lo, hi) in segments(numbering, family).items():
        for position in range(lo, hi + 1):
            out[position] = f"{name}.{50 + position - at}"
    return out


def missing(numbering: np.ndarray, family: Family) -> list[str]:
    """The generic segments the chain reaches but whose x.50 it has no residue for."""
    out = []
    for name, (x50, first, last) in family.generic.items():
        reached = ((numbering >= first) & (numbering <= last)).any()
        if reached and not (numbering == x50).any():
            out.append(f"{name}.50")
    return out
