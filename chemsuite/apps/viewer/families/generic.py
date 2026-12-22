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

A family's ``generic`` segments give each helix's x.50 and how far the helix reaches either side
of it in most of the family. Each helix is counted out from its x.50 along the chain by that
reach; where two would meet, each stops short of the other's x.50 by its share of the residues
between them. No helix runs past the chain's ends, or across a cut where the caller has taken a
fused protein out. A helix whose x.50 has no chain residue aligned to it is not counted: it is
reported missing, never guessed.
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import pairwise

import numpy as np

from .model import Family


def segments(numbering: np.ndarray, family: Family,
             cuts: Sequence[int] = ()) -> dict[str, tuple[int, int, int]]:  # fmt: skip
    """Each counted helix: (its x.50's chain position, first, last position), in order. *cuts*
    are the positions before which something was cut out of the chain."""
    at = {}
    for name, (x50, _, _) in family.generic.items():
        anchor = np.flatnonzero(numbering == x50)
        if len(anchor):
            at[name] = int(anchor[0])
    names = list(at)
    spans = {name: [at[name] - family.generic[name][1], at[name] + family.generic[name][2]]
             for name in names}  # fmt: skip
    for a, b in pairwise(names):
        over = spans[a][1] - spans[b][0] + 1
        if over > 0:  # each gives up its share of the residues both reach
            after, before = family.generic[a][2], family.generic[b][1]
            between = max(at[b] - at[a] - 1, 0)
            spans[a][1] = at[a] + between * after // (after + before)
            spans[b][0] = spans[a][1] + 1
    out: dict[str, tuple[int, int, int]] = {}
    for name in names:
        lo, hi = spans[name]
        lo = max([lo, 0, *(c for c in cuts if c <= at[name])])
        hi = min([hi, len(numbering) - 1, *(c - 1 for c in cuts if c > at[name])])
        out[name] = (at[name], lo, hi)
    return out


def labels(numbering: np.ndarray, family: Family, cuts: Sequence[int] = ()) -> list[str]:
    """Each chain position's generic label (``"3.50"``), "" where it has none."""
    out = [""] * len(numbering)
    for name, (at, lo, hi) in segments(numbering, family, cuts).items():
        for position in range(lo, hi + 1):
            out[position] = f"{name}.{50 + position - at}"
    return out


def missing(numbering: np.ndarray, family: Family) -> list[str]:
    """The x.50 of each generic segment the chain has no residue for, among those it reaches."""
    placed = numbering[numbering >= 0]
    if not len(placed):
        return []
    first, last = int(placed.min()), int(placed.max())
    return [f"{name}.50" for name, (x50, _, _) in family.generic.items()
            if first <= x50 <= last and not (numbering == x50).any()]  # fmt: skip
