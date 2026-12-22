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
"""What a family is (its profiles and region definitions) and what a search finds.

Regions are defined in the family's reference numbering (PKA's literature numbering for
kinases, β2AR's UniProt numbering for class A GPCRs), never in columns of one profile, so every
profile of a family shares them: each profile carries its own map from column to reference
number. A family may also carry a generic numbering (Ballesteros–Weinstein for GPCRs,
:mod:`.generic`): each residue labeled by its helix and its distance from that helix's x.50.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

#: region kinds: a stretch of residues, one residue, a short conserved motif, or residues apart
#: from each other (a pocket's lining, a subsite), given by ``RegionDef.members``
SEGMENT, RESIDUE, MOTIF, SITE = "segment", "residue", "motif", "site"
KINDS = (SEGMENT, RESIDUE, MOTIF, SITE)


@dataclass(frozen=True)
class RegionDef:
    key: str
    title: str
    kind: str
    first: int  # reference numbers, inclusive
    last: int
    rgb: tuple[int, int, int]
    motif: str = ""  # the expected letters of ``numbers``, ``x`` for any ("" for none)
    #: residues apart from each other (the PIF triad, a site), in place of ``first``…``last``
    members: tuple[int, ...] = ()
    #: a helix of the generic numbering: the region is that helix as counted on the chain
    segment: str = ""
    #: a loop: the chain's residues between these two helices of the generic numbering
    between: tuple[str, str] | None = None
    #: the motif is checked only in a chain at least this identical to the reference (a mutation
    #: hotspot whose letter only the reference's closest relatives share); 0 for every chain
    near: float = 0.0

    @property
    def numbers(self) -> tuple[int, ...]:
        return self.members or tuple(range(self.first, self.last + 1))


@dataclass(frozen=True, eq=False)
class Profile:
    """A position-specific score matrix over the match columns of one seed alignment."""

    name: str  # the seed's accession and version, e.g. ``PF00069.32``
    scores: np.ndarray  # (L, letters) float64: half-bit scores of each letter in each column
    insert_open: np.ndarray  # (L + 1,): opening an insertion at each column boundary
    delete_occ: np.ndarray  # (L,): what deleting each column costs, as a share of the full cost
    ref_number: np.ndarray  # (L,) int64: the reference number of each column, -1 for none
    lam: float  # Gumbel lambda of the local score
    k: float  # Gumbel K: E = K * L * n * exp(-lam * S) for a chain of n residues
    #: (L + 1,): lengthening an insertion at each column boundary, where the family's loops say
    #: (None: the family's ``gap_extend`` everywhere)
    insert_extend: np.ndarray | None = None

    @property
    def width(self) -> int:
        return len(self.ref_number)

    def evalue(self, score: float, length: int) -> float:
        return float(self.k * self.width * max(length, 1) * np.exp(-self.lam * score))


@dataclass(frozen=True, eq=False)
class Family:
    key: str  # ``kinase``
    title: str  # ``Protein kinase``
    version: str  # the data's version: stored with every result
    numbering: str  # ``PKA``
    reference: str  # the reference sequence: reference number n is ``reference[n - offset]``
    profiles: tuple[Profile, ...]
    regions: tuple[RegionDef, ...]
    threshold: float  # a hit is a member when its E-value is at most this
    gap_open: float
    gap_extend: float
    offset: int = 0  # the reference number of the sequence's first letter (1 for UniProt's)
    #: the generic numbering's segments: name -> (reference number of x.50, how many residues
    #: the helix reaches before it, and after it)
    generic: dict[str, tuple[int, int, int]] = field(default_factory=dict)
    #: what the reference protein is called (``human β2AR``); "" when the numbering names it
    #: (PKA)
    reference_name: str = ""


@dataclass(frozen=True)
class Region:
    """One region as found in a chain."""

    key: str
    title: str
    kind: str
    rgb: tuple[int, int, int]
    residues: tuple[int, ...]  # residue indices into the structure, modeled ones only
    numbers: tuple[int, ...]  # the reference number of each residue in ``residues``
    missing: int  # positions aligned to the region but not modeled
    found_motif: str  # the chain's letters at the motif's numbers, ``-`` where none aligned
    note: str  # ``not modeled: 3``, ``DLG for DFG``, ``not found``; "" when all is well
    #: each residue's generic label (``3.50``), "" where it has none; empty for a family with
    #: no generic numbering
    labels: tuple[str, ...] = ()

    @property
    def found(self) -> bool:
        return bool(self.residues) or self.missing > 0


@dataclass(frozen=True, eq=False)
class DomainHit:
    family: str
    profile: str
    first: int  # chain positions (into the full sequence) the domain spans, inclusive
    last: int
    score: float
    evalue: float
    identity: float  # identical letters to the reference over aligned reference positions
    numbering: np.ndarray  # (positions,) int64: each chain position's reference number, or -1
    regions: tuple[Region, ...]
    flags: tuple[str, ...]  # problems with the hit as a whole


@dataclass(frozen=True, eq=False)
class ChainHit:
    chain: int  # chain index in the structure
    label: str  # the chain's name
    letters: str  # the chain's full sequence, as searched
    domains: tuple[DomainHit, ...]
