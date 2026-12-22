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
"""The family regions a document keeps on its proteins (Structure ▸ Annotate).

A search's result is stored, never worked out again on load: the shipped family data may change
between versions, and an old document must still open as it was saved. Each :class:`Record` is
one family found in one chain of one protein, with the letters it was searched with; a record
whose chain no longer has them is stale (:func:`stale`), shown with a warning and never painted.
Regions name their residues by the uid of each residue's CA atom (its first atom where it has
none), so an edit elsewhere in the protein leaves them on the same residues.

They are saved under ``family_regions`` of the protein workspace's state, a list of records;
their colors are saved with the protein's look (``Display.ribbon``). Records of
proteins that are gone are left out only when the document is saved, so undoing a protein's
removal brings them back.
"""

from __future__ import annotations

import logging
from collections.abc import Collection, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

import numpy as np

from ..structure.model import Structure
from ..structure.sequence import chain_sequences
from .events import Event

if TYPE_CHECKING:
    from ..families.model import Family

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class KeptRegion:
    key: str
    title: str
    kind: str
    rgb: tuple[int, int, int]
    uids: tuple[int, ...]  # one atom per modeled residue: its CA, else its first atom
    numbers: tuple[int, ...]  # each residue's reference number
    missing: int
    found_motif: str
    note: str
    #: each residue's generic label (Ballesteros–Weinstein ``3.50``), "" where none; empty for a
    #: family with no generic numbering and in a document saved before F4
    labels: tuple[str, ...] = ()

    def to_json(self) -> dict[str, Any]:
        out = {"key": self.key, "title": self.title, "kind": self.kind, "rgb": list(self.rgb),
               "uids": list(self.uids), "numbers": list(self.numbers), "missing": self.missing,
               "found_motif": self.found_motif, "note": self.note}  # fmt: skip
        if self.labels:
            out["labels"] = list(self.labels)
        return out

    @classmethod
    def from_json(cls, saved: Any) -> KeptRegion:
        if not isinstance(saved, dict):
            raise ValueError("a region must be an object")
        key, title, kind = saved.get("key"), saved.get("title"), saved.get("kind")
        if not all(isinstance(v, str) and v for v in (key, title, kind)):
            raise ValueError("a region must have its key, title and kind")
        rgb = saved.get("rgb")
        if not (isinstance(rgb, list) and len(rgb) == 3 and all(_byte(c) for c in rgb)):
            raise ValueError("a region's color is three bytes")
        uids, numbers = saved.get("uids"), saved.get("numbers")
        if not (_ints(uids) and _ints(numbers) and len(uids) == len(numbers)):
            raise ValueError("a region names its residues by uid, each with its number")
        missing = saved.get("missing", 0)
        if type(missing) is not int or missing < 0:
            raise ValueError("a region's missing count must be a whole number")
        found, note = saved.get("found_motif", ""), saved.get("note", "")
        if not (isinstance(found, str) and isinstance(note, str)):
            raise ValueError("a region's motif and note are text")
        labels = saved.get("labels", [])
        if not (isinstance(labels, list) and all(isinstance(v, str) for v in labels)
                and len(labels) in (0, len(uids))):  # fmt: skip
            raise ValueError("a region's labels are text, one per residue")
        return cls(key, title, kind, (rgb[0], rgb[1], rgb[2]), tuple(uids), tuple(numbers),
                   missing, found, note, tuple(labels))  # fmt: skip


@dataclass(frozen=True)
class KeptDomain:
    profile: str
    first: int  # chain positions, inclusive
    last: int
    score: float
    evalue: float
    identity: float
    flags: tuple[str, ...]
    regions: tuple[KeptRegion, ...]
    #: the CA uids of the residues its conformation is read from (``families.conformation``
    #: ``anchors``: x, asp, phe, lys, glu, glu4); empty in a document saved before F3
    anchors: Mapping[str, int] = field(default_factory=dict)

    def to_json(self) -> dict[str, Any]:
        return {"profile": self.profile, "first": self.first, "last": self.last,
                "score": self.score, "evalue": self.evalue, "identity": self.identity,
                "flags": list(self.flags),
                "regions": [r.to_json() for r in self.regions],
                "anchors": dict(self.anchors)}  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> KeptDomain:
        if not isinstance(saved, dict):
            raise ValueError("a domain must be an object")
        profile = saved.get("profile")
        first, last = saved.get("first"), saved.get("last")
        if not (isinstance(profile, str) and type(first) is int and type(last) is int):
            raise ValueError("a domain must have its profile and span")
        numbers = [saved.get(k) for k in ("score", "evalue", "identity")]
        if not all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in numbers):
            raise ValueError("a domain's score, E-value and identity are numbers")
        flags = saved.get("flags", [])
        if not (isinstance(flags, list) and all(isinstance(f, str) for f in flags)):
            raise ValueError("a domain's flags are text")
        regions = saved.get("regions")
        if not isinstance(regions, list):
            raise ValueError("a domain lists its regions")
        anchors = saved.get("anchors", {})
        named = isinstance(anchors, dict) and all(
            isinstance(k, str) and type(v) is int for k, v in anchors.items()
        )
        if not named:
            raise ValueError("a domain's anchors are uids by name")
        return cls(profile, first, last, *(float(v) for v in numbers), tuple(flags),
                   tuple(KeptRegion.from_json(r) for r in regions), dict(anchors))  # fmt: skip


@dataclass(frozen=True)
class Record:
    """What a search found of one family in one chain of one protein."""

    protein: str
    chain: str  # the chain's label (``Structure.chain_label``)
    letters: str  # the chain's full sequence when it was searched
    family: str
    title: str  # the family's title, ``Protein kinase``
    numbering: str  # ``PKA``
    version: str  # the family data's version
    domains: tuple[KeptDomain, ...]
    #: the reference protein's name (``human β2AR``); "" when the numbering names it (PKA)
    reference: str = ""

    def to_json(self) -> dict[str, Any]:
        out = {"protein": self.protein, "chain": self.chain, "letters": self.letters,
               "family": self.family, "title": self.title, "numbering": self.numbering,
               "version": self.version,
               "domains": [d.to_json() for d in self.domains]}  # fmt: skip
        if self.reference:
            out["reference"] = self.reference
        return out

    @classmethod
    def from_json(cls, saved: Any) -> Record:
        """:exc:`ValueError` for anything that is not one."""
        if not isinstance(saved, dict):
            raise ValueError("a family record must be an object")
        texts = [saved.get(k) for k in ("protein", "chain", "letters", "family", "title",
                                        "numbering", "version")]  # fmt: skip
        if not all(isinstance(v, str) for v in texts) or not texts[0] or not texts[3]:
            raise ValueError("a family record must have its protein, chain and family")
        domains = saved.get("domains")
        if not isinstance(domains, list) or not domains:
            raise ValueError("a family record lists its domains")
        reference = saved.get("reference", "")
        if not isinstance(reference, str):
            raise ValueError("a family record's reference is text")
        return cls(*texts, tuple(KeptDomain.from_json(d) for d in domains), reference)


def _byte(value: Any) -> bool:
    return type(value) is int and 0 <= value <= 255


def _ints(values: Any) -> bool:
    return isinstance(values, list) and all(type(v) is int for v in values)


def ident(protein: str, chain: str, domain: int, region: str) -> str:
    """The name one region of one domain goes by (its paint is kept under it)."""
    return f"{protein}\x1f{chain}\x1f{domain}\x1f{region}"


class FamilyRegions:
    """A document's family regions: one record per family found in each chain
    of each protein searched."""

    def __init__(self) -> None:
        self._kept: dict[tuple[str, str, str], Record] = {}
        #: from documents saved before regions colored the ribbon alone, what each region's
        #: paint covered on its carbons (region ident -> {atom uid: 0xRRGGBB}), until
        #: :func:`.painting.lift` gives it back
        self.painted: dict[str, dict[int, int]] = {}
        #: emitted with a protein id when its records change ("" for many)
        self.changed = Event()

    def __iter__(self) -> Iterator[Record]:
        return iter(tuple(self._kept.values()))

    def __len__(self) -> int:
        return len(self._kept)

    def __bool__(self) -> bool:
        return bool(self._kept)

    def of(self, protein: str) -> tuple[Record, ...]:
        return tuple(r for r in self._kept.values() if r.protein == protein)

    def in_chain(self, protein: str, chain: str) -> tuple[Record, ...]:
        """The records of one chain, one per family, in the order their domains start."""
        found = (r for r in self._kept.values() if (r.protein, r.chain) == (protein, chain))
        return tuple(sorted(found, key=lambda r: r.domains[0].first))

    # -- changing -------------------------------------------------------------------------------
    def put(self, protein: str, records: Sequence[Record]) -> None:
        """*protein*'s records after a search, in place of what it had (none: nothing found)."""
        for key in [k for k in self._kept if k[0] == protein]:
            del self._kept[key]
        for record in records:
            self._kept[(record.protein, record.chain, record.family)] = record
        self.changed.emit(protein)

    def remove(self, protein: str) -> bool:
        keys = [k for k in self._kept if k[0] == protein]
        for key in keys:
            del self._kept[key]
        if keys:
            self.changed.emit(protein)
        return bool(keys)

    def clear(self) -> None:
        if self._kept or self.painted:
            self._kept.clear()
            self.painted.clear()
            self.changed.emit("")

    # -- saving ---------------------------------------------------------------------------------
    def load(self, saved: Any) -> None:
        """The records *saved* lists, damaged entries left out."""
        if not isinstance(saved, list):
            return
        for entry in saved:
            try:
                record = Record.from_json(entry)
            except ValueError as err:
                log.warning("left out a damaged family record: %s", err)
                continue
            self._kept.setdefault((record.protein, record.chain, record.family), record)
            painted = entry.get("painted")
            if isinstance(painted, dict):
                for name, covered in painted.items():
                    kept = _covered(covered)
                    if isinstance(name, str) and kept is not None:
                        self.painted[ident(record.protein, record.chain, *_tail(name))] = kept

    def to_json(self, here: Collection[str]) -> list[dict]:
        """The records of the proteins *here*, as the document saves them, each with the
        paint its regions covered (keyed ``domain\\x1fregion``)."""
        out = []
        for record in self._kept.values():
            if record.protein not in here:
                continue
            saved = record.to_json()
            prefix = f"{record.protein}\x1f{record.chain}\x1f"
            painted = {name[len(prefix):]: {str(u): c for u, c in covered.items()}
                       for name, covered in self.painted.items()
                       if name.startswith(prefix) and covered}  # fmt: skip
            if painted:
                saved["painted"] = painted
            out.append(saved)
        return out


def _tail(name: str) -> tuple[int, str]:
    """``domain\\x1fregion`` as saved, back to its parts (domain 0 when it is damaged)."""
    domain, _, region = name.partition("\x1f")
    return (int(domain) if domain.isdigit() else 0), region


def _covered(saved: Any) -> dict[int, int] | None:
    if not isinstance(saved, dict):
        return None
    out = {}
    for uid, rgb in saved.items():
        if not (isinstance(uid, str) and uid.lstrip("-").isdigit() and type(rgb) is int):
            return None
        out[int(uid)] = rgb
    return out


# -- from a search ----------------------------------------------------------------------------
def anchor_uids(structure: Structure, residues: Sequence[int]) -> tuple[int, ...]:
    """The uid of each residue's CA atom, else its first atom."""
    out = []
    for residue in residues:
        span = structure.atoms_of(int(residue))
        hits = np.flatnonzero(structure.name[span] == "CA")
        out.append(int(structure.uid[span.start + (int(hits[0]) if len(hits) else 0)]))
    return tuple(out)


def records_from(structure: Structure, protein: str, hits: Sequence[Any],
                 families: Mapping[str, Family]) -> list[Record]:  # fmt: skip
    """*hits* (``families.model.ChainHit``) as records: one for each family found in each
    chain, its regions' residues named by uid. *families* are those searched, by key."""
    from ..families.conformation import anchors as conformation_anchors

    out = []
    chains = {c.chain: c for c in chain_sequences(structure)}
    for hit in hits:
        if not hit.domains:
            continue
        by_family: dict[str, list[KeptDomain]] = {}
        residue_at = chains[hit.chain].residue_at
        for d in hit.domains:
            # the conformation is a kinase's (F3): another family has no DFG to read
            found = conformation_anchors(d, residue_at) if d.family == "kinase" else {}
            uids = anchor_uids(structure, list(found.values()))
            regions = tuple(KeptRegion(r.key, r.title, r.kind, tuple(int(c) for c in r.rgb),
                                       anchor_uids(structure, r.residues), tuple(r.numbers),
                                       r.missing, r.found_motif, r.note, tuple(r.labels))
                            for r in d.regions)  # fmt: skip
            kept = KeptDomain(d.profile, d.first, d.last, float(d.score), float(d.evalue),
                              float(d.identity), tuple(d.flags), regions,
                              dict(zip(found, uids, strict=True)))  # fmt: skip
            by_family.setdefault(d.family, []).append(kept)
        for key, domains in by_family.items():
            family = families[key]
            out.append(Record(protein, structure.chain_label(hit.chain), hit.letters, key,
                              family.title, family.numbering, family.version, tuple(domains),
                              family.reference_name))  # fmt: skip
    return out


def stale(record: Record, structure: Structure) -> bool:
    """Whether *record*'s chain is gone from *structure* or no longer has the letters it was
    searched with."""
    for chain in chain_sequences(structure):
        if structure.chain_label(chain.chain) == record.chain:
            return chain.letters != record.letters
    return True


def domain_residues(structure: Structure, record: Record, number: int) -> np.ndarray:
    """The modeled residues of *record*'s domain *number*: none when its chain is gone."""
    domain = record.domains[number]
    for chain in chain_sequences(structure):
        if structure.chain_label(chain.chain) == record.chain:
            here = chain.residue_at[domain.first : domain.last + 1]
            return here[here >= 0].astype(np.int64)
    return np.zeros(0, np.int64)


def residues_of(structure: Structure, region: KeptRegion) -> np.ndarray:
    """The residues *region* names that are still in *structure*."""
    index = structure.indices(np.array(region.uids, np.int64))
    return np.unique(structure.residue_of[index[index >= 0]])
