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
"""The alignments a document keeps (Align Sequences…, and those Superpose Proteins… used).

They are saved with the protein workspace under ``alignments``, a list in the order they were
made. An alignment keeps naming its proteins while they are gone, so undoing a protein's removal
brings its rows back; rows of proteins that are gone are left out only when the document is
saved. :func:`resolve` finds a row's chain in a structure as it is now, or None when the chain
has gone or no longer has the sequence it was aligned with.
"""

from __future__ import annotations

from collections.abc import Collection, Iterator, Mapping
from dataclasses import replace
from typing import Any

from chemsuite.macromolecule.align.model import AlignedRow, Alignment
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.structure.sequence import ChainSequence, chain_sequences

from .events import Event


class Alignments:
    def __init__(self) -> None:
        self._kept: dict[str, Alignment] = {}
        #: emitted (with no arguments) when an alignment is added, renamed or removed
        self.changed = Event()

    def __iter__(self) -> Iterator[Alignment]:
        return iter(self._kept.values())

    def __len__(self) -> int:
        return len(self._kept)

    def __bool__(self) -> bool:
        return bool(self._kept)

    def get(self, id: str) -> Alignment | None:
        return self._kept.get(id)

    def add(self, alignment: Alignment) -> Alignment:
        """Keep *alignment*, under its own id when that is free, else a new one; returns it."""
        id = alignment.id
        if not id or id in self._kept:
            number = len(self._kept) + 1
            while f"a{number}" in self._kept:
                number += 1
            id = f"a{number}"
        kept = replace(alignment, id=id)
        self._kept[id] = kept
        self.changed.emit()
        return kept

    def rename(self, id: str, title: str) -> bool:
        found = self._kept.get(id)
        if found is None or found.title == title:
            return False
        self._kept[id] = replace(found, title=title)
        self.changed.emit()
        return True

    def remove(self, id: str) -> bool:
        if self._kept.pop(id, None) is None:
            return False
        self.changed.emit()
        return True

    def clear(self) -> None:
        if self._kept:
            self._kept.clear()
            self.changed.emit()

    def load(self, saved: Any, ids: Mapping[str, str] | None = None) -> int:
        """Add the alignments *saved* holds (a list of their JSON), each row's protein renamed
        by *ids*; returns how many were added."""
        added = 0
        for item in saved if isinstance(saved, list) else []:
            found = Alignment.from_json(item)
            if found is None:
                continue
            if ids:
                rows = tuple(row.with_protein(ids.get(row.protein, row.protein))
                             for row in found.rows)  # fmt: skip
                found = replace(found, rows=rows)
            self.add(found)
            added += 1
        return added

    def to_json(self, present: Collection[str]) -> list[dict[str, Any]]:
        """What the document saves: each alignment with the rows of proteins in *present*;
        one left with fewer than two rows is not saved."""
        out = []
        for alignment in self._kept.values():
            rows = tuple(row for row in alignment.rows if row.protein in present)
            if len(rows) >= 2:
                out.append(replace(alignment, rows=rows).to_json())
        return out


def resolve(row: AlignedRow, structure: Structure) -> ChainSequence | None:
    """The chain *row* names in *structure*, when it still has the letters it was aligned
    with (or none were recorded); None otherwise."""
    for chain in chain_sequences(structure):
        if structure.chain_label(chain.chain) != row.chain:
            continue
        if row.letters and chain.letters != row.letters:
            return None
        if len(row.positions) and int(row.positions.max()) >= len(chain.residue_at):
            return None
        return chain
    return None
