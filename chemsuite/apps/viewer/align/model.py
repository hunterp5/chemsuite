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
"""An alignment of chains as the document keeps it.

Each :class:`AlignedRow` is one chain of one protein, named by its label (``A``, or ``A
(PROA)`` where the file has segments: unique where the chain name may not be); its
``positions`` say, for every column, which position of the chain's sequence
(:func:`~..structure.sequence.chain_sequences`, the full SEQRES sequence where the file has one)
sits there, or -1 for a gap. Positions rather than residue indices are kept so the alignment
survives edits that renumber residues; the row keeps the chain's ``letters`` too, so a chain
edited since (a residue deleted from a file without SEQRES shifts the positions) is noticed and
its row left out rather than shown wrong. Each alignment has an ``id``, by which the Sequence
window names the one it shows. The saved form is plain JSON (as :mod:`..workspace.poses` is);
anything unreadable is dropped, not raised.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

#: how an alignment was made
PAIRWISE, MSA = "pairwise", "msa"


@dataclass(frozen=True, eq=False)
class AlignedRow:
    protein: str  # the protein's asset id
    chain: str  # the chain's label in that protein (``Structure.chain_label``)
    positions: np.ndarray  # int32: sequence position at each column, -1 for a gap
    letters: str = ""  # the chain's sequence when it was aligned ("" when not recorded)

    def to_json(self) -> dict[str, Any]:
        return {"protein": self.protein, "chain": self.chain, "letters": self.letters,
                "positions": self.positions.tolist()}  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> AlignedRow | None:
        if not isinstance(saved, dict):
            return None
        protein, chain, positions = saved.get("protein"), saved.get("chain"), saved.get("positions")
        letters = saved.get("letters", "")
        if not isinstance(protein, str) or not isinstance(chain, str):
            return None
        if not isinstance(letters, str):
            return None
        if not isinstance(positions, list) or not all(
            isinstance(p, int) and not isinstance(p, bool) for p in positions
        ):
            return None
        found = np.asarray(positions, dtype=np.int32)
        if letters and (found >= len(letters)).any():
            return None
        return cls(protein, chain, found, letters)

    def with_protein(self, protein: str) -> AlignedRow:
        return AlignedRow(protein, self.chain, self.positions, self.letters)


@dataclass(frozen=True, eq=False)
class Alignment:
    rows: tuple[AlignedRow, ...]
    kind: str = PAIRWISE
    #: how it was made: mode, matrix, gap costs, ... (plain JSON values)
    parameters: dict[str, Any] = field(default_factory=dict)
    title: str = ""
    id: str = ""  # unique among a document's alignments ("" until it is kept)

    @property
    def width(self) -> int:
        return len(self.rows[0].positions) if self.rows else 0

    def proteins(self) -> set[str]:
        return {row.protein for row in self.rows}

    def to_json(self) -> dict[str, Any]:
        return {"id": self.id, "title": self.title, "kind": self.kind,
                "parameters": dict(self.parameters),
                "rows": [row.to_json() for row in self.rows]}  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> Alignment | None:
        if not isinstance(saved, dict) or not isinstance(saved.get("rows"), list):
            return None
        rows = tuple(r for r in map(AlignedRow.from_json, saved["rows"]) if r is not None)
        if not rows or len({len(r.positions) for r in rows}) != 1:
            return None
        kind = saved.get("kind")
        parameters = saved.get("parameters")
        title = saved.get("title")
        id = saved.get("id")
        return cls(
            rows,
            kind if kind in (PAIRWISE, MSA) else PAIRWISE,
            parameters if isinstance(parameters, dict) else {},
            title if isinstance(title, str) else "",
            id if isinstance(id, str) else "",
        )
