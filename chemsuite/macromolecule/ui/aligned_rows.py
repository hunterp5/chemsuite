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
"""The Sequence window's rows for a kept alignment: one per aligned chain, in column space.

Each row is the chain's sequence spread over the alignment's columns, ``-`` in a gap. Its
``residue_at`` gives the residue at each column (-1 in a gap or where the residue is not
modelled), so selecting, hovering and scrolling to a residue work as they do on a chain's own
row. A row whose protein is gone or not shown, or whose chain has changed since it was aligned
(:func:`~chemsuite.macromolecule.workspace.alignments.resolve`), is left out. The conservation
of each column (:mod:`chemsuite.macromolecule.align.conservation`) is worked out over the rows
shown.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.macromolecule.align import conservation
from chemsuite.macromolecule.align.model import Alignment
from chemsuite.macromolecule.structure.sequence import ChainSequence
from chemsuite.macromolecule.workspace.alignments import resolve
from chemsuite.macromolecule.workspace.session import WorkbenchSession

GAP = "-"


@dataclass(frozen=True)
class AlignedRow:
    protein: str
    label: str
    sequence: ChainSequence  # the chain spread over the columns
    letters: list[str]
    numbers: np.ndarray  # author residue number at each column (0 in a gap)


def aligned_rows(
    alignment: Alignment, session: WorkbenchSession
) -> tuple[list[AlignedRow], np.ndarray]:
    """The rows of *alignment* that can be shown, and each column's conservation over them."""
    rows = []
    for row in alignment.rows:
        shown = session.display(row.protein)
        if shown is None or not shown.visible:
            continue
        structure = shown.structure
        chain = resolve(row, structure)
        if chain is None:
            continue
        positions = row.positions
        gap = positions < 0
        safe = np.where(gap, 0, positions)
        residue_at = np.where(gap, -1, chain.residue_at[safe]).astype(np.int32)
        names = np.where(gap, GAP, chain.names[safe])
        letters_of = chain.letters
        letters = [GAP if p < 0 else letters_of[p] for p in positions.tolist()]
        numbers = np.where(residue_at >= 0, structure.res_seq[np.maximum(residue_at, 0)], 0)
        spread = ChainSequence(chain.chain, names, residue_at)
        label = f"{shown.name} {structure.chain_label(chain.chain)}"
        rows.append(AlignedRow(shown.id, label, spread, letters, numbers))
    scores = conservation.scores(["".join(r.letters) for r in rows]) if len(rows) >= 2 else \
        np.zeros(alignment.width)  # fmt: skip
    return rows, scores
