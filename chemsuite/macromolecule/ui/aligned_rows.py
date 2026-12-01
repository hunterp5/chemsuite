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
row. Which rows show, and the conservation over them, come from
:mod:`chemsuite.macromolecule.workspace.conservation`, as the 3D view's conservation colors do.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.macromolecule.align.model import Alignment
from chemsuite.macromolecule.structure.sequence import ChainSequence
from chemsuite.macromolecule.workspace.conservation import scores, shown_rows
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
    found = shown_rows(alignment, session)
    rows = []
    for item in found:
        shown, chain, positions = item.shown, item.chain, item.row.positions
        structure = shown.structure
        residue_at = item.residues
        names = np.where(positions < 0, GAP, chain.names[np.maximum(positions, 0)])
        text = chain.letters
        letters = [GAP if p < 0 else text[p] for p in positions.tolist()]
        numbers = np.where(residue_at >= 0, structure.res_seq[np.maximum(residue_at, 0)], 0)
        spread = ChainSequence(chain.chain, names, residue_at)
        label = f"{shown.name} {structure.chain_label(chain.chain)}"
        rows.append(AlignedRow(shown.id, label, spread, letters, numbers))
    return rows, scores(found, alignment.width)
