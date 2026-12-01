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
"""A kept alignment's conservation on the proteins it aligns: per residue, and as color.

Only the rows that can be shown count: a protein that is shown, whose chain still has the
letters it was aligned with (:func:`.alignments.resolve`). Conservation is worked out over
those rows (:func:`chemsuite.macromolecule.align.conservation.scores`), so hiding a protein
changes it, as it does in the Sequence window.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..align import conservation
from ..align.model import AlignedRow, Alignment
from ..look import colours
from ..look.display import Display
from ..structure.sequence import ChainSequence
from .alignments import resolve
from .session import SET, WorkbenchSession


@dataclass(frozen=True)
class ShownRow:
    row: AlignedRow
    shown: Display
    chain: ChainSequence

    @property
    def residues(self) -> np.ndarray:
        """The residue at each column (-1 in a gap or where the residue is not modelled)."""
        positions = self.row.positions
        safe = np.where(positions < 0, 0, positions)
        return np.where(positions < 0, -1, self.chain.residue_at[safe]).astype(np.int32)


def shown_rows(alignment: Alignment, session: WorkbenchSession) -> list[ShownRow]:
    out = []
    for row in alignment.rows:
        shown = session.display(row.protein)
        if shown is None or not shown.visible:
            continue
        chain = resolve(row, shown.structure)
        if chain is not None:
            out.append(ShownRow(row, shown, chain))
    return out


def scores(rows: list[ShownRow], width: int) -> np.ndarray:
    """Each column's conservation over *rows* (zeros with fewer than two)."""
    if len(rows) < 2:
        return np.zeros(width)
    letters = [r.chain.letters for r in rows]
    gapped = ["".join("-" if p < 0 else text[p] for p in r.row.positions.tolist())
              for r, text in zip(rows, letters, strict=True)]  # fmt: skip
    return conservation.scores(gapped)


def colour_by_conservation(session: WorkbenchSession, alignment: Alignment) -> int:
    """Color each aligned residue of the shown proteins by its column's conservation grade
    (:data:`~chemsuite.macromolecule.look.colours.CONSERVATION_GRADES`); other atoms keep
    their colors, and so does the selection. Returns how many residues were colored."""
    rows = shown_rows(alignment, session)
    if len(rows) < 2:
        return 0
    grade = colours.conservation_grade(scores(rows, alignment.width))
    masks: list[dict[str, np.ndarray]] = [{} for _ in colours.CONSERVATION_GRADES]
    count = 0
    for r in rows:
        residues = r.residues
        held = residues >= 0
        count += int(held.sum())
        structure = r.shown.structure
        for g in np.unique(grade[held]).tolist():
            atoms = np.isin(structure.residue_of, residues[held & (grade == g)]) & r.shown.active
            mask = masks[g].get(r.shown.id)
            masks[g][r.shown.id] = atoms if mask is None else mask | atoms
    was = session.selection()
    for g, chosen in enumerate(masks):
        if chosen:
            session.select(chosen, SET)
            session.colour(tuple(float(c) for c in colours.CONSERVATION_GRADES[g]))
    session.select(was, SET)
    return count
