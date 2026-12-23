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
"""Screening a library file (a vendor catalog, say) against a 3D pharmacophore (H10).

The file is streamed in batches and never held in memory, as :mod:`.screen` does for a similarity
search, but the two stages are differently shaped. A similarity search has a cheap way to *rank* a
compound — a fingerprint — so it ranks the whole file, keeps the best, and scores only those. A
pharmacophore has no cheap ranking: the fit score is the matcher's own answer and there is nothing
below it. What it does have is a cheap way to *rule a compound out* — its feature counts, from
SMARTS and no coordinates (:func:`~chemsuite.chem.pharmacophore.perceive.counts`), which can only
ever say "no, certainly" (:func:`~chemsuite.chem.pharmacophore.match.possible`).

So the screen is one pass: each batch is filtered by counts, the survivors alone are matched, and
the best ``top_k`` hits are kept in a heap while the rest are dropped as they go by. The
prefilter's whole worth is that matching costs about 70 times what counting does, measured in
`docs/pharmacophore/h7-review.md`, and that it never drops a compound the matcher would hit.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from concurrent.futures import Executor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import rdBase

from chemsuite.apps.table.model.load import TableBuilder
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import Column, NumberColumn
from chemsuite.apps.table.superpose.run import mol_of_cell
from chemsuite.chem.io.formats import Structures
from chemsuite.chem.io.load import read_batches
from chemsuite.chem.pharmacophore import match as matching
from chemsuite.chem.pharmacophore import perceive
from chemsuite.chem.pharmacophore.model import Hypothesis
from chemsuite.core.jobs import Cancelled, CancelToken

from . import pharm3d
from .pharm3d import DEFAULTS, MATCHED_COLUMN, RMSD_COLUMN, SCORE_COLUMN, Settings

# one package, one streaming screen: the heap, the batch slicing and the structure column's name
# are the same work for both, and live with the search that needed them first
from .screen import TOP_K, Hits, _Best, _lengths, slice_batch, structure_name


@dataclass
class PharmHits(Hits):
    """:class:`~.screen.Hits` with what the prefilter did: how many compounds it let through to
    the matcher, and how many of those matched before ``top_k`` kept the best."""

    considered: int = 0
    matched: int = 0

    @property
    def dropped(self) -> int:
        """Compounds the counts ruled out before any conformer was made."""
        return max(0, self.readable - self.considered)


def screen_file(
    path: str | Path,
    hypothesis: Hypothesis,
    settings: Settings = DEFAULTS,
    *,
    top_k: int = TOP_K,
    threshold: float = 0.0,
    asset_id: str | None = None,
    pose_column: str = "",
    executor: Executor | None = None,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> PharmHits:
    """The compounds in *path* that meet *hypothesis*, as a table, best fit first.

    At most *top_k* of them are kept (0: every hit reaching *threshold*). With *asset_id* each
    hit's aligned pose is kept in a structure column named *pose_column*, naming that asset as a
    row screened in the table does.

    Cancelling stops the scan and keeps the hits found by then (``cancelled`` says so); the file
    is never read twice.
    """
    pharm3d.check_hypothesis(hypothesis)
    keeper = _Best(top_k)
    scanned = readable = considered = matched = 0
    stopped = False
    try:
        for batch in read_batches(path, executor=executor, progress=progress, cancel=cancel):
            name = structure_name(batch)
            if name is None:
                raise ValueError("the file has no structure column")
            scanned += _lengths(batch)
            cells = batch[name].inputs()
            rows, read = _survivors(hypothesis, cells)
            readable += read
            considered += len(rows)
            if len(rows):
                hits = pharm3d.score(
                    [cells[row] for row in rows],
                    hypothesis,
                    settings,
                    asset_id=asset_id,
                    executor=executor,
                    cancel=cancel,
                )
                scores = np.array([hit.score for hit in hits], float)
                matched += int(np.isfinite(scores).sum())
                keeper.offer(
                    _with_hits(slice_batch(batch, rows), hits, asset_id, pose_column),
                    scores,
                    threshold,
                )
            if cancel is not None and cancel.cancelled:
                stopped = True
                break
    except Cancelled:  # the reader or the matcher stopped; what is kept is still good
        stopped = True
    table = _kept(keeper.batches())
    return PharmHits(table, scanned, readable, stopped, considered, matched)


def _survivors(hypothesis: Hypothesis, cells: Sequence) -> tuple[np.ndarray, int]:
    """Which of *cells* could match at all, and how many could be read.

    This is the prefilter: the molecule is read and its features counted from SMARTS, which costs
    a fraction of making conformers and aligning them. A blank or unreadable cell is no hit.
    """
    keep: list[int] = []
    read = 0
    with rdBase.BlockLogs():
        for row, cell in enumerate(cells):
            mol = mol_of_cell(cell)
            if mol is None:
                continue
            read += 1
            if matching.possible(hypothesis, perceive.counts(mol)):
                keep.append(row)
    return np.array(keep, dtype=int), read


def _with_hits(
    batch: dict, hits: Sequence[pharm3d.Hit], asset_id: str | None, pose_column: str
) -> dict:
    """*batch* with the screen's own columns beside the file's, so the heap carries them and a
    row that loses is dropped with them."""
    out = dict(batch)
    out[SCORE_COLUMN] = [_text(hit.score, 3) for hit in hits]
    out[MATCHED_COLUMN] = [_text(hit.matched, 0) for hit in hits]
    out[RMSD_COLUMN] = [_text(hit.rmsd, 2) for hit in hits]
    if asset_id is not None and pose_column:
        out[pose_column] = Structures(
            [hit.pose[1] if hit.pose is not None else "" for hit in hits],
            [hit.pose[0] if hit.pose is not None else b"" for hit in hits],
        )
    return out


def _text(value: float, places: int) -> str:
    """A number as the kept batch carries it; a miss is blank, as it is in a screened table."""
    return "" if not np.isfinite(value) else f"{value:.{places}f}"


def _kept(batches: Sequence[dict]) -> Table:
    """The kept rows as a table, the screen's own columns made numbers again."""
    builder = TableBuilder()
    for batch in batches:
        builder.add(batch)
    table = builder.build()
    if not len(table):
        return table
    columns: dict[str, Column] = {
        name: table.column(name).take(np.arange(len(table))) for name in table.column_names
    }
    for name, places in ((SCORE_COLUMN, 3), (MATCHED_COLUMN, 0), (RMSD_COLUMN, 2)):
        if name in columns:
            columns[name] = NumberColumn.from_floats(_numbers(table, name), places)
    return Table.from_columns(columns)


def _numbers(table: Table, name: str) -> np.ndarray:
    out = np.full(len(table), np.nan)
    for row, oid in enumerate(table.oids.tolist()):
        text = table.cell(name, int(oid))
        if text:
            out[row] = float(text)
    return out
