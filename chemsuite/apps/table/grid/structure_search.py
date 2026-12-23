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
"""Edit ▸ Structure Search…: substructure, exact and similarity search over a structure column.

:class:`StructureSearcher` runs searches as background jobs for both the dialog
(:mod:`chemsuite.apps.table.document.structure_search_dialog`) and the
structure card in the Filters panel. The matches can be shown alone (as a filter card), selected
or added to a list, and substructure matches can be highlighted in the table's drawings.
"""

from __future__ import annotations

from collections.abc import Callable
from concurrent.futures import Executor
from typing import Any

import numpy as np
from PySide6.QtCore import QEvent, Signal
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLineEdit,
    QPushButton,
    QToolButton,
    QWidget,
)

from chemsuite.apps.table.descriptors.fingerprints import fingerprint_task
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import STRUCTURE, flat_inputs
from chemsuite.apps.table.structures.structure_search import POOL_MIN_ROWS as SEARCH_POOL_MIN_ROWS
from chemsuite.apps.table.structures.structure_search import (
    QueryError,
    SearchResult,
    StructureQuery,
    drawn_query_text,
    parse_query,
    search,
)
from chemsuite.ui.shell.jobs import QUICK, Job

from .highlights import Highlight

Run = Callable[..., Job]
#: ``on_done(oids searched, result)``
SearchDone = Callable[[np.ndarray, SearchResult], None]


def structure_columns(table: Table) -> list[str]:
    return [name for name in table.column_names if table.kind(name) == STRUCTURE]


def highlight_for(query: StructureQuery) -> Highlight | None:
    """What to highlight for *query*: substructure matches only (an exact or similar hit has
    no atoms to single out)."""
    if query.mode != "substructure":
        return None
    try:
        parsed = parse_query(query)
    except QueryError:
        return None
    return Highlight(f"{query.text}|{query.stereo}", parsed.mol, query.stereo)


class StructureSearcher:
    """Runs structure searches over one table as background jobs.

    *run* is the window's ``(label, work, on_done, lane=…, guard=…) -> Job``; *pool* returns the
    shared process pool; *highlight* shows atoms matching a query in a column's drawings.
    """

    def __init__(
        self,
        table: Table,
        run: Run,
        pool: Callable[[], Executor],
        highlight: Callable[[str, Highlight | None], None] = lambda _c, _h: None,
    ) -> None:
        self.table = table
        self._run = run
        self._pool = pool
        self.highlight = highlight

    def start(
        self,
        column: str,
        query: StructureQuery,
        on_done: SearchDone,
        *,
        oids: np.ndarray | None = None,
    ) -> Job:
        """Search *oids* (default: every row). Raises :class:`QueryError` before starting."""
        parse_query(query)
        table = self.table
        oids = table.oids.copy() if oids is None else np.asarray(oids, dtype=np.int64)
        compute, remember = fingerprint_task(table, column, query.screen_kind, oids, self._pool)
        # A cell not parsed yet has no blob: the worker parses its text; so does one with many
        # conformers, which the search does not need.
        cells = flat_inputs(table.column(column), table.slots_of(oids))

        def cells_at(rows: np.ndarray) -> list:
            return [cells[i] for i in rows.tolist()]

        # Too few rows to ever need workers: do not start the process pool for them.
        pool = self._pool if len(oids) >= SEARCH_POOL_MIN_ROWS else (lambda: None)

        def work(job: Job) -> tuple[Any, SearchResult]:
            fps = compute(job)
            result = search(
                query,
                cells_at,
                fps,
                executor=pool(),
                progress=job.report,
                cancel=job.cancel_token,
            )
            return fps, result

        def done(value: tuple[Any, SearchResult]) -> None:
            fps, result = value
            remember(fps)
            on_done(oids, result)

        return self._run(
            f"Structure search: {query.describe()}",
            work,
            done,
            lane=QUICK,
            guard=True,
            counted=True,
        )

    def start_reactions(
        self,
        column: str,
        query,
        on_done: Callable[[np.ndarray, np.ndarray], None],
    ) -> Job:
        """Search reaction column *column* for a
        :class:`~chemsuite.apps.table.reactions.apply.ReactionQuery`; *on_done* gets ``(oids,
        hits)``. Raises :class:`QueryError` before starting."""
        from chemsuite.apps.table.reactions.apply import (
            POOL_MIN_ROWS,
            parse_reaction_query,
            search_reactions,
        )

        parse_reaction_query(query)
        table = self.table
        oids = table.oids.copy()
        data = table.column(column)
        slots = table.slots_of(oids)
        cells = [
            blob if blob is not None else (text or None)
            for blob, text in zip(data.blobs(slots), data.displays(slots), strict=True)
        ]
        pool = self._pool if len(oids) >= POOL_MIN_ROWS else (lambda: None)

        def work(job: Job) -> np.ndarray:
            return search_reactions(
                query, cells, executor=pool(), progress=job.report, cancel=job.cancel_token
            )

        return self._run(
            f"Reaction search: {query.describe()}",
            work,
            lambda hits: on_done(oids, hits),
            lane=QUICK,
            guard=True,
            counted=True,
        )


class QueryInput(QWidget):
    """A query structure: typed SMILES or SMARTS, drawn, or taken from the current row."""

    changed = Signal()

    def __init__(
        self,
        current_structure: Callable[[], str] | None = None,
        parent: QWidget | None = None,
        *,
        compact: bool = False,
    ) -> None:
        super().__init__(parent)
        self._current_structure = current_structure
        self.edit = QLineEdit()
        self.edit.setPlaceholderText("SMILES or SMARTS")
        self.edit.setClearButtonEnabled(True)
        if compact:  # a pencil glyph, leaving the text box room in a narrow field
            self.draw_button = QToolButton()
            self.draw_button.setAutoRaise(True)
            self.draw_button.setFixedSize(22, 22)
            self.draw_button.setToolTip("Draw the query in the sketcher")
            self._compact = True
            self._paint_pencil()
        else:
            self.draw_button = QPushButton("Draw…")
            self._compact = False
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(4 if compact else 6)
        row.addWidget(self.edit, 1)
        row.addWidget(self.draw_button)
        if current_structure is not None:
            self.current_button = QPushButton("Current Row")
            self.current_button.setToolTip("Use the structure in the table's current row")
            self.current_button.clicked.connect(self.use_current_row)
            row.addWidget(self.current_button)
        self.edit.textChanged.connect(lambda _t: self.changed.emit())
        self.draw_button.clicked.connect(self.draw)

    def _paint_pencil(self) -> None:
        from chemsuite.ui.shell.glyphs import glyph

        self.draw_button.setIcon(glyph("pencil", self.palette().text().color()))

    def changeEvent(self, event) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange and getattr(self, "_compact", False):
            self._paint_pencil()

    def text(self) -> str:
        return self.edit.text()

    def set_text(self, text: str) -> None:
        self.edit.setText(text)

    #: the molfile last drawn, and the query text it became (to redraw a SMARTS query)
    _drawn: tuple[str, str] | None = None

    def use_current_row(self) -> None:
        text = self._current_structure() if self._current_structure else ""
        if text:
            self.edit.setText(text)

    def draw(self) -> None:
        """Draw the query in the sketcher. A drawing with query features comes back as SMARTS
        (``drawn_query_text``); drawing again reopens the drawing, not the SMARTS."""
        from chemsuite.apps.table.model.structure_input import read_structure
        from chemsuite.apps.table.sketcher import SketcherDialog

        start = self.edit.text()
        if self._drawn is not None and self._drawn[1] == start:
            start = self._drawn[0]  # SMARTS cannot be drawn back; the molfile can
        dialog = SketcherDialog(start, "Query Structure", self)
        if not dialog.exec():
            return
        result = dialog.molblock
        parsed = read_structure(result) if result else None
        if parsed is None or parsed.mol is None:
            return
        text = drawn_query_text(parsed.mol) if parsed.kind == "molfile" else result
        self._drawn = (result, text)
        self.edit.setText(text)


def describe_query(query: StructureQuery) -> tuple[str, bool]:
    """``(a line about the query, whether it can be searched)``."""
    if not query.text.strip():
        return "Enter a structure, draw one, or use the current row.", False
    try:
        parsed = parse_query(query)
    except QueryError as err:
        return str(err), False
    if parsed.is_smarts:
        return f"SMARTS pattern, {parsed.mol.GetNumAtoms()} atom(s)", True
    from rdkit.Chem import rdMolDescriptors

    return f"Structure {rdMolDescriptors.CalcMolFormula(parsed.mol)}", True
