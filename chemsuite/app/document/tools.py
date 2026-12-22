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
"""Tools: self-contained features that plug into the main window's menus.

Each tool declares a :class:`Tool` in its own module; the window builds its menus from the
declarations and hands each tool a :class:`ToolContext` when it opens. The context is the
whole API a tool gets: read the table, see the selection, run background work, write result
columns. Tools never reach into the window, so adding one never means editing it.
"""

from __future__ import annotations

import contextlib
import importlib
import importlib.util
from collections.abc import Callable, Collection, Mapping, Sequence
from concurrent.futures import Executor
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any, TypeVar

import numpy as np
from PySide6.QtCore import QItemSelectionModel, QSize
from PySide6.QtGui import QImage
from PySide6.QtWidgets import (
    QAbstractItemView,
    QDialog,
    QDockWidget,
    QMainWindow,
    QMenuBar,
    QStatusBar,
    QWidget,
)

from chemsuite.core.history import Op
from chemsuite.core.jobs import Cancelled
from chemsuite.core.lists import RowLists
from chemsuite.core.selection import Selection
from chemsuite.core.table import Table
from chemsuite.core.table.columns import (
    REACTION,
    STRUCTURE,
    Column,
    StructureColumn,
    flat_inputs,
)
from chemsuite.plotting.data import scope_oids

from ..shell.job_host import JobHost
from ..shell.jobs import QUEUE, TABLE, Job
from ..table.highlights import set_source
from ..widgets.panel import OptionsPopup as OptionsPopup  # a panel's gear-button popup
from ..widgets.panel import ToolPanel as ToolPanel  # what a tool's panel is built on
from ..widgets.panel_window import PanelWindow
from .workspace import LINK_PREFIX as LINK_PREFIX
from .workspace import LinkedDocument as LinkedDocument  # a part naming its own document

if TYPE_CHECKING:
    from ..plots.pair_scatter import PairScatter
    from .main_window import MainWindow


T = TypeVar("T")
#: seconds between checks for a cancel while waiting on a worker process
WAIT_STEP = 0.1
RESULT_MS = 8000  # how long a finished tool's message stays in the status bar

#: the tool behind Data ▸ Browser and a cell's Browse (its ``open_at``)
BROWSER_TOOL = "viewer"


@dataclass(frozen=True)
class Tool:
    """A menu entry and what it opens.

    ``menu`` is the menu path, e.g. ``("Chemistry",)`` or ``("Chemistry", "Calculate")``;
    an empty path leaves the action for the window to place (Data ▸ Browser).
    ``requires`` names importable modules; a tool whose module is missing is shown disabled
    with the reason. ``needs_structures`` disables the tool while the table has no structure
    column, ``needs_reactions`` while it has no reaction column, and ``needs`` (given the table,
    the reason the tool cannot run there, "" when it can) for anything else, such as a column
    another tool writes. :meth:`unavailable` gives the reason shown. ``restore`` reopens a panel
    saved with the document: a panel that should be saved is a ``ToolPanel`` whose ``tool_id``
    names the tool whose ``restore`` takes its ``state()``. ``aliases`` are former ids whose
    saved panels this tool restores (a tool that was renamed or merged into another).
    ``open_at`` opens the tool at a row (a cell's Browse) or, given None, as Data ▸ Browser
    does: the window asks the tool with :data:`BROWSER_TOOL`'s id, never importing it.
    ``bar_button`` (with an empty ``menu``) puts a button of that name on the menu bar that
    opens the tool (a menu of that name holding it on macOS, whose menu bar has no buttons).
    ``app`` is the application of the suite the tool belongs to (``TABLE`` or ``VIEWER``):
    its jobs queue, report and are logged there (:attr:`ToolContext.jobs`).
    """

    id: str
    title: str
    menu: tuple[str, ...]
    open: Callable[[ToolContext], Any]
    requires: tuple[str, ...] = ()
    needs_structures: bool = False
    needs_reactions: bool = False
    needs: Callable[[Table], str] | None = None
    shortcut: str | None = None
    tip: str = ""
    restore: Callable[[ToolContext, dict], Any] | None = None
    aliases: tuple[str, ...] = ()
    #: a separator follows this tool in its menu (ends a group)
    separator_after: bool = False
    #: opens the tool at a row, and at the column whose cell was used where it is given
    open_at: Callable[[ToolContext, int | None, str | None], Any] | None = None
    bar_button: str = ""
    app: str = TABLE

    def missing(self) -> list[str]:
        """Required modules that cannot be imported."""
        return [name for name in self.requires if importlib.util.find_spec(name) is None]

    def unavailable(self, table: Table) -> str:
        """Why the tool cannot run on *table* ("" when it can): the menu entry is grayed out
        with this as its tooltip."""
        missing = self.missing()
        if missing:
            return f"Needs {', '.join(missing)}, which is not installed"
        kinds = {table.kind(name) for name in table.column_names}
        if self.needs_structures and STRUCTURE not in kinds:
            return "Needs a structure column"
        if self.needs_reactions and REACTION not in kinds:
            return "Needs a reaction column"
        return self.needs(table) if self.needs is not None else ""


class ToolContext:
    """What a tool may do with the open document (and nothing else), its work running and
    reporting in *app* (see :attr:`Tool.app`)."""

    def __init__(self, window: MainWindow, app: str = TABLE) -> None:
        self._window = window
        self._app = app
        self._finishing: Job | None = None  # the job whose results are being applied

    # -- reading ------------------------------------------------------------------------------
    @property
    def table(self) -> Table:
        return self._window.workspace.table

    @property
    def selection(self) -> Selection:
        return self._window.workspace.selection

    @property
    def lists(self) -> RowLists:
        """The document's named row lists."""
        return self._window.workspace.lists

    @property
    def parent(self) -> QWidget:
        """Parent for the tool's dialogs."""
        return self._window

    def structure_columns(self) -> list[str]:
        table = self.table
        return [name for name in table.column_names if table.kind(name) == STRUCTURE]

    def reaction_columns(self) -> list[str]:
        table = self.table
        return [name for name in table.column_names if table.kind(name) == REACTION]

    def default_reaction_column(self) -> str | None:
        """The current cell's column when it holds reactions, else the first reaction column."""
        current = self.current_column()
        names = self.reaction_columns()
        return current if current in names else (names[0] if names else None)

    def current_column(self) -> str | None:
        """The column of the table's current cell, if any."""
        index = self._window.view.currentIndex()
        return self._window.workspace.model.column_name(index.column()) if index.isValid() else None

    def current_oid(self) -> int | None:
        """The row of the table's current cell, if any."""
        index = self._window.view.currentIndex()
        return self._window.workspace.model.oid_at(index.row()) if index.isValid() else None

    def set_current_oid(self, oid: int) -> bool:
        """Make *oid* the table's current row (the selection is left alone), scrolled into
        view. False when the row is hidden by a filter or gone."""
        view, model = self._window.view, self._window.workspace.model
        row = int(model.rows_of_oids([oid])[0])
        if row < 0:
            return False
        current = view.currentIndex()
        target = model.index(row, current.column() if current.isValid() else 0)
        if target != current:
            view.selectionModel().setCurrentIndex(
                target, QItemSelectionModel.SelectionFlag.NoUpdate
            )
        view.scrollTo(target, QAbstractItemView.ScrollHint.EnsureVisible)
        return True

    def browse_to(self, oid: int) -> bool:
        """For the Browser: make *oid* the current row, scrolled to the top of the table (not
        sideways) and marked (:meth:`mark_row`); the selection is left alone. False when the
        row is hidden by a filter or gone (it is still marked, for when it shows again)."""
        self.mark_row(oid)
        view, model = self._window.view, self._window.workspace.model
        sideways = view.horizontalScrollBar().value()
        if not self.set_current_oid(oid):
            return False
        row = int(model.rows_of_oids([oid])[0])
        view.scrollTo(model.index(row, 0), QAbstractItemView.ScrollHint.PositionAtTop)
        view.horizontalScrollBar().setValue(sideways)
        return True

    def mark_row(self, oid: int | None) -> None:
        """Outline and tint *oid*'s row in the table without selecting it (None clears it)."""
        from chemsuite.app.table.row_mark import set_row_mark

        set_row_mark(self._window.view, oid)

    def watch_current(self, callback: Callable[[int | None], None]) -> Callable[[], None]:
        """Call *callback* with the new current row whenever the table's current row changes;
        returns the function that stops it."""
        selection_model = self._window.view.selectionModel()

        def changed(current, _previous) -> None:
            model = self._window.workspace.model
            callback(model.oid_at(current.row()) if current.isValid() else None)

        selection_model.currentChanged.connect(changed)

        def stop() -> None:
            # RuntimeError: the document (and its model) closed first
            with contextlib.suppress(RuntimeError, TypeError):
                selection_model.currentChanged.disconnect(changed)

        return stop

    def default_structure_column(self) -> str | None:
        """The current cell's column when it holds structures, else the first structure column."""
        current = self.current_column()
        names = self.structure_columns()
        return current if current in names else (names[0] if names else None)

    def target_oids(self, selected_only: bool) -> np.ndarray:
        """The rows a tool works on: the selected rows, or every row (storage order)."""
        return self.selection.as_array() if selected_only else self.table.oids.copy()

    def scope_oids(self, scope: str) -> np.ndarray:
        """The rows in *scope*: ``"selected"``, ``"shown"`` (passing the filters, in view
        order) or ``"all"`` (storage order)."""
        return scope_oids(self.table, self.selection.as_array(), scope)

    # -- work ---------------------------------------------------------------------------------
    @property
    def jobs(self) -> JobHost:
        """The document's jobs in the tool's own application: what its window reports."""
        return self._window.jobs.for_app(self._app)

    def run(
        self,
        label: str,
        work: Callable[[Job], Any],
        on_done: Callable[[Any], None],
        *,
        lane: str = QUEUE,
        keep_partial: bool = False,
        background: bool = False,
        counted: bool | None = None,
    ) -> Job:
        """Run *work* in the background; *on_done* runs on the GUI thread when it finishes.

        Heavy work goes in the job queue (one job at a time, in order); pass ``lane=QUICK``
        for short interactive work that should never wait behind it, and ``lane=LONG`` for a run
        of hours (molecular dynamics), which waits only for another of its kind. The window stays
        usable throughout. A message shown from *on_done* becomes the job's result line.

        With *keep_partial*, a cancelled job whose work raised ``Cancelled(partial=…)`` still
        calls *on_done* with that partial result, so finished rows are written, not thrown away.
        *on_done* must then accept a result covering only the first rows.

        Every tool that writes per-row results (or picks rows one at a time) keeps partial
        results this way: its core function raises ``Cancelled(partial)`` with what it
        finished (see ``compute_descriptors``, ``generate_conformers``, ``max_similarity``,
        ``decompose``, ``_maxmin``), and its dialog passes ``keep_partial=True``. Only work
        whose result means nothing until complete (a model fit, an embedding, clustering, a
        pair search) leaves it off.

        *counted* says the job's progress counts molecules or rows, shown in the status bar
        as "(120/500)"; it defaults to *keep_partial* (per-row work). Whole-dataset work (a
        plot, a fit, an embedding) shows only its title.

        *background* marks work the user did not ask for (a panel making things ahead):
        closing the document cancels it without asking.
        """
        holder: list[Job] = []

        def finish(result: Any) -> None:
            self._finishing = holder[0]
            try:
                on_done(result)
            finally:
                self._finishing = None

        job = self.jobs.run(
            label,
            work,
            finish,
            lane=lane,
            guard=True,
            keep_partial=keep_partial,
            counted=keep_partial if counted is None else counted,
        )
        job.background = background
        holder.append(job)
        return job

    def process_pool(self) -> Executor:
        """The shared worker processes, for CPU-heavy work inside a job."""
        return self.jobs.runner.process_pool()

    def workers_for(self, rows: int, min_rows: int) -> Executor | None:
        """The shared worker processes when *rows* is at least *min_rows* (each tool knows
        when its work per row outweighs starting the workers), else None: run in the job's
        own thread."""
        return self.process_pool() if rows >= min_rows else None

    def in_process(self, job: Job, fn: Callable[..., T], *args: Any, **kwargs: Any) -> T:
        """``fn(*args, **kwargs)`` in a worker process of its own, waited for from *job*'s
        thread.

        For work that holds Python's GIL for long stretches (numba's compiler, UMAP and t-SNE,
        long C calls): in the job's own thread it would freeze the window, since the GUI
        thread needs the GIL too. The process may use every core but one, as the job's thread
        could. *fn* and its arguments must pickle. A cancel stops the wait at once (raising
        ``Cancelled``); a call already running finishes in its process and its answer is
        dropped.
        """
        future = self.jobs.runner.wide_process().submit(fn, *args, **kwargs)
        while True:
            try:
                return future.result(timeout=WAIT_STEP)
            except TimeoutError:
                if job.cancel_token.cancelled:
                    future.cancel()
                    raise Cancelled() from None

    def cell_has_3d(self, column: str, oid: int) -> bool:
        """Whether *column*'s cell at *oid* holds 3D coordinates — the Conformers tool's work,
        a pose, a cell read from an SD or mol2 file.

        What a cell's Browse asks before it opens the Browser, so a 3D cell opens in 3D with
        its conformers rather than in 2D.
        """
        from chemsuite.core.mols import has_3d

        table = self.table
        if column not in table or table.kind(column) != STRUCTURE:
            return False
        slots = table.slots_of([oid])
        if not len(slots):
            return False
        mol = table.column(column).mol(int(slots[0]))
        return mol is not None and has_3d(mol)

    def in_display_order(self, oids: Sequence[int] | np.ndarray) -> np.ndarray:
        """*oids* in the order the table shows them: the rows on screen first, top to bottom,
        then any the filters hide, in the order they were given.

        For per-row work that keeps what it finished when cancelled. The row scopes count
        every row in storage order (``plotting.data.scope_oids``), which is not the order a
        sorted table shows, so a cancelled run left its finished rows scattered down the
        window. Run in this order and they are the rows at the top of it instead.
        """
        wanted = np.asarray(oids, dtype=np.int64)
        if len(wanted) < 2:
            return wanted
        table = self.table
        shown = table.oids[table.view()]
        rank = {int(oid): i for i, oid in enumerate(shown.tolist())}
        hidden = len(rank)  # rows the filters hide sort after every row on screen
        keys = np.array([rank.get(int(oid), hidden) for oid in wanted.tolist()], dtype=np.int64)
        return wanted[np.argsort(keys, kind="stable")]

    def structure_inputs(self, column: str, oids: Sequence[int] | np.ndarray) -> list:
        """*column*'s structures for *oids* as worker processes take them (see
        :meth:`StructureColumn.worker_inputs`), in *oids* order."""
        table = self.table
        return table.column(column).worker_inputs(table.slots_of(oids))

    def flat_structure_inputs(self, column: str, oids: Sequence[int] | np.ndarray) -> list:
        """:meth:`structure_inputs` for read-only work on the 2D structure (descriptors,
        fingerprints, searches): cells with many conformers come as their SMILES (see
        :meth:`StructureColumn.flat_inputs`)."""
        table = self.table
        return flat_inputs(table.column(column), table.slots_of(oids))

    def texts(self, column: str, oids: Sequence[int] | np.ndarray) -> list[str]:
        """*column*'s cell texts for *oids*, in *oids* order ("" for a blank cell).

        What a tool needs when a column holds labels rather than numbers: the classes a model
        predicts, a series name, a flag. Numbers come from ``plotting.data.numbers`` instead,
        which gives a float array with NaN for a blank.
        """
        table = self.table
        if not column or column not in table:
            return ["" for _ in np.asarray(oids, dtype=np.int64)]
        return list(table.column(column).displays(table.slots_of(oids)))

    def row_numbers(self, oids: Sequence[int] | np.ndarray) -> np.ndarray:
        """Each of *oids*' 0-based position among the shown rows, in *oids* order; -1 for a
        row the filters hide. What a tool shows as "Row 12" when a row has no label."""
        table = self.table
        position = np.full(len(table), -1, dtype=np.int64)
        view = table.view()
        position[view] = np.arange(len(view))
        return position[table.slots_of(oids)]

    def row_labels(self, column: str | None, oids: Sequence[int] | np.ndarray) -> list[str]:
        """*column*'s texts for *oids*, or "Row 12" (the number the table shows, "(hidden
        row)" when filtered out) without a label column."""
        if column and column in self.table:
            return self.texts(column, oids)
        return [
            f"Row {r + 1:,}" if r >= 0 else "(hidden row)" for r in self.row_numbers(oids).tolist()
        ]

    def distinct_values(self, column: str, oids: Sequence[int] | np.ndarray) -> list[str]:
        """*column*'s distinct cell texts over *oids*, first seen first, blanks left out.

        The building blocks of an enumeration: a structure column's compounds, or the
        substituent labels a decomposition wrote.
        """
        table = self.table
        if not column or column not in table:
            return []
        seen: dict[str, None] = {}
        for text in table.column(column).displays(table.slots_of(oids)):
            if text:
                seen.setdefault(text, None)
        return list(seen)

    # -- writing ------------------------------------------------------------------------------
    def apply_results(
        self,
        results: Mapping[str, tuple[np.ndarray, Sequence[object] | Column]],
        *,
        label: str,
        overwrite: bool | Collection[str] = False,
        extra_ops: Sequence[Op] = (),
    ) -> dict[str, str]:
        """Write result columns as one undoable step, skipping rows deleted meanwhile, with
        *extra_ops* (run first) such as adding an asset the results refer to.

        Returns ``{requested name: actual name}``.
        """
        table = self.table
        kept: dict[str, tuple[np.ndarray, Sequence[object] | Column]] = {}
        for name, (oids, values) in results.items():
            oids = np.asarray(oids, dtype=np.int64)
            present = np.isin(oids, table.oids)
            if not present.all():  # the user deleted rows while the job ran
                index = np.flatnonzero(present)
                values = (
                    values.take(index)
                    if isinstance(values, Column)
                    else [values[i] for i in index.tolist()]
                )
                oids = oids[present]
            kept[name] = (oids, values)
        return table.apply_results(kept, label=label, overwrite=overwrite, extra_ops=extra_ops)

    def add_rows(
        self,
        cells: Mapping[str, Sequence[str]],
        label: str,
        *,
        structures: Collection[str] = (),
        extra_ops: Sequence[Op] = (),
    ) -> np.ndarray:
        """Append rows (one undo step, with *extra_ops* such as adding a protein) and return
        their oids. Columns named in *structures* are made Structure columns when new, parsed
        now (a molfile shows as its SMILES and keeps its coordinates); other new columns are
        text or numbers by their values."""
        table = self.table
        data: dict[str, Sequence[str] | Column] = {}
        for name, values in cells.items():
            if name in structures and (name not in table or table.kind(name) == STRUCTURE):
                from chemsuite.core.mols import parse_structure

                parsed = [parse_structure(str(v)) for v in values]
                data[name] = StructureColumn.from_parsed([b for b, _ in parsed],
                                                         [t for _, t in parsed])  # fmt: skip
            else:
                data[name] = list(values)
        return table.add_rows(data, label=label, extra_ops=extra_ops)

    def remove_rows(
        self, oids: Sequence[int] | np.ndarray, label: str, *, extra_ops: Sequence[Op] = ()
    ) -> None:
        """Delete rows (one undo step, with *extra_ops* such as removing a protein)."""
        self.table.remove_rows(oids, label=label, extra_ops=extra_ops)

    def edit(self, label: str, ops: Sequence[Op]) -> None:
        """Change the document with *ops* (e.g. adding a protein) as one undo step."""
        self.table.edit(label, ops)

    def cell_ops(
        self, column: str, oids: Sequence[int] | np.ndarray, values: Sequence[object]
    ) -> list[Op]:
        """The ops that write *values* into *column* at *oids*, to run with others as one
        undo step (:meth:`edit`, or a protein edit in the workbench)."""
        return self.table.cell_ops(column, oids, values)

    def document_part(self, key: str, make: Callable[[Any], T]) -> T:
        """The document's part saved under *key*, made by ``make(saved)`` when first asked for
        (see :class:`~.workspace.DocumentPart`): state that lives and is saved with the
        document whether or not the tool's window is open."""
        return self._window.workspace.part(key, make)

    def document_folder(self) -> Path | None:
        """The folder the document is saved in (None before it is)."""
        path = self._window.workspace.path
        return path.parent if path is not None else None

    def cache_folder(self, name: str) -> Path:
        """A folder (not yet created) for downloads kept between sessions, such as ``ccd``."""
        from ..shell.settings_hub import cache_folder

        return cache_folder() / name

    def network_allowed(self) -> bool:
        """False when IT policy turns downloads off (say so instead of offering them)."""
        from chemsuite.core.download import network_allowed

        return network_allowed()

    # -- showing ------------------------------------------------------------------------------
    def add_panel(
        self, widget: QWidget, title: str, *, beside: QWidget | None = None
    ) -> QDockWidget:
        """Show *widget* in a dock beside the table; it closes with the document.

        A ``ToolPanel``'s ``close_panel()`` is called when the dock is closed, and its
        ``titleChanged`` keeps the dock's title up to date.

        *beside* is a widget whose own window should hold the panel instead — the result of a
        workspace with a window of its own (the Protein Viewer) belongs beside the structure
        it describes. When that window cannot hold panels, or is not open, the dock goes
        beside the table as usual.
        """
        host = beside.window() if beside is not None else None
        if isinstance(host, PanelWindow):
            return host.add_panel(widget, title)
        return self._window.add_panel(widget, title)

    def find_panel(self, tool_id: str, *, front: bool = True) -> QWidget | None:
        """The open panel of *tool_id*, if there is one (raised to the front, its window
        restored if minimized, unless *front* is False).

        A tool that produces more results of the same kind (further retrosynthetic routes,
        say) fills the panel it already has instead of opening a second one. A lookup that
        only updates an open panel (a running job's progress) passes ``front=False``, so it
        never pulls a window up the user has put away.
        """
        return self._window.tool_panels.find(tool_id, front=front)

    def add_window(
        self,
        widget: QWidget,
        title: str,
        *,
        menu_bar: QMenuBar | None = None,
        on_close: Callable[[], None] | None = None,
        docks: bool = False,
        status: QStatusBar | None = None,
        name: Callable[[], str] | None = None,
        modified: Callable[[], bool] | None = None,
    ) -> QMainWindow:
        """Show *widget* in a window of its own (not dockable), with *menu_bar* as its menus.

        The window is titled "*title* — document", closes with the document (calling
        *on_close* first) and, when the widget has ``tool_id`` and ``state()``, is saved and
        reopened with it, in the same size and place.

        With *docks*, the window can hold tool panels of its own, which a tool puts there
        with ``add_panel(..., beside=widget)``.

        *status* is the widget's own status strip. The window wears it at its foot, so it
        reaches the full width below the panes docked beside the widget.

        *name* and *modified* are given by a widget whose document is not this one (a
        :class:`LinkedDocument`), for its title.
        """
        return self._window.tool_panels.add_window(widget, title, menu_bar, on_close, docks,
                                                   status, name, modified)  # fmt: skip

    def tool_options(self, key: str) -> dict:
        """The values the dialog *key* (its tool id) was last run with, for this user."""
        from ..shell.settings_hub import settings_hub

        return dict(settings_hub().user.tool_options.get(key, {}))

    def set_tool_options(self, key: str, values: dict) -> None:
        """Remember *values* as the dialog *key*'s (JSON scalars or lists of them)."""
        from ..shell.settings_hub import settings_hub

        def change(settings) -> None:
            settings.tool_options[key] = dict(values)

        settings_hub().update_quietly(change)

    def show_dialog(self, dialog: QDialog) -> QDialog:
        """Show a tool's dialog without blocking the window.

        The table stays usable (select rows, change filters) while the dialog is open. The
        dialog closes with the document.
        """
        return self._window.show_dialog(dialog)

    def structure_image(
        self, column: str, oid: int, size: QSize, *, fit: bool = False
    ) -> QImage | None:
        """A drawing of one structure cell (cached; None for a blank or invalid cell). With
        *fit*, *size* is the largest box: a smaller molecule gets a smaller picture, drawn at
        the normal bond length so it is always legible."""
        table = self.table
        if column not in table or table.kind(column) != STRUCTURE or oid not in table.oids:
            return None
        window = self._window
        dark = window.palette().base().color().lightness() < 128
        slot = int(table.slots_of([oid])[0])
        structures = table.column(column)
        if fit:
            from chemsuite.core.depict import fitted_size

            mol = structures.obj(slot)
            if mol is None:
                return None
            size = QSize(*fitted_size(mol, size.width(), size.height()))
        return window._images.image(structures, slot, size, window.devicePixelRatioF(), dark)

    def highlight_atoms(self, column: str, source: str | None) -> bool:
        """Mark the atoms *source*'s values name (``C7``, or ``C7 0.81, N3 0.05``) in the
        drawings of structure *column*; None stops.

        Display only, saved with the window's layout: the structures are untouched, and the
        drawings follow *source* if it is written again. Returns False when either column is
        not there, or *column* is not a structure column.
        """
        table = self.table
        if column not in table or table.kind(column) != STRUCTURE:
            return False
        if source is not None and source not in table:
            return False
        set_source(self._window.view, column, source)
        return True

    def add_compound(self, text: str) -> int | None:
        """Add a structure (SMILES, molfile, InChI) as a new, selected row, one undo step.

        It goes in the first structure column (a new "Structure" column if there is none).
        Returns the new row's oid, or None when *text* is blank.
        """
        return self._window.append_compound(text)

    def open_table(
        self,
        table: Table,
        message: str = "",
        *,
        parts: Mapping[str, Any] | None = None,
        tools: Sequence[str] = (),
    ) -> Any:
        """Show *table* (e.g. an enumerated library) in a new, unsaved document window.

        *parts* seeds the new document's parts (key -> what :meth:`document_part`'s ``make``
        is handed), so settings travel with the results and are saved with them. *tools*
        are tool ids opened in the new window (a panel to review the results)."""
        window = self._window.open_table(table, message, dict(parts) if parts else None)
        for tool_id in tools:
            window.open_tool(tool_id)
        return window

    def pair_scatter(self) -> PairScatter:
        """A scatter plot of compound pairs (a SAS map), for a panel to place."""
        from ..plots.pair_scatter import PairScatter

        return PairScatter()

    def open_tool(self, tool_id: str) -> Any:
        """Open another tool (e.g. a scatter plot from a correlation) and return what it opened."""
        return self._window.open_tool(tool_id)

    def show_message(self, text: str, ms: int = RESULT_MS) -> None:
        """Say *text* in the status bar of the tool's application; from a job's *on_done*, it is
        also the job's result in the Log."""
        self.jobs.message(text, ms)
        if self._finishing is not None:
            self._finishing.set_summary(text)

    def tell_table(self, text: str, ms: int = RESULT_MS) -> None:
        """Say *text* in the table window's status bar: for a tool of another application that
        changed the table (rows added from the Protein Viewer)."""
        self._window.show_message(text, ms)


def load_tools(modules: Sequence[str]) -> list[Tool]:
    """Import each module and collect its ``TOOL`` (a module may also define ``TOOLS``)."""
    tools: list[Tool] = []
    for name in modules:
        module = importlib.import_module(name)
        tools.extend(getattr(module, "TOOLS", ()))
        if hasattr(module, "TOOL"):
            tools.append(module.TOOL)
    return tools
