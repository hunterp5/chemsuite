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

"""The viewer hosting itself: its commands' context in a program of its own."""

from __future__ import annotations

import logging
from collections.abc import Callable, Sequence
from concurrent.futures import Executor
from pathlib import Path
from typing import TYPE_CHECKING, Any

from chemsuite.apps.viewer.ui.program import RESULT_MS, ProgramWindow, ViewerProgram
from chemsuite.apps.viewer.workspace.document import ViewerDocument
from chemsuite.apps.viewer.workspace.workspace import MacromoleculeWorkspace
from chemsuite.bridge.front import let_come_forward
from chemsuite.bridge.protocols import RowChange
from chemsuite.core.assets import AssetHost
from chemsuite.core.download import network_allowed
from chemsuite.core.history import Op
from chemsuite.ui.shell.jobs import QUEUE, Job
from chemsuite.ui.widgets.dialogs import ask

from .attached import NO_TABLE, AttachedTable
from .context import ViewerContext
from .follow import TableRow

if TYPE_CHECKING:
    from PySide6.QtWidgets import QDialog, QMenuBar, QStatusBar, QWidget

    from chemsuite.ui.shell.jobs import JobRunner

log = logging.getLogger(__name__)


class ViewerHost(ViewerContext):
    """One viewer: its document, its window and its jobs, with a table beside it or without."""

    def __init__(self, runner: JobRunner) -> None:
        self._table = AttachedTable()
        rows = TableRow(self._table)
        self._document = ViewerDocument(relabel=rows.relabel, count_named=rows.naming)
        self.program = ViewerProgram(runner, current=lambda: self._document.generation,
                                     name=lambda: self._document.name)  # fmt: skip
        self._document.workspace.layout_source = self.program.panel_states
        #: called once the window may close
        #: starts the table's program and is told whom to tell why it did not (``door.Door``)
        self.start_table: Callable[[Callable[[str], None]], None] | None = None
        self._for_table: list[Callable[[], object]] = []  # what waits for a table
        self._used = False  # nothing was opened in the window yet: a session may place it
        self.on_close: list[Callable[[], None]] = []

    def open(self) -> ProgramWindow:
        """The viewer's window, opened if it is not."""
        from .window import open_viewer

        open_viewer(self)
        window = self.program.window
        assert window is not None
        window.may_close = self._may_close
        return window

    def _may_close(self) -> bool:
        from .session_files import may_leave

        if not may_leave(self):
            return False
        self.program.close_dialogs()
        for job in self.jobs.runner.active_jobs:
            job.cancel()
        for end in self.on_close:
            end()
        self._table.detach()
        self._document.workspace.layout_source = None
        self._document.close()
        return True

    # -- the document -------------------------------------------------------------------------
    @property
    def document(self) -> ViewerDocument:
        return self._document

    @property
    def store(self) -> AssetHost:
        return self._document.store

    @property
    def workspace(self) -> MacromoleculeWorkspace:
        return self._document.workspace

    @property
    def bridge(self) -> AttachedTable:
        return self._table

    def edit(self, label: str, ops: Sequence[Op], *, rows: RowChange | None = None) -> None:
        self._used = True
        self.store.edit(label, ops)
        if rows is not None:
            self._table.change(label, rows)

    def same_document(self, other: ViewerContext) -> bool:
        return other is self

    # -- the table it needs -------------------------------------------------------------------
    def with_table(self, run: Callable[[], object]) -> None:
        if self._table.table is not None:
            let_come_forward()  # it may show its window, or open one
            run()
            return
        self._for_table.append(run)
        if len(self._for_table) > 1:  # asked already, and it is on its way
            return
        if self.start_table is None or not ask.confirm(
            self.program.front(), "No Table Open", "Start the table?", "Start",
            detail="This needs a table, and none is open beside the viewer.",
        ):  # fmt: skip
            self._no_table(NO_TABLE)
            return
        if self._table.table is None:  # (one may have come while the question was open)
            self.show_message("Starting the table…")
            self.start_table(self._no_table)

    def _no_table(self, why: str) -> None:
        self._for_table.clear()
        self.jobs.message(why, RESULT_MS)  # not the result of the job whose tables these were

    def table_came(self) -> None:
        """A table is beside the viewer now: do what waited for it."""
        waiting, self._for_table = self._for_table, []
        for run in waiting:
            run()

    def restore_window(self) -> None:
        """Close the panes, then open those the session was saved with, where they were."""
        from .panes import restore

        fresh, self._used = not self._used, True
        self.program.restore_panels(
            self.workspace.layout,
            lambda tool_id, state: restore(self, tool_id, state),
            move=fresh,
        )

    # -- work ---------------------------------------------------------------------------------
    @property
    def jobs(self) -> Any:
        return self.program.jobs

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
        return self.program.run(label, work, on_done, lane=lane, keep_partial=keep_partial,
                                background=background, counted=counted)  # fmt: skip

    def workers_for(self, rows: int, min_rows: int) -> Executor | None:
        return self.jobs.runner.process_pool() if rows >= min_rows else None

    def show_message(self, text: str) -> None:
        self.program.show_message(text)

    # -- files, downloads and remembered settings ---------------------------------------------
    def cache_folder(self, name: str) -> Path:
        return self.program.cache_folder(name)

    def network_allowed(self) -> bool:
        return network_allowed()

    def remember_files(self, paths: Sequence[str | Path]) -> None:
        self.program.remember_files(paths)

    def tool_options(self, key: str) -> dict:
        return self.program.options(key)

    def set_tool_options(self, key: str, values: dict) -> None:
        self.program.set_options(key, values)

    # -- showing ------------------------------------------------------------------------------
    @property
    def home_window(self) -> QWidget:
        return self.program.anchor

    def show_dialog(self, dialog: QDialog) -> QDialog:
        return self.program.show_dialog(dialog)

    def find_panel(self, tool_id: str, *, front: bool = True) -> QWidget | None:
        return self.program.find_panel(tool_id, front=front)

    def add_panel(self, widget: QWidget, title: str, *, beside: QWidget | None = None) -> Any:
        return self.program.add_panel(widget, title)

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
    ) -> Any:
        return self.program.add_window(widget, title, menu_bar=menu_bar, on_close=on_close,
                                       status=status, name=name or (lambda: self._document.name),
                                       modified=modified)  # fmt: skip
