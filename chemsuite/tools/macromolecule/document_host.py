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
"""The workbench's host in a table document: the document's ``ToolContext``, its table holding
the structures and its protein workspace a document part (see :mod:`.host`)."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

from chemsuite.app.document.tools import RESULT_MS, ToolContext
from chemsuite.app.shell.jobs import QUEUE
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

from .follow import TableRow

if TYPE_CHECKING:
    from PySide6.QtWidgets import QDialog, QDockWidget, QWidget

    from chemsuite.app.shell.jobs import Job
    from chemsuite.core.history import Op
    from chemsuite.core.table import Table
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

#: the document part holding the protein workspace
WORKSPACE_KEY = "protein_workspace"  # a saved name: kept, so every document opens


def macromolecule_workspace(ctx: ToolContext) -> MacromoleculeWorkspace:
    """The document's protein workspace (made, from what the document saved, when first
    asked for)."""
    rows = TableRow(ctx)

    def make(saved) -> MacromoleculeWorkspace:
        return MacromoleculeWorkspace(
            ctx.table, saved, relabel=rows.relabel, count_named=rows.naming
        )

    return ctx.document_part(WORKSPACE_KEY, make)


class DocumentHost:
    """:class:`~.host.WorkbenchHost` over a table document's tool context."""

    def __init__(self, ctx: ToolContext) -> None:
        self.ctx: ToolContext | None = ctx
        self._ctx = ctx

    @property
    def store(self) -> Table:
        return self._ctx.table

    @property
    def parent(self) -> QWidget:
        return self._ctx.parent

    def workspace(self) -> MacromoleculeWorkspace:
        return macromolecule_workspace(self._ctx)

    def viewer(self) -> MacromoleculePanel:
        from .tool import open_viewer

        return open_viewer(self._ctx)

    def shown_viewer(self) -> MacromoleculePanel | None:
        """Found without ``find_panel``, which brings its window forward: choosing a row must
        not throw the viewer over whatever is in front."""
        from chemsuite.macromolecule.ui.panel import MacromoleculePanel

        for panel in self._ctx.parent.panels:
            if isinstance(panel, MacromoleculePanel):
                return panel
        return None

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
        return self._ctx.run(label, work, on_done, lane=lane, keep_partial=keep_partial,
                             background=background, counted=counted)  # fmt: skip

    def edit(self, label: str, ops: Sequence[Op]) -> None:
        self._ctx.edit(label, ops)

    def cache_folder(self, name: str) -> Path:
        return self._ctx.cache_folder(name)

    def network_allowed(self) -> bool:
        return self._ctx.network_allowed()

    def add_panel(
        self, widget: QWidget, title: str, *, beside: QWidget | None = None
    ) -> QDockWidget:
        return self._ctx.add_panel(widget, title, beside=beside)

    def find_panel(self, tool_id: str) -> QWidget | None:
        return self._ctx.find_panel(tool_id)

    def tool_options(self, key: str) -> dict:
        return self._ctx.tool_options(key)

    def set_tool_options(self, key: str, values: dict) -> None:
        self._ctx.set_tool_options(key, values)

    def show_dialog(self, dialog: QDialog) -> QDialog:
        return self._ctx.show_dialog(dialog)

    def show_message(self, text: str, ms: int = RESULT_MS) -> None:
        self._ctx.show_message(text, ms)
