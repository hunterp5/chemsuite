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
"""Data ▸ Table ▸ Operations ▸ Split Column and Join Columns: opened over a document's window, and
declared as tools so that a macro can record and run them. The window places their menu entries."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, TypeVar

from chemsuite.core.wording import plural

from ..grid.split_join import JoinColumnsDialog, SplitColumnDialog
from .tool_api import Tool, ToolContext, shown

if TYPE_CHECKING:
    from .main_window import MainWindow

D = TypeVar("D", SplitColumnDialog, JoinColumnsDialog)


def _split(ctx: ToolContext) -> SplitColumnDialog:
    return SplitColumnDialog(ctx.table, ctx.selection, ctx.current_column(), ctx.parent)


def _join(ctx: ToolContext) -> JoinColumnsDialog:
    return JoinColumnsDialog(ctx.table, ctx.selection, [], ctx.parent)


SPLIT = Tool("split_column", "Split Column…", (), open=shown(_split), dialog=_split)
JOIN = Tool("join_columns", "Join Columns…", (), open=shown(_join), dialog=_join)
COLUMN_TOOLS = (SPLIT, JOIN)


def split_column(window: MainWindow, name: str | None = None) -> SplitColumnDialog | None:
    if not window.workspace.table.column_names:
        window.show_message("The table has no columns", 4000)
        return None
    dialog = _split(ToolContext(window))
    if name is not None:
        dialog.column.setCurrentText(name)
        dialog.update_preview()
    dialog.accepted.connect(
        lambda: window.show_message(f"Added {plural(len(dialog.result_names), 'column')}", 4000)
    )
    return _opened(window, SPLIT, dialog)


def join_columns(
    window: MainWindow, names: Sequence[str] | None = None
) -> JoinColumnsDialog | None:
    if len(window.workspace.table.column_names) < 2:
        window.show_message("Joining needs at least two columns", 4000)
        return None
    if not names or len(names) < 2:
        names = window.view.selected_column_names() or names
    dialog = _join(ToolContext(window))
    dialog.set_columns(list(names or []))
    dialog.accepted.connect(lambda: window.show_message(f"Added column {dialog.result_name}", 4000))
    return _opened(window, JOIN, dialog)


def _opened(window: MainWindow, tool: Tool, dialog: D) -> D:
    window.macros.watch(tool, dialog)
    dialog.finished.connect(lambda _r: dialog.deleteLater())
    dialog.open()
    return dialog
