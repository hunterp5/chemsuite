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
"""Changing a step's settings in its tool's own dialog, whatever table is open.

A step may use columns the open table does not have (another file's, or an earlier step's), so
the dialog is built on a stand-in: one blank, selected row with the step's columns and the open
table's. Nothing is calculated; OK gives the settings back.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import replace
from typing import TYPE_CHECKING

from chemsuite.apps.table.macros.columns import renamed_outputs
from chemsuite.apps.table.macros.model import Step
from chemsuite.apps.table.model.lists import RowLists
from chemsuite.apps.table.model.selection import Selection
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import blank_column
from chemsuite.ui.widgets.dialogs import Captured, ToolDialog, Unfit

from ..tool_api import Tool, ToolContext

if TYPE_CHECKING:
    from ..main_window import MainWindow


class StandInContext(ToolContext):
    """A tool's context on a table of one blank row with *columns* (name to kind)."""

    def __init__(self, window: MainWindow, columns: Mapping[str, str]) -> None:
        super().__init__(window)
        self._table = Table.from_columns({n: blank_column(k, 1) for n, k in columns.items()})
        self._selection = Selection(self._table)
        self._selection.set(self._table.oids.tolist(), "macro")
        self._lists = RowLists(self._table)

    @property
    def table(self) -> Table:
        return self._table

    @property
    def selection(self) -> Selection:
        return self._selection

    @property
    def lists(self) -> RowLists:
        return self._lists

    def current_column(self) -> str | None:
        return None

    def current_oid(self) -> int | None:
        return None


def edit_step(
    window: MainWindow,
    tool: Tool,
    step: Step,
    save: Callable[[Step], object],
    others: Mapping[str, str] | None = None,
) -> ToolDialog:
    """The dialog of *step*'s *tool*, not yet shown, with the step's settings; *save* gets the
    changed step. *others* are more columns to offer (name to kind), as other steps use them.
    Raises :class:`Unfit` when the settings no longer fit the tool."""
    if tool.dialog is None:
        raise Unfit("This step has no settings to change.")
    table = window.workspace.table
    here = {name: table.kind(name) for name in table.column_names}
    columns = here | dict(others or {}) | dict(step.inputs)
    dialog = tool.dialog(StandInContext(window, columns))

    def saved(found: Captured) -> None:
        inputs = {name: columns[name] for name in found.columns}
        own = {k: v for k, v in found.settings.items() if not dialog.recorded[k].columns(v)}
        called = renamed_outputs(step, own)
        save(replace(step, settings=found.settings, inputs=inputs, called=called))

    try:
        dialog.apply_capture(step.settings)
    except Unfit:
        dialog.done(0)
        dialog.deleteLater()
        raise
    dialog.edit_step(saved)
    return dialog


__all__ = ["StandInContext", "edit_step"]
