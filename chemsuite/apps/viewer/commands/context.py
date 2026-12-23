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
"""What the viewer's commands work through: its document, its jobs, its window and its panes.

The viewer's counterpart of the table's ``ToolContext``, and never the same thing: a command
here cannot reach the table except by :attr:`ViewerContext.bridge`. Whatever hosts the viewer
supplies one; today that is the table's document (:mod:`.table_host`).
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from concurrent.futures import Executor
from pathlib import Path
from typing import TYPE_CHECKING, Any, Protocol

from chemsuite.bridge.protocols import Bridge, RowChange
from chemsuite.core.assets import AssetHost
from chemsuite.core.history import Op
from chemsuite.ui.shell.jobs import QUEUE, Job

if TYPE_CHECKING:
    from PySide6.QtWidgets import QDialog, QMenuBar, QStatusBar, QWidget

    from chemsuite.apps.viewer.workspace.document import ViewerDocument
    from chemsuite.apps.viewer.workspace.workspace import MacromoleculeWorkspace


class ViewerContext(Protocol):
    # -- the document -------------------------------------------------------------------------
    @property
    def document(self) -> ViewerDocument:
        """The viewer's own document: its structures, workspace and session file."""
        ...

    @property
    def store(self) -> AssetHost:
        """The document's structures, and its undo steps."""
        ...

    @property
    def workspace(self) -> MacromoleculeWorkspace:
        """How they look and what was worked out about them, saved with the document."""
        ...

    @property
    def bridge(self) -> Bridge:
        """The table, as far as the viewer knows it."""
        ...

    def edit(self, label: str, ops: Sequence[Op], *, rows: RowChange | None = None) -> None:
        """Change the document as one undo step. The *rows* linked to what changed follow, as
        a step of the table's: each side undoes its own."""
        ...

    def with_table(self, run: Callable[[], object]) -> None:
        """Do *run*, which needs the table, now that there is one; with none open, offer to start
        it, and do *run* once it is there."""
        ...

    def restore_window(self) -> None:
        """Another session took this one's place: show the panes it was saved with."""
        ...

    def same_document(self, other: ViewerContext) -> bool:
        """Whether *other* works on the same document's window."""
        ...

    # -- work ---------------------------------------------------------------------------------
    @property
    def jobs(self) -> Any:
        """The viewer's own jobs (a ``JobHost``), for its window to show."""
        ...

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
        """Run *work* in the viewer's own queue; *on_done* runs on the GUI thread, unless the
        document has been replaced by another meanwhile. With
        *keep_partial* a cancelled job hands over what it finished; *background* work never
        holds up closing. *counted* says the progress counts molecules or rows (by default, as
        *keep_partial*)."""
        ...

    def workers_for(self, rows: int, min_rows: int) -> Executor | None:
        """The viewer's worker processes when *rows* is worth starting them for, else None."""
        ...

    def show_message(self, text: str) -> None:
        """Say *text* at the viewer's foot; from *on_done*, it is the job's result too."""
        ...

    # -- files, downloads and remembered settings ---------------------------------------------
    def cache_folder(self, name: str) -> Path: ...

    def network_allowed(self) -> bool: ...

    def remember_files(self, paths: Sequence[str | Path]) -> None:
        """Put files just opened or saved at the top of File ▸ Open Recent."""
        ...

    def tool_options(self, key: str) -> dict: ...

    def set_tool_options(self, key: str, values: dict) -> None: ...

    # -- showing ------------------------------------------------------------------------------
    @property
    def home_window(self) -> QWidget:
        """What a new viewer window is centered over, and dialogs too while none is open."""
        ...

    def show_dialog(self, dialog: QDialog) -> QDialog: ...

    def find_panel(self, tool_id: str, *, front: bool = True) -> QWidget | None:
        """The open viewer or pane of *tool_id*, brought to the front unless *front* is
        False."""
        ...

    def add_panel(self, widget: QWidget, title: str, *, beside: QWidget | None = None) -> Any: ...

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
    ) -> Any: ...
