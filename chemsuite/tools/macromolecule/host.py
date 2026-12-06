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
"""What the workbench's commands ask of whatever runs them: a table document, or the standalone
Macromolecule Viewer.

Opening, fetching, preparing, minimizing, aligning, superposing and the pharmacophores work on
structures (assets) and the protein workspace, never on rows, so they are written against
:class:`WorkbenchHost`. In a table document it is :class:`~.document_host.DocumentHost` over the
document's ``ToolContext``; on its own, the viewer application's host. The few things that also
touch rows (deleting a protein's ligand rows, moving them when their protein is superposed, a
pose row's SMILES) read :attr:`WorkbenchHost.ctx`, which is None on its own.

This module never imports the table window or the table: the standalone viewer imports it.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, Protocol

if TYPE_CHECKING:
    from PySide6.QtWidgets import QDialog, QDockWidget, QWidget

    from chemsuite.app.document.tools import ToolContext
    from chemsuite.app.shell.jobs import Job
    from chemsuite.core.assets import AssetHost
    from chemsuite.core.history import Op
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel
    from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

#: how long a message stays in the status bar
MESSAGE_MS = 8000


class WorkbenchHost(Protocol):
    """The services a workbench command uses; named as :class:`ToolContext` names them."""

    #: the table document's tool context, or None when the viewer runs on its own
    ctx: ToolContext | None

    @property
    def store(self) -> AssetHost:
        """The structures and their undo stack (the table's, in a table document)."""
        ...

    @property
    def parent(self) -> QWidget:
        """The window dialogs open over when the viewer is not open."""
        ...

    def workspace(self) -> MacromoleculeWorkspace:
        """The protein workspace: the session, reports, poses, alignments, pharmacophores."""
        ...

    def viewer(self) -> MacromoleculePanel:
        """The viewer, opened or brought forward."""
        ...

    def shown_viewer(self) -> MacromoleculePanel | None:
        """The viewer when it is open, without bringing its window forward."""
        ...

    def run(
        self,
        label: str,
        work: Callable[[Job], Any],
        on_done: Callable[[Any], None],
        *,
        lane: str = ...,
        keep_partial: bool = False,
        background: bool = False,
        counted: bool | None = None,
    ) -> Job:
        """Run *work* as a job (the queue lane unless *lane* says otherwise)."""
        ...

    def edit(self, label: str, ops: Sequence[Op]) -> None:
        """Change the structures with *ops*, one undo step."""
        ...

    def cache_folder(self, name: str) -> Path:
        """A folder for downloads kept between sessions, such as ``ccd``."""
        ...

    def network_allowed(self) -> bool:
        """False when IT policy turns downloads off."""
        ...

    def add_panel(
        self, widget: QWidget, title: str, *, beside: QWidget | None = None
    ) -> QDockWidget:
        """Dock *widget* (a ``ToolPanel``) beside *beside*'s window."""
        ...

    def find_panel(self, tool_id: str) -> QWidget | None:
        """The open panel of *tool_id*, brought forward, if there is one."""
        ...

    def tool_options(self, key: str) -> dict:
        """The values the dialog *key* was last run with."""
        ...

    def set_tool_options(self, key: str, values: dict) -> None:
        """Remember *values* as the dialog *key*'s."""
        ...

    def show_dialog(self, dialog: QDialog) -> QDialog:
        """Show a tool's dialog without blocking the window."""
        ...

    def show_message(self, text: str, ms: int = MESSAGE_MS) -> None:
        """Say *text* in the status bar."""
        ...
