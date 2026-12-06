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
"""The workbench's host in the standalone viewer: one window, its document and its jobs (see
:mod:`chemsuite.tools.macromolecule.host`). There is no table, so :attr:`StandaloneHost.ctx` is
None and the commands work on structures alone."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QWidget

from chemsuite.app.shell.jobs import QUEUE
from chemsuite.tools.macromolecule.common import TOOL_ID
from chemsuite.tools.macromolecule.host import MESSAGE_MS

if TYPE_CHECKING:
    from PySide6.QtWidgets import QDockWidget

    from chemsuite.app.shell.jobs import Job
    from chemsuite.core.assets import AssetStore
    from chemsuite.core.history import Op
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel
    from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

    from .window import ViewerWindow


class StandaloneHost:
    """:class:`~chemsuite.tools.macromolecule.host.WorkbenchHost` over one viewer window."""

    def __init__(self, window: ViewerWindow) -> None:
        self.ctx: None = None  # no table: the commands work on structures alone
        self.window = window
        self._dialogs: list[QDialog] = []

    @property
    def store(self) -> AssetStore:
        return self.window.document.store

    @property
    def parent(self) -> QWidget:
        return self.window

    def workspace(self) -> MacromoleculeWorkspace:
        return self.window.document.workspace

    def viewer(self) -> MacromoleculePanel:
        self.window.bring_forward()
        return self.window.panel

    def shown_viewer(self) -> MacromoleculePanel | None:
        return self.window.panel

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
        job = self.window.jobs.run(
            label,
            work,
            on_done,
            lane=lane,
            guard=True,
            keep_partial=keep_partial,
            counted=keep_partial if counted is None else counted,
        )
        job.background = background
        return job

    def edit(self, label: str, ops: Sequence[Op]) -> None:
        self.store.edit(label, ops)

    def cache_folder(self, name: str) -> Path:
        from chemsuite.app.shell.settings_hub import cache_folder

        return cache_folder() / name

    def network_allowed(self) -> bool:
        from chemsuite.core.download import network_allowed

        return network_allowed()

    def add_panel(
        self, widget: QWidget, title: str, *, beside: QWidget | None = None
    ) -> QDockWidget:
        """Every panel docks in the viewer's own window (there is no other)."""
        return self.window.add_panel(widget, title)

    def find_panel(self, tool_id: str) -> QWidget | None:
        if tool_id == TOOL_ID:
            self.window.bring_forward()
            return self.window.panel
        return self.window.find_panel(tool_id)

    def tool_options(self, key: str) -> dict:
        from chemsuite.app.shell.settings_hub import settings_hub

        return dict(settings_hub().user.tool_options.get(key, {}))

    def set_tool_options(self, key: str, values: dict) -> None:
        from chemsuite.app.shell.settings_hub import settings_hub

        def change(settings) -> None:
            settings.tool_options[key] = dict(values)

        settings_hub().update_quietly(change)

    def show_dialog(self, dialog: QDialog) -> QDialog:
        """Show a tool's dialog without blocking the window; it closes with the window."""
        dialog.setWindowModality(Qt.WindowModality.NonModal)
        dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, False)
        self._dialogs.append(dialog)
        dialog.finished.connect(
            lambda *_: self._dialogs.remove(dialog) if dialog in self._dialogs else None
        )
        dialog.show()
        dialog.raise_()
        dialog.activateWindow()
        return dialog

    def close_dialogs(self) -> None:
        import shiboken6

        for dialog in list(self._dialogs):
            if shiboken6.isValid(dialog):
                dialog.reject()
        self._dialogs.clear()

    def show_message(self, text: str, ms: int = MESSAGE_MS) -> None:
        self.window.statusBar().showMessage(text, ms)
