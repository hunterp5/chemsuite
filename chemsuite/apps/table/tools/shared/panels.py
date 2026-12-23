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
"""The stand-in for an analysis panel reopened with its document while the analysis reruns."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QVBoxLayout

from chemsuite.apps.table.document.tool_api import ToolPanel


class RerunPanel(ToolPanel):
    """Stands in for an analysis panel reopened with its document while the analysis reruns,
    then holds the result. The dock is in place at once, so the saved arrangement applies."""

    def __init__(self, tool_id: str, title: str, state: dict) -> None:
        super().__init__()
        self.tool_id = tool_id
        self._title = title
        self._state = state
        self.panel: ToolPanel | None = None
        self.job = None
        self.waiting = QLabel("Recalculating…")
        self.waiting.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.waiting.setEnabled(False)
        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.addWidget(self.waiting)

    def title(self) -> str:
        return self.panel.title() if self.panel is not None else self._title

    def fill(self, panel: ToolPanel) -> None:
        self.panel = panel
        self.job = None
        self.waiting.hide()
        self._layout.addWidget(panel)
        panel.titleChanged.connect(self.titleChanged)
        self.titleChanged.emit(panel.title())

    def state(self) -> dict:
        return self.panel.state() if self.panel is not None else self._state

    def close_panel(self) -> None:
        if self.job is not None and self.job.running:
            self.job.cancel()
        if self.panel is not None:
            self.panel.close_panel()
