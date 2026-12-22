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
"""The viewer's External page in Settings: OpenMM, tested by a worker in its own interpreter."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication

from chemsuite.app.shell.settings_tools import ToolsPage
from chemsuite.macromolecule.simulate.config import TOOLS as SIMULATE_TOOLS


class ViewerTools(ToolsPage):
    def probe(self, tool_id: str) -> tuple[bool, str]:
        if tool_id in SIMULATE_TOOLS:
            return self._test_openmm(tool_id)
        return super().probe(tool_id)

    def _test_openmm(self, tool_id: str) -> tuple[bool, str]:
        """Test the OpenMM environment itself: a worker reports the versions and the platforms
        a context can be made on."""
        from chemsuite.macromolecule.simulate.config import (
            WSL_EXE_TOOL,
            WSL_TOOL,
            Interpreter,
            wsl_launcher,
        )
        from chemsuite.macromolecule.simulate.runner import probe

        python = self.edits[tool_id].text().strip()
        if not python:
            return False, "Not set."
        wsl = tool_id == WSL_TOOL
        launcher = self.edits.get(WSL_EXE_TOOL)
        found = Interpreter(python, wsl=wsl, launcher=wsl_launcher(
            self.dialog.user, launcher.text() if launcher is not None else ""))  # fmt: skip
        guard = QGuiApplication.setOverrideCursor, QGuiApplication.restoreOverrideCursor
        guard[0](Qt.CursorShape.WaitCursor)  # OpenMM tries each platform: a few seconds
        try:
            return probe(found)
        finally:
            guard[1]()
