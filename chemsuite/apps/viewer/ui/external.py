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
"""The viewer's External page in Settings.

OpenMM is tested by a worker in its own interpreter; gnina by starting the configured binary and
asking its version, which is the only test worth making — a path alone does not say whether it
starts, since a conda-linked build needs its libraries folder too (``docs/dock/g0-review.md``).

xtb's row is shared with the table, which measures strain with the same binary
(:mod:`chemsuite.ui.shell.settings_xtb`).
"""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import QPushButton

from chemsuite.apps.viewer.dock.gnina_config import TOOLS as GNINA_TOOLS
from chemsuite.apps.viewer.simulate.config import TOOLS as SIMULATE_TOOLS
from chemsuite.ui.shell.settings_xtb import XTB_TOOL, XtbRow


class ViewerTools(XtbRow):
    def button(self, tool_id: str) -> QPushButton | None:
        return self.make_xtb_button() if tool_id == XTB_TOOL else None

    def probe(self, tool_id: str) -> tuple[bool, str]:
        if tool_id in SIMULATE_TOOLS:
            return self._test_openmm(tool_id)
        if tool_id in GNINA_TOOLS:
            return self._test_gnina()
        if tool_id == XTB_TOOL:
            return self.test_xtb()
        return super().probe(tool_id)

    def _test_gnina(self) -> tuple[bool, str]:
        """Start the configured gnina and report what it says it is. Both rows run this: the
        libraries folder is only ever right or wrong by whether the binary starts with it."""
        from chemsuite.apps.viewer.dock import gnina, gnina_config

        texts = {tool_id: self.edits[tool_id].text() for tool_id in self.edits}
        found = gnina_config.program(
            self.dialog.user,
            texts.get(gnina_config.BINARY_TOOL, ""),
            texts.get(gnina_config.LIBRARIES_TOOL, ""),
            texts.get(gnina_config.WSL_EXE_TOOL, ""),
        )
        if found is None:
            return False, "Not set."
        guard = QGuiApplication.setOverrideCursor, QGuiApplication.restoreOverrideCursor
        guard[0](Qt.CursorShape.WaitCursor)  # WSL may have to start: a few seconds
        try:
            said = gnina.version(found)
        except gnina.GninaError as err:
            return False, str(err)
        finally:
            guard[1]()
        return (True, f"gnina {said}") if said else (False, "It started but gave no version.")

    def _test_openmm(self, tool_id: str) -> tuple[bool, str]:
        """Test the OpenMM environment itself: a worker reports the versions and the platforms
        a context can be made on."""
        from chemsuite.apps.viewer.simulate.config import (
            WSL_EXE_TOOL,
            WSL_TOOL,
            Interpreter,
            wsl_launcher,
        )
        from chemsuite.apps.viewer.simulate.runner import probe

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
