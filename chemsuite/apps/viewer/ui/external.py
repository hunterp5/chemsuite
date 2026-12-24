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

xtb is the same, with one thing more: **Test says which build it found, and warns when that build
is one chemsuite has measured and found broken** (``docs/qm/x0-review.md``). It is named rather
than refused — chemsuite does not turn down a third-party build on one platform's evidence, and
Download… fetches the build the review measured for anyone who has none.
"""

from __future__ import annotations

from pathlib import Path

import shiboken6
from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import QPushButton

from chemsuite.apps.viewer.dock.gnina_config import TOOLS as GNINA_TOOLS
from chemsuite.apps.viewer.qm.program import TOOL_ID as XTB_TOOL
from chemsuite.apps.viewer.simulate.config import TOOLS as SIMULATE_TOOLS
from chemsuite.ui.shell.settings_hub import cache_folder, settings_hub
from chemsuite.ui.shell.settings_tools import LOCKED_TIP, NETWORK_OFF_TIP, ToolsPage
from chemsuite.ui.widgets.dialogs import ask

#: the xtb download that is running, so a second press of Download… cannot start another
_xtb_download = None


class ViewerTools(ToolsPage):
    def button(self, tool_id: str) -> QPushButton | None:
        return self._xtb_button() if tool_id == XTB_TOOL else None

    def probe(self, tool_id: str) -> tuple[bool, str]:
        if tool_id in SIMULATE_TOOLS:
            return self._test_openmm(tool_id)
        if tool_id in GNINA_TOOLS:
            return self._test_gnina()
        if tool_id == XTB_TOOL:
            return self._test_xtb()
        return super().probe(tool_id)

    # -- xtb ---------------------------------------------------------------------------------
    def _test_xtb(self) -> tuple[bool, str]:
        """Start the configured xtb and report the build it is."""
        from chemsuite.apps.viewer.qm import config, run
        from chemsuite.apps.viewer.qm.errors import NotInstalled, QmError

        try:
            program = config.program(
                settings_hub().settings, self._xtb_folder(), self.edits[XTB_TOOL].text()
            )
        except NotInstalled as absent:
            return False, str(absent)
        guard = QGuiApplication.setOverrideCursor, QGuiApplication.restoreOverrideCursor
        guard[0](Qt.CursorShape.WaitCursor)
        try:
            said = run.version(program)
        except QmError as error:
            return False, str(error)
        finally:
            guard[1]()
        if not said:
            return False, "It started but gave no version."
        broken = run.known_broken(said)
        return True, f"xtb {said}" + (f" — {broken}" if broken else "")

    @staticmethod
    def _xtb_folder() -> Path:
        """Where a downloaded xtb is unpacked: the same folder the command uses
        (``commands.qm.strain.folder``)."""
        from chemsuite.apps.viewer.qm import install

        return cache_folder() / install.RELEASE

    def _xtb_button(self) -> QPushButton:
        from chemsuite.apps.viewer.qm import install

        self.xtb_button = QPushButton("Download…")
        self.xtb_button.setToolTip(
            f"Download xtb {install.VERSION} (LGPL-3.0-or-later), the build chemsuite measured, "
            "and use it."
        )
        self.xtb_button.clicked.connect(self.download_xtb)
        if self.dialog.hub.store.policy.get("network_allowed", True) is False:
            self.xtb_button.setEnabled(False)
            self.xtb_button.setToolTip(NETWORK_OFF_TIP)
        elif self.dialog.hub.locked(f"tool_paths.{XTB_TOOL}"):
            self.xtb_button.setEnabled(False)
            self.xtb_button.setToolTip(LOCKED_TIP)
        elif _xtb_download is not None:
            self.xtb_button.setEnabled(False)
        return self.xtb_button

    def download_xtb(self) -> None:
        """Ask, then fetch xtb into the cache and set its path.

        While no ``qm-xtb-1`` release has been cut the archive is unpinned, and
        :func:`~chemsuite.apps.viewer.qm.install.archive` refuses by name rather than fetching
        anything whose digest is not known. That refusal is what this reports.
        """
        from chemsuite.apps.viewer.qm import install
        from chemsuite.apps.viewer.qm.errors import NotInstalled, QmError

        result = self.results[XTB_TOOL]
        try:
            size = install.megabytes()
        except (NotInstalled, QmError) as absent:
            result.setText(f"✗ {absent}")
            result.show()
            return
        if not ask.confirm(
            self,
            "Download xtb",
            f"Download xtb {install.VERSION} ({size} MB)?",
            "Download",
            detail=f"To {self._xtb_folder()}",
        ):
            return
        self.start_xtb_download()

    def start_xtb_download(self):
        """Fetch xtb in the background; the path is set once it is unpacked."""
        global _xtb_download
        from chemsuite.apps.viewer.qm import install
        from chemsuite.ui.shell.jobs import CANCELED, FAILED, QUEUE

        jobs = self.dialog.jobs
        result = self.results[XTB_TOOL]
        if jobs is None:
            result.setText("✗ Open Settings from a document window to download.")
            result.show()
            return None
        folder = self._xtb_folder()

        def work(job) -> Path:
            return install.download(folder, cancel=job.cancel_token, progress=job.report)

        def done(binary: Path) -> None:
            def store(settings) -> None:
                settings.tool_paths[XTB_TOOL] = str(binary)

            settings_hub().update(store)
            job.set_summary(f"xtb {install.VERSION} downloaded")
            if shiboken6.isValid(self) and self.dialog.isVisible():
                self.edits[XTB_TOOL].setText(str(binary))
                result.setText(f"✓ Downloaded; xtb {install.VERSION} at {binary}")
                result.show()
            jobs.message(f"xtb downloaded to {folder}", 8000)

        def ended() -> None:
            global _xtb_download
            _xtb_download = None
            if not shiboken6.isValid(self):
                return
            self.xtb_button.setEnabled(True)
            if job.state == FAILED:
                last = (job.error_text or "").strip().splitlines()[-1:] or ["Download failed."]
                result.setText("✗ " + (last[0].partition(": ")[2] or last[0]))
            elif job.state == CANCELED:
                result.setText("✗ Canceled; Download again resumes where it stopped.")

        job = jobs.run(f"Downloading xtb {install.VERSION}…", work, done, lane=QUEUE)
        _xtb_download = job
        job.done.connect(ended)
        self.xtb_button.setEnabled(False)
        result.setText("Downloading…")
        result.show()
        return job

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
