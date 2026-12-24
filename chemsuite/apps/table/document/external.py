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
"""The table's External page in Settings: AiZynthFinder and REINVENT, tested by asking them, and
the downloads of their data.

xtb's row is shared with the Protein Viewer, which measures strain with the same binary
(:mod:`chemsuite.ui.shell.settings_xtb`): one path, one download and one cache folder serve both.
"""

from __future__ import annotations

import os
from pathlib import Path

import shiboken6
from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import QFileDialog, QPushButton

from chemsuite.apps.table.generate.config import PRIORS_TOOL as GENERATE_PRIORS_TOOL
from chemsuite.apps.table.generate.config import TOOLS as GENERATE_TOOLS
from chemsuite.apps.table.retro.config import CONFIG_TOOL as RETRO_CONFIG_TOOL
from chemsuite.apps.table.retro.config import PYTHON_TOOL as RETRO_PYTHON_TOOL
from chemsuite.ui.shell import ask
from chemsuite.ui.shell.settings_hub import settings_hub
from chemsuite.ui.shell.settings_tools import LOCKED_TIP, NETWORK_OFF_TIP
from chemsuite.ui.shell.settings_xtb import XTB_TOOL, XtbRow

RETRO_TOOLS = frozenset({RETRO_PYTHON_TOOL, RETRO_CONFIG_TOOL})
#: the AiZynthFinder data download in progress, so a reopened Settings cannot start a second
_retro_download = None
#: the same, for REINVENT's priors
_priors_download = None


class TableTools(XtbRow):
    def button(self, tool_id: str) -> QPushButton | None:
        if tool_id == RETRO_CONFIG_TOOL:
            return self._download_button()
        if tool_id == GENERATE_PRIORS_TOOL:
            return self._priors_button()
        if tool_id == XTB_TOOL:
            return self.make_xtb_button()
        return None

    def probe(self, tool_id: str) -> tuple[bool, str]:
        if tool_id in RETRO_TOOLS:
            return self._test_retro(tool_id)
        if tool_id in GENERATE_TOOLS:
            return self._test_generate(tool_id)
        if tool_id == XTB_TOOL:
            return self.test_xtb()
        return super().probe(tool_id)

    def _test_retro(self, tool_id: str) -> tuple[bool, str]:
        """Test AiZynthFinder itself: the interpreter must have it, the config must be local.

        A plain ``--version`` would only prove the interpreter runs, so the worker is asked
        for AiZynthFinder's version instead; testing the config checks it alongside.
        """
        from chemsuite.apps.table.retro.runner import probe

        python = self.edits[RETRO_PYTHON_TOOL].text().strip()
        config = self.edits[RETRO_CONFIG_TOOL].text().strip()
        if tool_id == RETRO_CONFIG_TOOL and not config:
            return False, "Not found."
        if not python:
            return False, "Set the AiZynthFinder Python interpreter as well."
        guard = QGuiApplication.setOverrideCursor, QGuiApplication.restoreOverrideCursor
        guard[0](Qt.CursorShape.WaitCursor)  # importing AiZynthFinder takes a few seconds
        try:
            return probe(python, config if tool_id == RETRO_CONFIG_TOOL and config else None)
        finally:
            guard[1]()

    def _test_generate(self, tool_id: str) -> tuple[bool, str]:
        """Test the REINVENT environment itself: a worker reports REINVENT's own version.

        ``et.test_tool`` cannot do it for the WSL entry, whose Linux path does not exist on
        Windows, and a native ``--version`` would only prove the interpreter runs.
        """
        from chemsuite.apps.table.generate.config import (
            WSL_EXE_TOOL,
            WSL_TOOL,
            Interpreter,
            wsl_launcher,
        )
        from chemsuite.apps.table.generate.runner import probe

        python = self.edits[tool_id].text().strip()
        if not python:
            return False, "Not set."
        launcher = self.edits.get(WSL_EXE_TOOL)
        found = Interpreter(python, wsl=tool_id == WSL_TOOL, launcher=wsl_launcher(
            self.dialog.user, launcher.text() if launcher is not None else ""))  # fmt: skip
        guard = QGuiApplication.setOverrideCursor, QGuiApplication.restoreOverrideCursor
        guard[0](Qt.CursorShape.WaitCursor)  # importing torch takes a few seconds
        try:
            return probe(found)
        finally:
            guard[1]()

    # -- REINVENT's prior models -----------------------------------------------------------------
    def _priors_button(self) -> QPushButton:
        from chemsuite.apps.table.generate.download import approx_megabytes

        self.priors_button = QPushButton("Download…")
        self.priors_button.setToolTip(
            f"Download REINVENT's prior models (about {approx_megabytes()} MB) from Zenodo "
            "into a folder, and use that folder."
        )
        self.priors_button.clicked.connect(self.download_priors)
        if self.dialog.hub.store.policy.get("network_allowed", True) is False:
            self.priors_button.setEnabled(False)
            self.priors_button.setToolTip(NETWORK_OFF_TIP)
        elif self.dialog.hub.locked(f"tool_paths.{GENERATE_PRIORS_TOOL}"):
            self.priors_button.setEnabled(False)
            self.priors_button.setToolTip(LOCKED_TIP)
        elif _priors_download is not None:
            self.priors_button.setEnabled(False)
        return self.priors_button

    def download_priors(self) -> None:
        from chemsuite.apps.table.generate.download import approx_megabytes
        from chemsuite.apps.table.generate.priors import missing

        current = self.edits[GENERATE_PRIORS_TOOL].text().strip()
        start = str(Path(current).expanduser()) if current else os.path.expanduser("~")
        folder = QFileDialog.getExistingDirectory(self, "Download REINVENT Priors To", start)
        if not folder:
            return
        if missing(Path(folder)) and not ask.confirm(
            self,
            "Download REINVENT Priors",
            f"Download about {approx_megabytes()} MB of prior models?",
            "Download",
            detail=f"To {folder}",
        ):
            return
        self.start_priors_download(Path(folder))

    def start_priors_download(self, folder: Path):
        """Fetch the priors in the background; the folder is set once they are all there."""
        global _priors_download
        from chemsuite.apps.table.generate.download import download_priors
        from chemsuite.ui.shell.jobs import CANCELED, FAILED, QUEUE

        jobs = self.dialog.jobs
        result = self.results[GENERATE_PRIORS_TOOL]
        if jobs is None:
            result.setText("✗ Open Settings from a document window to download.")
            result.show()
            return None

        def work(job):
            return download_priors(folder, cancel=job.cancel_token, progress=job.report)

        def done(fetched) -> None:
            def store(settings) -> None:
                settings.tool_paths[GENERATE_PRIORS_TOOL] = str(folder)

            settings_hub().update(store)
            job.set_summary(f"Fetched {len(fetched)} prior models")
            if shiboken6.isValid(self) and self.dialog.isVisible():
                self.edits[GENERATE_PRIORS_TOOL].setText(str(folder))
                result.setText(f"✓ Downloaded; priors folder {folder}")
                result.show()
            jobs.message(f"REINVENT priors downloaded to {folder}", 8000)

        def ended() -> None:
            global _priors_download
            _priors_download = None
            if not shiboken6.isValid(self):
                return
            self.priors_button.setEnabled(True)
            if job.state == FAILED:
                last = (job.error_text or "").strip().splitlines()[-1:] or ["Download failed."]
                result.setText("✗ " + (last[0].partition(": ")[2] or last[0]))
            elif job.state == CANCELED:
                result.setText("✗ Canceled; Download again resumes where it stopped.")

        job = jobs.run("Downloading REINVENT priors…", work, done, lane=QUEUE)
        _priors_download = job
        job.done.connect(ended)
        self.priors_button.setEnabled(False)
        result.setText("Downloading…")
        result.show()
        return job

    # -- AiZynthFinder's public data -------------------------------------------------------------
    def _download_button(self) -> QPushButton:
        self.download_button = QPushButton("Download…")
        self.download_button.setToolTip(
            "Download AiZynthFinder's public USPTO policies and ZINC stock (about 1.5 GB) "
            "into a folder, and use the config.yml written beside them."
        )
        self.download_button.clicked.connect(self.download)
        if self.dialog.hub.store.policy.get("network_allowed", True) is False:
            self.download_button.setEnabled(False)
            self.download_button.setToolTip(NETWORK_OFF_TIP)
        elif self.dialog.hub.locked(f"tool_paths.{RETRO_CONFIG_TOOL}"):
            self.download_button.setEnabled(False)
            self.download_button.setToolTip(LOCKED_TIP)
        elif _retro_download is not None:
            self.download_button.setEnabled(False)
        return self.download_button

    def download(self) -> None:
        current = self.edits[RETRO_CONFIG_TOOL].text().strip()
        start = str(Path(current).expanduser().parent) if current else os.path.expanduser("~")
        folder = QFileDialog.getExistingDirectory(self, "Download AiZynthFinder Data To", start)
        if not folder:
            return
        from chemsuite.apps.table.retro.download import missing

        if missing(Path(folder)) and not ask.confirm(
            self,
            "Download AiZynthFinder Data",
            "Download about 1.5 GB of models and stock?",
            "Download",
            detail=f"To {folder}",
        ):
            return
        self.start_download(Path(folder))

    def start_download(self, folder: Path):
        """Fetch the data in the background; the config path is set when it is written."""
        global _retro_download
        from chemsuite.apps.table.retro.download import download_public_data
        from chemsuite.ui.shell.jobs import CANCELED, FAILED, QUEUE

        jobs = self.dialog.jobs
        result = self.results[RETRO_CONFIG_TOOL]
        if jobs is None:
            result.setText("✗ Open Settings from a document window to download.")
            result.show()
            return None

        def work(job):
            return download_public_data(folder, cancel=job.cancel_token, progress=job.report)

        def done(path: Path) -> None:
            def store(settings) -> None:
                settings.tool_paths[RETRO_CONFIG_TOOL] = str(path)

            settings_hub().update(store)
            job.set_summary(f"Wrote {path}")
            if shiboken6.isValid(self) and self.dialog.isVisible():
                self.edits[RETRO_CONFIG_TOOL].setText(str(path))
                result.setText(f"✓ Downloaded; config {path}")
                result.show()
            jobs.message(f"AiZynthFinder data downloaded; config set to {path}", 8000)

        def ended() -> None:
            global _retro_download
            _retro_download = None
            if not shiboken6.isValid(self):
                return
            self.download_button.setEnabled(True)
            if job.state == FAILED:
                last = (job.error_text or "").strip().splitlines()[-1:] or ["Download failed."]
                result.setText("✗ " + (last[0].partition(": ")[2] or last[0]))
            elif job.state == CANCELED:
                result.setText("✗ Canceled; Download again resumes where it stopped.")

        job = jobs.run("Downloading AiZynthFinder data…", work, done, lane=QUEUE)
        _retro_download = job
        job.done.connect(ended)
        self.download_button.setEnabled(False)
        result.setText("Downloading…")
        result.show()
        return job
