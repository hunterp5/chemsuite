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

"""xtb's row on the External page, in both applications.

Shared because both measure strain with it (``docs/QM_PLAN.md``): the Protein Viewer on a docked
pose and the table on a column of structures. One path, one download and one cache folder serve
both, so a chemist who fetched xtb in one application has it in the other.

**Test says which build it found, and warns when that build is one chemsuite has measured and
found broken** (``docs/qm/x0-review.md``). It is named rather than refused — chemsuite does not
turn down a third-party build on one platform's evidence — and Download… fetches the build the
review measured for anyone who has none.

:class:`XtbRow` is a :class:`~chemsuite.ui.shell.settings_tools.ToolsPage` that an application's
own page inherits; the page decides which rows it hands over (``if tool_id == XTB_TOOL``), and
everything else about it stays its own.
"""

from __future__ import annotations

from pathlib import Path

import shiboken6
from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import QPushButton

from chemsuite.chem.qm.program import TOOL_ID as XTB_TOOL
from chemsuite.ui.shell import ask
from chemsuite.ui.shell.settings_hub import settings_hub
from chemsuite.ui.shell.settings_tools import LOCKED_TIP, NETWORK_OFF_TIP, ToolsPage

__all__ = ["XTB_TOOL", "XtbRow"]

#: the xtb download that is running, so a second press of Download… cannot start another
_xtb_download = None


class XtbRow(ToolsPage):
    """A page that knows xtb's row: an application's own External page inherits it."""

    # -- xtb ---------------------------------------------------------------------------------
    def test_xtb(self) -> tuple[bool, str]:
        """Start the configured xtb and report the build it is."""
        from chemsuite.chem.qm import config, run
        from chemsuite.chem.qm.errors import NotInstalled, QmError

        try:
            program = config.program(
                settings_hub().settings, self.xtb_folder(), self.edits[XTB_TOOL].text()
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
    def xtb_folder() -> Path:
        """Where a downloaded xtb is unpacked: the same folder the commands and the panes use
        (``apps.viewer.commands.qm.strain.folder``, :func:`chemsuite.ui.shell.xtb.folder`)."""
        from .xtb import folder

        return folder()

    def make_xtb_button(self) -> QPushButton:
        """Download…, beside the path: the row the chemist is already looking at."""
        from chemsuite.chem.qm import install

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

        Where the ``qm-xtb-1`` release has no build (Windows and Linux) nothing is pinned, and
        :func:`~chemsuite.chem.qm.install.archive` refuses by name rather than fetching
        anything whose digest is not known. That refusal is what this reports.
        """
        from chemsuite.chem.qm import install
        from chemsuite.chem.qm.errors import NotInstalled, QmError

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
            detail=f"To {self.xtb_folder()}",
        ):
            return
        self.start_xtb_download()

    def start_xtb_download(self):
        """Fetch xtb in the background; the path is set once it is unpacked."""
        global _xtb_download
        from chemsuite.chem.qm import install
        from chemsuite.ui.shell.jobs import CANCELED, FAILED, QUEUE

        jobs = self.dialog.jobs
        result = self.results[XTB_TOOL]
        if jobs is None:
            result.setText("✗ Open Settings from a document window to download.")
            result.show()
            return None
        folder = self.xtb_folder()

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
