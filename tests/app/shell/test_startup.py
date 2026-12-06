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
"""Start-up shared by the table app and the standalone viewer: each its own log files and
taskbar identity, and the shutdown after the last window."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

from tests.gui import gui

APP = r"""
import ctypes, json, sys
from PySide6.QtCore import QTimer
from chemsuite.app.shell.startup import VIEWER_APP, boot, run

app, runner = boot([], app_id=VIEWER_APP, log_name="viewer")
identity = ""
if sys.platform == "win32":
    found = ctypes.c_wchar_p()
    ctypes.windll.shell32.GetCurrentProcessExplicitAppUserModelID(ctypes.byref(found))
    identity = found.value
shown = []
code = run(app, runner, lambda: (shown.append(1), QTimer.singleShot(0, app.quit)))
print(json.dumps({"code": code, "shown": len(shown), "identity": identity}))
"""


@gui
def test_the_viewer_boots_with_its_own_logs_and_identity(tmp_path) -> None:
    env = dict(
        os.environ,
        QT_QPA_PLATFORM="offscreen",
        CHEMSUITE_CONFIG_DIR=str(tmp_path / "config"),
        CHEMSUITE_CACHE_DIR=str(tmp_path / "cache"),
        CHEMSUITE_LOG_DIR=str(tmp_path / "logs"),
        PYTHONPATH=os.pathsep.join(
            [str(Path(__file__).parents[3]), os.environ.get("PYTHONPATH", "")]
        ),
    )
    done = subprocess.run(
        [sys.executable, "-c", APP], env=env, capture_output=True, text=True, timeout=120
    )
    assert done.returncode == 0, done.stderr
    result = json.loads(done.stdout.strip().splitlines()[-1])
    assert result["code"] == 0 and result["shown"] == 1
    if sys.platform == "win32":
        assert result["identity"] == "chemsuite.viewer"
    logs = tmp_path / "logs"
    assert "chemsuite.viewer" in (logs / "viewer.log").read_text(encoding="utf-8")
    assert (logs / "viewer-crash.log").is_file()
    assert not (logs / "chemsuite.log").exists()
