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
"""``chemsuite-viewer``: started with session files, it opens each in a window of its own, and
quits once the last window closes."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

from chemsuite.core.assets import AssetStore
from chemsuite.macromolecule.workspace import file as session_file
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace
from tests.gui import gui
from tests.macromolecule.workspace.test_session import _add

APP = r"""
import json, sys
from PySide6.QtCore import QTimer
from chemsuite.workbench import main, window

seen = []

def close_all():
    seen.append([w.document.name for w in window.windows()])
    for shown in window.windows():
        shown.close()

def poll():  # once the session has opened in place of the empty window
    names = [w.document.name for w in window.windows()]
    if names == ["s.cspx"]:
        close_all()
    else:
        QTimer.singleShot(50, poll)

QTimer.singleShot(0, poll)
code = main.main(["chemsuite-viewer", sys.argv[1]])
print(json.dumps({"code": code, "seen": seen}))
"""


@gui
def test_the_viewer_opens_a_session_and_quits_with_its_last_window(tmp_path) -> None:
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    path = tmp_path / "s.cspx"
    session_file.save(path, list(store.assets.values()), workspace.capture())
    env = dict(
        os.environ,
        QT_QPA_PLATFORM="offscreen",
        CHEMSUITE_CONFIG_DIR=str(tmp_path / "config"),
        CHEMSUITE_CACHE_DIR=str(tmp_path / "cache"),
        CHEMSUITE_LOG_DIR=str(tmp_path / "logs"),
        PYTHONPATH=os.pathsep.join(
            [str(Path(__file__).parents[2]), os.environ.get("PYTHONPATH", "")]
        ),
    )
    done = subprocess.run(
        [sys.executable, "-c", APP, str(path)],
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert done.returncode == 0, done.stderr
    result = json.loads(done.stdout.strip().splitlines()[-1])
    assert result == {"code": 0, "seen": [["s.cspx"]]}
