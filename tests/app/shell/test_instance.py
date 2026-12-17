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
"""The local servers the two apps talk through: a request and its answer, an app that is not
running, a second instance, and a name a crashed instance left behind."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from chemsuite.app.shell import instance

APP = "chemsuite.test"
ASK = r"""
import json, sys
from chemsuite.app.shell import instance
try:
    print(json.dumps(["ok", instance.ask(sys.argv[1], json.loads(sys.argv[2]))]))
except RuntimeError as error:
    print(json.dumps(["refused", str(error)]))
"""
LISTEN = r"""
import sys
from PySide6.QtCore import QCoreApplication
from chemsuite.app.shell import instance
app = QCoreApplication([])
print(instance.InstanceServer(sys.argv[1], {}).listen())
"""


def _other_process(qtbot, code: str, *args: str) -> str:
    """Run *code* in another process (as the other app), while this one's event loop runs
    to answer it: a thread would not do, since Qt's blocking socket calls hold the GIL."""
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(
        [str(Path(__file__).parents[3]), os.environ.get("PYTHONPATH", "")]))  # fmt: skip
    process = subprocess.Popen([sys.executable, "-c", code, *args], env=env, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)  # fmt: skip
    qtbot.waitUntil(lambda: process.poll() is not None, timeout=60_000)
    out, err = process.communicate()
    assert process.returncode == 0, err
    return out.strip().splitlines()[-1]


def _ask_from_process(qtbot, request, app_id=APP):
    return tuple(json.loads(_other_process(qtbot, ASK, app_id, json.dumps(request))))


@pytest.fixture
def server(qtbot):
    heard = []
    found = instance.InstanceServer(APP, {"echo": lambda r: (heard.append(r), r["text"])[1]})
    assert found.listen()
    found.heard = heard
    yield found
    found.close()


def test_a_request_gets_its_answer(server, qtbot) -> None:
    assert _ask_from_process(qtbot, {"op": "echo", "text": "hi"}) == ("ok", "hi")
    assert server.heard == [{"op": "echo", "text": "hi"}]
    assert _ask_from_process(qtbot, {"op": instance.PING}) == ("ok", APP)


def test_an_unknown_or_failing_request_is_refused(server, qtbot) -> None:
    kind, error = _ask_from_process(qtbot, {"op": "nope"})
    assert kind == "refused" and "unknown op" in error
    kind, error = _ask_from_process(qtbot, {"op": "echo"})  # no "text": the handler fails
    assert kind == "refused"


def test_no_app_running_means_no_answer(qtbot) -> None:
    assert instance.ask("chemsuite.nobody", {"op": instance.PING}, timeout_ms=200) is None


def test_names_follow_the_config_folder(tmp_path, monkeypatch) -> None:
    first = instance.server_name(APP)
    monkeypatch.setenv("CHEMSUITE_CONFIG_DIR", str(tmp_path / "other"))
    assert instance.server_name(APP) != first
    assert instance.server_name("chemsuite.viewer") != instance.server_name(APP)


def test_a_second_instance_does_not_take_the_name(server, qtbot) -> None:
    assert _other_process(qtbot, LISTEN, APP) == "False"
    assert server.listening


@pytest.mark.skipif(sys.platform == "win32", reason="Windows pipes leave no name behind")
def test_a_name_left_by_a_crashed_instance_is_taken_over(qtbot) -> None:
    from PySide6.QtNetwork import QLocalServer

    stale = QLocalServer()
    assert stale.listen(instance.server_name(APP))
    stale.close()  # on Unix, closing removes the socket file: leave one behind by hand
    path = stale.fullServerName() or instance.server_name(APP)
    open(path, "w").close() if path.startswith("/") else None
    fresh = instance.InstanceServer(APP, {})
    assert fresh.listen()
    fresh.close()


def test_the_launcher_uses_a_windowed_interpreter_on_windows() -> None:
    found = instance.gui_interpreter()
    if sys.platform == "win32" and found.with_name("pythonw.exe").is_file():
        assert found.name.lower() == "pythonw.exe"
    else:
        assert found.is_file()
