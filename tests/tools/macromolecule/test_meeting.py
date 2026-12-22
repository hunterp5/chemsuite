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

"""The table here and the viewer's real program find each other, part and meet again."""

import subprocess
import sys

import pytest

from chemsuite.core.assets import Asset
from chemsuite.core.locks import free
from chemsuite.macromolecule.structure import store
from chemsuite.macromolecule.workspace import file as session_file
from chemsuite.tools.macromolecule import claims, meeting, remote
from chemsuite.tools.macromolecule.table_host import TableBridge
from tests.gui import gui
from tests.macromolecule.conftest import load

pytestmark = gui


@pytest.fixture
def session(tmp_path):
    path = tmp_path / "kinase.cspx"
    session_file.save(
        path, [Asset("1ATP", "protein", "1ATP", store.pack(load("1atp.cif.gz")))], None
    )
    return path


@pytest.fixture
def companion(window, qtbot, tmp_path, monkeypatch):
    """``companion()`` makes a table's side; every viewer it starts is ended with the test."""
    from chemsuite.app.document.tools import ToolContext

    monkeypatch.setenv("CHEMSUITE_LOG_DIR", str(tmp_path / "logs"))
    started, made = [], []

    def launch(id):
        started.append(meeting.launch(id))
        return started[-1]

    def make():
        table = TableBridge(ToolContext(window))
        made.append(meeting.Companion(lambda: remote.serve_table(table), launch=launch))
        return made[-1]

    make.started = started
    yield make
    for one in made:
        one.close()
    for process in started:
        if process.poll() is None:
            process.kill()
        process.wait(30)


def met(companion, qtbot) -> None:
    failed = []
    companion.start(failed.append)
    qtbot.waitUntil(lambda: companion.viewer is not None or bool(failed), timeout=60_000)
    assert not failed


def test_they_meet_part_and_meet_again(companion, session, qtbot) -> None:
    first = companion()
    met(first, qtbot)
    qtbot.waitUntil(lambda: not claims.waiting(), timeout=10_000)  # one table at a time
    first.open(str(session))
    qtbot.waitUntil(lambda: first.session == str(session), timeout=30_000)
    assert [(r.protein, r.label) for r in first.viewer.ligand_refs()] == [("1ATP", "E/ATP 355")]
    assert first.viewer.ligand("1ATP", "E/ATP 355")
    assert not free(session)  # it is the viewer's: nobody else opens it

    first.close()  # the table's document closes: the viewer goes on, and waits
    qtbot.waitUntil(lambda: bool(claims.waiting()), timeout=10_000)
    assert first.viewer is None and companion.started[0].poll() is None
    assert [c.session for c in claims.waiting()] == [str(session)]

    second = companion()  # the table is opened again
    assert not second.find(str(session.with_name("other.cspx")))
    assert second.find(str(session)) and second.session == str(session)
    assert len(second.viewer.ligand_refs()) == 1

    companion.started[0].kill()  # it dies: the table hears of it, and nothing stays behind
    qtbot.waitUntil(lambda: second.viewer is None, timeout=10_000)
    companion.started[0].wait(30)
    assert not claims.waiting() and free(session) and second.session == str(session)


def test_a_viewer_that_does_not_start_is_said(window, qtbot) -> None:
    dead = [sys.executable, "-c", "raise SystemExit(3)"]
    side = meeting.Companion(lambda: None, launch=lambda _id: subprocess.Popen(dead))
    failed = []
    side.start(failed.append)
    qtbot.waitUntil(lambda: bool(failed), timeout=20_000)
    assert "did not start" in failed[0] and not side.is_starting


def test_what_a_dead_viewer_left_is_cleared_away(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("CHEMSUITE_LOCK_DIR", str(tmp_path / "locks"))
    alive, dead = claims.Waiting("a" * 32), claims.Waiting("b" * 32)
    alive.publish("here:secret", "one.cspx")
    dead.publish("there:secret", "")
    dead._alive.release()  # as the system does when it dies
    (claims.folder() / f"{'c' * 32}.json").write_text("{}", encoding="utf-8")  # damaged
    assert claims.waiting() == [claims.Claim("a" * 32, "here:secret", "one.cspx")]
    assert not dead.path.exists() and alive.path.exists()
    alive.end()
    assert not claims.waiting()
