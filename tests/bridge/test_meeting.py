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

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.tools.protein import companion as companion_module
from chemsuite.apps.table.tools.protein import ligand_refs
from chemsuite.apps.table.tools.protein.table_host import TableBridge
from chemsuite.apps.viewer.commands import door as door_module
from chemsuite.apps.viewer.structure import store
from chemsuite.apps.viewer.workspace import file as session_file
from chemsuite.bridge import claims, remote
from chemsuite.bridge.protocols import LigandRef
from chemsuite.core.assets import Asset
from chemsuite.core.jobs import children
from chemsuite.core.locks import free
from tests.apps.viewer.conftest import load
from tests.gui import gui

pytestmark = gui

START = children.start_sibling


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
    monkeypatch.setattr(children, "start_sibling", START)  # these are real programs
    monkeypatch.setenv("CHEMSUITE_LOG_DIR", str(tmp_path / "logs"))
    started, made = [], []

    def launch(id):
        started.append(companion_module._launch(id))
        return started[-1]

    def make():
        table = TableBridge(ToolContext(window))
        made.append(companion_module.Companion(lambda: remote.serve_table(table), launch=launch))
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
    side = companion_module.Companion(lambda: None, launch=lambda _id: subprocess.Popen(dead))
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


def test_a_viewer_alone_starts_a_table_and_uses_it(qtbot, tmp_path, monkeypatch) -> None:
    from chemsuite.apps.viewer.commands import viewer_host
    from chemsuite.apps.viewer.commands.viewer_host import ViewerHost
    from chemsuite.ui.shell.jobs import VIEWER, JobRunner

    monkeypatch.setenv("CHEMSUITE_LOG_DIR", str(tmp_path / "logs"))
    started, done = [], []
    monkeypatch.setattr(
        children, "start_sibling", lambda *a: started.append(START(*a)) or started[-1]
    )
    monkeypatch.setattr(viewer_host.ask, "confirm", lambda *_a, **_k: True)
    host = ViewerHost(JobRunner(origin=VIEWER))
    window = host.open()
    door = door_module.Door(host)
    try:
        host.with_table(
            lambda: done.append(host.bridge.add_rows({"Name": ["ethanol"]}, "Add ethanol"))
        )
        qtbot.waitUntil(lambda: bool(done), timeout=60_000)
        assert host.bridge.counts().all == 1
        host.bridge.show()
        started[0].kill()  # the table dies: the viewer says so at the next command, and waits
        qtbot.waitUntil(lambda: host.bridge.table is None, timeout=10_000)
        qtbot.waitUntil(lambda: bool(claims.waiting()), timeout=10_000)
        assert window.isVisible()
    finally:
        door.end()
        host.bridge.detach()
        window.may_close = lambda: True
        window.close()
        host.jobs.runner.shutdown()
        for process in started:
            if process.poll() is None:
                process.kill()
            process.wait(30)


def test_an_empty_viewer_ends_with_the_table_that_started_it(companion, qtbot) -> None:
    side = companion()
    met(side, qtbot)
    assert side.viewer.is_empty()
    side.close()
    qtbot.waitUntil(lambda: companion.started[0].poll() is not None, timeout=20_000)
    assert companion.started[0].poll() == 0


def test_the_protein_button_opens_the_tables_session_and_finds_it_again(
    companion, window, session, qtbot, monkeypatch, tmp_path
) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.tools.protein.table_host import linked_session

    real = companion_module._launch
    monkeypatch.setattr(
        companion_module,
        "_launch",
        lambda id: companion.started.append(real(id)) or companion.started[-1],
    )

    def linked():
        return linked_session(ToolContext(window))

    linked()._link = str(session)
    window.open_tool("protein")
    qtbot.waitUntil(lambda: linked().companion.session == str(session), timeout=60_000)
    assert linked().capture() == {"path": str(session)} and not window.workspace.is_modified
    assert len(ligand_refs.ligand_refs(ToolContext(window))) == 1
    assert ligand_refs.ligand_mol(ToolContext(window), LigandRef("1ATP", "", "E/ATP 355"))
    assert window._save_to(tmp_path / "table.csd")
    window._install(Workspace(Table()))  # the table closes: the viewer goes on
    qtbot.waitUntil(lambda: bool(claims.waiting()), timeout=10_000)
    window.open_path(tmp_path / "table.csd")
    qtbot.waitUntil(lambda: linked().companion.viewer is not None, timeout=20_000)
    assert len(companion.started) == 1 and companion.started[0].poll() is None  # the same one
