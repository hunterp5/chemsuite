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

"""The viewer as a program of its own, with a table beside it and without."""

import subprocess
import sys
from pathlib import Path

import pytest
from PySide6.QtWidgets import QApplication, QWidget

from chemsuite.apps.viewer.commands import open_panes, panes, session_files, structures, viewer_host
from chemsuite.apps.viewer.commands.window import TOOL_ID, show_table
from chemsuite.ui.shell.settings_hub import settings_hub
from chemsuite.ui.widgets.dialogs import ask
from tests.apps.viewer.conftest import DATA as FILES
from tests.both_apps import viewer_context
from tests.gui import gui

pytestmark = gui


@pytest.fixture
def host(qtbot, tmp_path):
    from chemsuite.apps.viewer.commands.viewer_host import ViewerHost
    from chemsuite.ui.shell.jobs import VIEWER, JobRunner

    runner = JobRunner(origin=VIEWER)
    host = ViewerHost(runner)
    window = host.open()
    qtbot.waitExposed(window)
    yield host
    if host.program.front() is host.program.window:  # still open
        host.program.window.may_close = lambda: True
        host.program.window.close()
    host.document.close()
    runner.shutdown()


def opened(host, qtbot, name="1atp.cif.gz") -> None:
    before = len(host.store.assets)
    session_files.open_files(host, [str(FILES / name)])
    qtbot.waitUntil(lambda: len(host.store.assets) > before, timeout=20_000)


def settled(host, qtbot) -> None:
    qtbot.waitUntil(lambda: not host.jobs.runner.active_jobs, timeout=30_000)


def test_it_works_with_no_table(host, qtbot) -> None:
    opened(host, qtbot)
    assert list(host.store.assets) == ["1ATP"] and host.document.is_modified
    assert host.bridge.current() is None and not host.bridge.counts().all
    assert session_files.rename_structure(host, "1ATP", "kinase")
    assert structures.remove_protein(host, "1ATP") is not False
    host.store.undo()
    assert host.store.assets["1ATP"].name == "kinase"
    for pane in panes.panes(host):
        if pane.available:
            pane.toggle()
    settled(host, qtbot)


def test_files_dropped_on_the_view_open(host, qtbot, monkeypatch) -> None:
    from PySide6.QtCore import QMimeData, QPoint, QPointF, Qt, QUrl
    from PySide6.QtGui import QDragEnterEvent, QDropEvent

    views = host.find_panel(TOOL_ID).views

    def drop(*urls: QUrl) -> bool:
        """Drag *urls* in and, when they are taken, drop them; whether they were taken."""
        mime = QMimeData()
        mime.setUrls(list(urls))
        rest = (mime, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier)
        moving = Qt.DropAction.MoveAction | Qt.DropAction.CopyAction
        enter = QDragEnterEvent(QPoint(10, 10), moving, *rest)
        QApplication.sendEvent(views, enter)
        if not enter.isAccepted():
            return False
        event = QDropEvent(QPointF(10, 10), moving, *rest)
        QApplication.sendEvent(views, event)
        assert event.dropAction() == Qt.DropAction.CopyAction  # the file stays where it is
        return event.isAccepted()

    def file(name: str) -> QUrl:
        return QUrl.fromLocalFile(str(FILES / name))

    assert views.acceptDrops()
    assert not drop(file("notes.txt")) and not drop(QUrl("https://example.org/1atp.cif"))
    assert drop(file("1atp.cif.gz"), file("notes.txt"))  # onto the empty page
    qtbot.waitUntil(lambda: list(host.store.assets) == ["1ATP"], timeout=20_000)
    settled(host, qtbot)
    assert not any(page.acceptDrops() for page in views.findChildren(QWidget))
    assert drop(file("1crn.cif.gz"))  # onto the view, beside what is there
    qtbot.waitUntil(lambda: len(host.store.assets) == 2, timeout=20_000)
    settled(host, qtbot)

    calls = []
    monkeypatch.setattr(session_files, "open_files", lambda _ctx, paths: calls.append(paths))
    assert drop(file("a.cspx"))
    (paths,) = calls  # Qt writes them with / on Windows too
    assert [Path(path) for path in paths] == [FILES / "a.cspx"]


def test_open_recent_lists_what_was_opened_and_saved(host, qtbot, tmp_path, monkeypatch) -> None:
    def shown() -> list:
        file_menu = host.find_panel(TOOL_ID).menu_bar.menus()["File"]
        menu = next(a.menu() for a in file_menu.actions() if a.text() == "Open Recent")
        menu.aboutToShow.emit()
        return menu.actions()

    assert [a.text() for a in shown()] == ["No Recent Files", "", "Clear Recent"]
    monkeypatch.chdir(FILES)
    session_files.open_files(host, ["1atp.cif.gz"])
    qtbot.waitUntil(lambda: bool(host.store.assets), timeout=20_000)
    junk = tmp_path / "junk.cspx"
    junk.write_bytes(b"junk" * 100)
    session_files.open_files(host, [str(junk)])  # could not be opened: not listed
    settled(host, qtbot)
    assert session_files.save_session(host, tmp_path / "a & b")
    files = settings_hub().settings.files
    assert files.viewer_recent == [str(tmp_path / "a & b.cspx"), str(FILES / "1atp.cif.gz")]
    assert not files.recent  # the table's own
    assert [a.text() for a in shown()][:2] == ["a && b.cspx", "1atp.cif.gz"]

    assert session_files.new_session(host)
    shown()[1].trigger()
    qtbot.waitUntil(lambda: bool(host.store.assets), timeout=20_000)
    monkeypatch.setattr(ask, "save_changes", lambda *_a: ask.DISCARD)
    monkeypatch.setattr(session_files, "_ask_how", lambda *_a: None)
    shown()[1].trigger()  # the session, then canceled: the list stays as it was
    settled(host, qtbot)
    assert [a.text() for a in shown()][:2] == ["1atp.cif.gz", "a && b.cspx"]
    monkeypatch.setattr(session_files, "_ask_how", lambda *_a: session_files.REPLACE)
    shown()[1].trigger()
    qtbot.waitUntil(lambda: host.document.name == "a & b.cspx", timeout=20_000)
    settled(host, qtbot)
    assert [a.text() for a in shown()][:2] == ["a && b.cspx", "1atp.cif.gz"]

    (tmp_path / "a & b.cspx").unlink()
    gone = shown()[0]
    assert gone.text() == "a && b.cspx (missing)" and not gone.isEnabled()
    shown()[-1].trigger()  # Clear Recent
    assert not settings_hub().settings.files.viewer_recent


def test_a_command_that_needs_the_table_says_so(host, monkeypatch, qtbot) -> None:
    from chemsuite.apps.viewer.main import say_what_the_bridge_cannot
    from chemsuite.bridge.link import BridgeClosed

    seen = []
    monkeypatch.setattr(sys, "excepthook", lambda *args: seen.append(args[0]))
    say_what_the_bridge_cannot(host)
    with pytest.raises(BridgeClosed) as caught:
        host.bridge.add_rows({"Name": ["x"]}, "Add")
    sys.excepthook(caught.type, caught.value, caught.tb)
    panel = host.find_panel(TOOL_ID)
    assert panel.status.text() == "No table is open beside the viewer" and not seen
    sys.excepthook(KeyError, KeyError("x"), None)
    assert seen == [KeyError]


def test_closing_asks_first_and_may_be_refused(host, qtbot, monkeypatch) -> None:
    opened(host, qtbot)
    open_panes.show_surfaces(host)
    window, ended = host.program.window, []
    window.closed = lambda: ended.append(True)
    answers = [ask.CANCEL, ask.DISCARD]
    monkeypatch.setattr(ask, "save_changes", lambda *_a: answers.pop(0))
    assert not window.close()
    assert window.isVisible() and window.docks and list(host.store.assets) and not ended
    assert window.close()
    assert ended == [True] and not answers


def test_a_session_brings_back_its_panes(host, qtbot, tmp_path) -> None:
    opened(host, qtbot)
    open_panes.show_surfaces(host)
    open_panes.show_restraints(host)
    assert session_files.save_session(host, tmp_path / "a.cspx")
    before = [e["tool"] for e in host.program.panel_states()]
    assert {TOOL_ID, open_panes.SURFACES_ID, open_panes.RESTRAINTS_ID} <= set(before)
    assert session_files.new_session(host)
    assert not host.program.window.docks
    session_files.open_files(host, [str(tmp_path / "a.cspx")])
    qtbot.waitUntil(lambda: bool(host.store.assets), timeout=20_000)
    qtbot.waitUntil(lambda: len(host.program.window.docks) == 2, timeout=5_000)
    assert sorted(e["tool"] for e in host.program.panel_states()) == sorted(before)
    settled(host, qtbot)
    assert not host.document.is_modified


def test_a_session_brings_back_its_panes_as_arranged(host, qtbot, tmp_path) -> None:
    """The panes were once reopened tabbed on the right, whatever their arrangement."""
    from PySide6.QtCore import Qt

    opened(host, qtbot)
    host.program.window.resize(1100, 800)
    open_panes.show_surfaces(host)
    open_panes.show_restraints(host)
    window = host.program.window
    first, second = window.docks
    window.panels.split(first, second, Qt.Orientation.Vertical)
    qtbot.wait(50)
    assert not window.tabifiedDockWidgets(first)
    assert session_files.save_session(host, tmp_path / "a.cspx")
    assert session_files.new_session(host)
    session_files.open_files(host, [str(tmp_path / "a.cspx")])
    qtbot.waitUntil(lambda: len(host.program.window.docks) == 2, timeout=20_000)
    settled(host, qtbot)
    window = host.program.window
    again = {dock.widget().tool_id: dock for dock in window.docks}
    top, below = again[open_panes.SURFACES_ID], again[open_panes.RESTRAINTS_ID]
    assert not window.tabifiedDockWidgets(top)
    assert below.y() > top.y() and abs(below.x() - top.x()) < 5


def test_moving_a_pane_is_not_a_change_to_save(host, qtbot, tmp_path) -> None:
    opened(host, qtbot)
    settled(host, qtbot)
    assert session_files.save_session(host, tmp_path / "a.cspx")
    open_panes.show_surfaces(host)
    host.program.window.resize(700, 500)
    assert not host.document.is_modified


def test_a_table_comes_and_goes(host, window, qtbot) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.protein.table_host import TableBridge
    from chemsuite.bridge.link import BridgeClosed
    from chemsuite.bridge.remote import near_table

    rows, counted = [], []
    host.bridge.watch_current(rows.append)
    stop = host.bridge.watch_counts(lambda: counted.append(host.bridge.counts().all))
    for _ in range(2):  # what is watched stays watched from one table to the next
        rows.clear()
        host.bridge.attach(near_table(TableBridge(ToolContext(window))))
        there = len(window.workspace.table)
        assert host.bridge.counts().all == there and counted[-1] == there
        window.view.setCurrentIndex(window.view.model().index(1, 0))
        assert rows and rows[-1] == host.bridge.current() is not None
        host.bridge.detach()
        assert rows[-1] is None and counted[-1] == 0
        with pytest.raises(BridgeClosed):
            host.bridge.show()
    stop()
    counted.clear()
    host.bridge.attach(near_table(TableBridge(ToolContext(window))))
    assert not counted


def test_two_viewers_cannot_open_one_session(host, window, qtbot, tmp_path) -> None:
    opened(host, qtbot)
    assert session_files.save_session(host, tmp_path / "a.cspx")
    other = viewer_context(window)
    assert not session_files.save_session(other, tmp_path / "a.cspx")
    assert other.document.path is None


PROGRAM = """
import sys
from pathlib import Path
from PySide6.QtCore import QTimer
from chemsuite.ui.widgets import program as ui
from chemsuite.apps.viewer import main as program
from chemsuite.core.suite import VIEWER

def start(runner, files):
    window = program.start(runner, files)
    ticks = []
    def look():
        ticks.append(1)
        done = bool(window.panel.session.displays)
        if done or len(ticks) > 150:
            bad = [m for m in sys.modules if m.startswith(("chemsuite.apps.table.document",
                   "chemsuite.apps.table.grid"))]
            print("opened" if done else "timed out", runner.origin, bad, flush=True)
            window.may_close = lambda: True
            timer.stop()
            window.close()
    timer = QTimer(window)
    timer.timeout.connect(look)
    timer.start(100)
    return window

if __name__ == "__main__":
    sys.exit(ui.run(sys.argv, VIEWER, start, program.end_workers))
"""


def test_the_program_opens_a_file_and_ends_with_its_window(tmp_path, monkeypatch) -> None:
    script = tmp_path / "viewer.py"
    script.write_text(PROGRAM, encoding="utf-8")
    monkeypatch.setenv("CHEMSUITE_LOG_DIR", str(tmp_path / "logs"))
    found = subprocess.run([sys.executable, str(script), str(FILES / "1atp.cif.gz")],
                           capture_output=True, text=True, timeout=90)  # fmt: skip
    assert found.stdout.strip() == "opened viewer []", found.stdout + found.stderr
    assert found.returncode == 0, found.stderr
    assert (tmp_path / "logs" / "chemsuite-viewer.log").is_file()
    assert not (tmp_path / "logs" / "chemsuite.log").exists()


def test_every_way_to_the_table_ends_with_a_line_at_the_foot(host, monkeypatch, qtbot) -> None:
    from chemsuite.apps.viewer.commands import to_table
    from chemsuite.apps.viewer.main import say_what_the_bridge_cannot
    from chemsuite.bridge.link import BridgeClosed

    opened(host, qtbot)
    monkeypatch.setattr(sys, "excepthook", sys.excepthook)  # put back after the test
    say_what_the_bridge_cannot(host)
    status = host.find_panel(TOOL_ID).status
    for command in (to_table.extract_ligands, to_table.interactions_to_table):
        host.show_message("")
        command(host)  # a job, whose result is written to the table
        qtbot.waitUntil(lambda: "No table" in status.text(), timeout=30_000)
    with pytest.raises(BridgeClosed):
        show_table(host)
    settled(host, qtbot)
    assert host.jobs.failure_box is None


def test_a_new_window_goes_where_its_session_was(host, qtbot, tmp_path) -> None:
    from chemsuite.apps.viewer.commands.viewer_host import ViewerHost
    from chemsuite.ui.shell.jobs import VIEWER, JobRunner

    opened(host, qtbot)
    host.program.window.setGeometry(60, 70, 640, 480)
    assert session_files.save_session(host, tmp_path / "a.cspx")
    host.document.unclaim()
    copy = tmp_path / "b.cspx"
    copy.write_bytes((tmp_path / "a.cspx").read_bytes())
    runner = JobRunner(origin=VIEWER)
    other = ViewerHost(runner)
    window = other.open()
    try:
        session_files.open_files(other, [str(copy)])
        qtbot.waitUntil(lambda: bool(other.store.assets), timeout=20_000)
        qtbot.waitUntil(lambda: window.size().width() == 640, timeout=5_000)
        window.resize(700, 500)  # in use from now on: the next session leaves it where it is
        assert session_files.save_session(other)
        session_files.open_session(other, str(copy), session_files.REPLACE)
        settled(other, qtbot)
        qtbot.wait(50)
        assert window.size().width() == 700
        settled(other, qtbot)
    finally:
        window.may_close = lambda: True
        window.close()
        other.document.close()
        runner.shutdown()


def test_a_command_that_needs_the_table_offers_to_start_it(
    host, window, qtbot, monkeypatch
) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.protein.table_host import TableBridge
    from chemsuite.apps.viewer.ui.panel import EXTRACT
    from chemsuite.bridge.remote import near_table

    opened(host, qtbot)
    panel = host.find_panel(TOOL_ID)
    answers, asked, started = [False, True, True], [], []
    monkeypatch.setattr(ask, "confirm", lambda *a, **k: asked.append(a) or answers.pop(0))
    host.start_table = started.append
    before = len(window.workspace.table)

    def extract() -> None:
        panel.commands[EXTRACT]()

    extract()
    assert not started and "No table" in panel.status.text()
    extract()
    extract()  # it is on its way: not asked about again
    assert len(asked) == 2 and len(started) == 1
    started[0]("The table did not start")
    assert panel.status.text() == "The table did not start"
    extract()
    assert len(started) == 2
    host.bridge.attach(near_table(TableBridge(ToolContext(window))))
    host.table_came()
    allowed = []
    monkeypatch.setattr(viewer_host, "let_come_forward", lambda: allowed.append(True))
    host.with_table(lambda: None)
    assert allowed  # Windows lets the table come to the front
    qtbot.waitUntil(lambda: len(window.workspace.table) == before + 1, timeout=30_000)
    settled(host, qtbot)
    assert not answers and "Added 1 ligand row" in panel.status.text()
