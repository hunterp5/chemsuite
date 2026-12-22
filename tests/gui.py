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

"""Qt test setup, shared by the GUI test folders (``tests/ui``, ``tests/apps/table/tools`` and
``tests/apps/viewer/ui``): each folder's ``conftest.py`` imports these fixtures.

Set ``CHEMSUITE_NO_GUI=1`` to run the model-level tests under a ``QCoreApplication`` where no Qt
platform plugin can load (some sandboxes); tests marked ``gui`` are then skipped. CI and
developer machines run everything offscreen (set here unless ``QT_QPA_PLATFORM`` is already
set), so tests never open windows on screen.
"""

from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
NO_GUI = bool(os.environ.get("CHEMSUITE_NO_GUI"))
gui = pytest.mark.skipif(NO_GUI, reason="needs a Qt GUI platform (CHEMSUITE_NO_GUI is set)")


@pytest.fixture(scope="session")
def qapp_cls():
    if NO_GUI:
        from PySide6.QtCore import QCoreApplication

        return QCoreApplication
    from PySide6.QtWidgets import QApplication

    return QApplication


@pytest.fixture(autouse=True)
def no_modal_dialogs(monkeypatch):
    """A modal dialog nobody answers would hang the run; make it fail the test instead."""
    if NO_GUI:
        return

    from PySide6.QtWidgets import QFileDialog, QInputDialog, QMessageBox

    def refuse(owner: str, name: str):
        def raiser(*args, **kwargs):
            raise AssertionError(f"unexpected modal dialog: {owner}.{name}{args[1:3]!r}")

        return raiser

    for name in ("question", "warning", "critical", "information"):
        monkeypatch.setattr(QMessageBox, name, refuse("QMessageBox", name))
    for name in ("getInt", "getText", "getItem", "getDouble"):
        monkeypatch.setattr(QInputDialog, name, refuse("QInputDialog", name))
    from chemsuite.ui.shell import ask

    for name in ("confirm", "save_changes", "tell", "text", "number", "choose"):
        monkeypatch.setattr(ask, name, refuse("ask", name))
    for name in ("getOpenFileName", "getOpenFileNames", "getSaveFileName"):
        monkeypatch.setattr(QFileDialog, name, refuse("QFileDialog", name))


@pytest.fixture(autouse=True)
def private_settings(tmp_path, monkeypatch):
    """Each test gets empty settings and no machine policy; the user's own are never touched."""
    monkeypatch.setenv("CHEMSUITE_CONFIG_DIR", str(tmp_path / "config"))
    monkeypatch.setenv("CHEMSUITE_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("CHEMSUITE_LOCK_DIR", str(tmp_path / "locks"))
    monkeypatch.setenv("CHEMSUITE_POLICY", str(tmp_path / "no-policy.json"))
    if NO_GUI:
        yield
        return
    from chemsuite.ui.shell import theme
    from chemsuite.ui.shell.settings_hub import reset_hub

    reset_hub()
    yield
    reset_hub()
    theme.reset()


@pytest.fixture(autouse=True)
def clear_clipboard():
    """Qt's offscreen platform crashes at exit if the clipboard still owns mime data."""
    yield
    if NO_GUI:
        return
    from PySide6.QtGui import QGuiApplication

    if QGuiApplication.instance() is not None:
        QGuiApplication.clipboard().clear()


@pytest.fixture(autouse=True)
def no_held_modifiers():
    """Qt takes the keyboard modifiers from the last key *press* it saw, so a test that sends
    Shift+T leaves Shift "held", and a later test's click becomes a Shift-click. Each test
    ends with a plain key press, which lets go of them."""
    yield
    if NO_GUI:
        return
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QGuiApplication, QKeyEvent
    from PySide6.QtWidgets import QWidget

    if QGuiApplication.instance() is None:
        return
    if QGuiApplication.keyboardModifiers() != Qt.KeyboardModifier.NoModifier:
        nobody = QWidget()
        plain = QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_unknown, Qt.KeyboardModifier.NoModifier)
        QGuiApplication.sendEvent(nobody, plain)
        nobody.deleteLater()


@pytest.fixture(autouse=True)
def graphics_state():
    """Each test starts with 3D as available as the session found it: a 3D view's ``failed``
    signal (they cannot draw offscreen) arrives through a timer, sometimes in a later test,
    and would turn 3D off for every test after it."""
    if NO_GUI:
        yield
        return
    from chemsuite.ui.shell import graphics

    before = graphics.problem()
    yield
    graphics.set_problem(before)


@pytest.fixture
def window(qtbot):
    """A main window on a small table (ID, pIC50), closed without a save prompt, with every
    window the test opened from it (a new document, rows copied to one)."""
    from chemsuite.apps.table.document import main_window
    from chemsuite.apps.table.document.main_window import MainWindow, Workspace
    from chemsuite.apps.table.grid.cells import StructureImages
    from chemsuite.ui.shell.jobs import JobRunner

    runner = JobRunner()
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows({"ID": ["A", "B", "C"], "pIC50": ["5", "6", "7"]}, undoable=False)
    w = MainWindow(runner, StructureImages(), Workspace(table))
    # Not qtbot.addWidget: pytest-qt would close it before this fixture can mark it clean.
    yield w
    # a job still running (reading structures after an open, on a slow machine) would make
    # the close ask whether to cancel it
    runner.cancel_all(owner=w)
    qtbot.waitUntil(lambda: not runner.jobs_of(w), timeout=10_000)
    for viewer in list(_viewers):
        _end_viewer(viewer, qtbot)
    w.workspace.mark_saved(w.workspace.table.history.checkpoint(), w.workspace.lists.revision)
    w.close()
    # left open, a window stays in main_window._windows for the next test on this process
    for other in [x for x in main_window._windows if x is not w]:
        main_window._windows.remove(other)
        destroy_now(other)
    runner.shutdown()
    destroy_now(w)


def destroy_now(widget) -> None:
    """Delete *widget* (and its docks, popups, panels) while the test's QApplication runs.

    Left for the interpreter's exit, dozens of windows are destroyed in no particular order,
    after Python has half torn down their wrappers: an intermittent crash at exit.
    """
    from PySide6.QtCore import QCoreApplication, QEvent

    widget.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture(scope="session", autouse=True)
def delete_leftover_windows():
    """At the end of the run, delete any top-level widget a test left behind (see above)."""
    yield
    if NO_GUI:
        return
    from PySide6.QtWidgets import QApplication

    if QApplication.instance() is None:
        return
    for widget in QApplication.topLevelWidgets():
        widget.hide()
        widget.deleteLater()
    from PySide6.QtCore import QCoreApplication, QEvent

    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


#: the viewers tests have opened: (the table's document, the viewer)
_viewers: list = []


def viewer_context(window):
    """The Protein Viewer beside the document in *window*: hosted as in its own program, and
    joined to the table by the messages the two programs send, all in this one."""
    from chemsuite.apps.table.document.tools import ToolContext
    from chemsuite.apps.table.tools.protein.table_host import linked_session
    from chemsuite.apps.viewer.commands.door import HostLigands
    from chemsuite.apps.viewer.commands.viewer_host import ViewerHost
    from chemsuite.bridge import link, remote
    from chemsuite.ui.shell.jobs import VIEWER, JobRunner

    for document, host in _viewers:
        if document is window.workspace:
            return host
    host = ViewerHost(JobRunner(origin=VIEWER))
    session = linked_session(ToolContext(window))
    served = remote.serve_table(session.bridge)
    end = link.loopback(served, remote.viewer_calls(HostLigands(host)))
    session.companion.join(served, "")
    host.bridge.attach(remote.RemoteTable(end))

    def renamed() -> None:
        end.tell(remote.SESSION, str(host.document.path or ""))

    host.document.changed.connect(renamed)
    _viewers.append((window.workspace, host))
    return host


def _end_viewer(viewer, qtbot) -> None:
    """End a viewer's program: its window, its work and its document."""
    import shiboken6

    _viewers.remove(viewer)
    host = viewer[1]
    host.bridge.detach()
    host.jobs.runner.cancel_all()
    qtbot.waitUntil(lambda: not host.jobs.runner.active_jobs, timeout=10_000)
    host.program.close_dialogs()
    window = host.program.window
    if window is not None and shiboken6.isValid(window):
        window.may_close = lambda: True
        window.close()
        if shiboken6.isValid(window):
            destroy_now(window)
    host.document.close()
    host.jobs.runner.shutdown()
    destroy_now(host.program.anchor)


@pytest.fixture(autouse=True)
def no_programs(monkeypatch):
    """A test that starts another of the suite's programs says so (``test_meeting.py``)."""
    from chemsuite.core.jobs import children

    def refused(module, *args):
        raise OSError(f"a test tried to start {module}")

    monkeypatch.setattr(children, "start_sibling", refused)


def save_and_reopen(window, qtbot, folder) -> None:
    """Save the viewer's session and the table to files in *folder*, end the viewer, then open
    the table again in *window* and the session in a new viewer beside it."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.viewer.commands import session_files

    host, session = viewer_context(window), folder / "session.cspx"
    assert session_files.save_session(host, session)
    path = folder / "table.csd"
    assert window._save_to(path)
    _end_viewer((window.workspace, host), qtbot)
    window._install(Workspace(Table()))
    window.open_path(path)
    qtbot.waitUntil(lambda: window.workspace.path == path, timeout=10_000)
    again = viewer_context(window)
    again.open()
    session_files.open_session(again, str(session), session_files.REPLACE)
    qtbot.waitUntil(lambda: again.document.path == session, timeout=20_000)
    qtbot.wait(20)
