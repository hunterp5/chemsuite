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
"""The standalone viewer's window: its commands, saving, reopening as left, and asking to save."""

from __future__ import annotations

import pytest
from PySide6.QtWidgets import QFileDialog, QMessageBox

from chemsuite.app.shell.jobs import JobRunner
from chemsuite.macromolecule.ui import menubar
from chemsuite.workbench import window as window_module
from chemsuite.workbench.window import ViewerWindow, new_window, windows
from tests.macromolecule.workspace.test_session import _add


@pytest.fixture
def runner(qtbot):
    runner = JobRunner()
    yield runner
    for shown in windows():
        shown._may_close = lambda: True  # no save prompt at the end of a test
        shown.close()
    window_module._windows.clear()
    runner.shutdown()


@pytest.fixture
def viewer(runner, qtbot) -> ViewerWindow:
    return new_window(runner)


def test_alone_it_offers_the_structure_commands_and_none_that_make_rows(viewer) -> None:
    commands = viewer.panel.commands
    for key in (menubar.OPEN, menubar.PREPARE, menubar.SUPERPOSE, menubar.NEW_WINDOW,
                menubar.SAVE_SESSION, menubar.SAVE_SESSION_AS, menubar.CLOSE_WINDOW):  # fmt: skip
        assert key in commands, key
    for key in (menubar.EXTRACT, menubar.LIGAND, menubar.PROFILE, menubar.SHOW_TABLE):
        assert key not in commands, key
    assert viewer.host.ctx is None
    assert viewer.windowTitle() == "Macromolecule Viewer — Untitled[*]"


def test_save_as_writes_the_session_and_remembers_it(viewer, tmp_path, monkeypatch) -> None:
    from chemsuite.app.shell.settings_hub import settings_hub

    _add(viewer.document.store)
    viewer.update_title()
    assert viewer.isWindowModified()
    path = tmp_path / "kinase"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(path), ""))
    assert viewer.save(wait=True)
    saved = tmp_path / "kinase.cspx"
    assert saved.is_file() and viewer.document.path == saved
    assert not viewer.document.modified and not viewer.isWindowModified()
    assert settings_hub().user.files.recent_sessions[0] == str(saved.resolve())


def test_a_session_reopens_in_place_of_an_empty_window(viewer, runner, tmp_path, qtbot) -> None:
    from chemsuite.tools.macromolecule.common import PHARMACOPHORES_ID

    _add(viewer.document.store)
    viewer.resize(700, 500)
    viewer.panel.commands[menubar.PHARMACOPHORES]()  # a panel docked beside the viewer
    uid = viewer.docks[-1].objectName()
    path = tmp_path / "s.cspx"
    assert viewer._save_to(path, wait=True)
    reopened = new_window(runner)
    reopened.open_session(str(path))  # already open: brought forward, not opened twice
    qtbot.wait(50)
    assert len(windows()) == 2 and windows()[0] is viewer
    reopened.close()
    assert viewer.close()
    empty = new_window(runner)
    empty.open_session(str(path))
    qtbot.waitUntil(lambda: empty not in windows() and len(windows()) == 1, timeout=10_000)
    reopened = windows()[0]
    assert list(reopened.document.store.assets) == ["1ATP"]
    assert reopened.document.path == path and not reopened.document.modified
    assert reopened.size().width() == 700
    docked = [d for d in reopened.docks if d.widget().tool_id == PHARMACOPHORES_ID]
    assert [d.objectName() for d in docked] == [uid]
    qtbot.wait(50)
    assert not reopened.document.modified


def test_closing_with_unsaved_changes_asks(viewer, monkeypatch) -> None:
    _add(viewer.document.store)
    answers = [QMessageBox.StandardButton.Cancel, QMessageBox.StandardButton.Discard]
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: answers.pop(0))
    assert not viewer.close() and viewer in windows()
    assert viewer.close() and viewer not in windows()


def test_an_unchanged_window_closes_without_asking(viewer, qtbot) -> None:
    assert viewer.close()
    assert viewer not in windows()


def test_new_window_keeps_its_own_document(viewer, runner) -> None:
    other = new_window(runner)
    _add(other.document.store)
    assert not viewer.document.store.assets and other.document.store.assets


def test_the_file_menu_shows_the_windows_own_entries_only_when_given(viewer) -> None:
    from PySide6.QtWidgets import QMenu

    from chemsuite.tools.macromolecule import common

    own = ("New Window", "Open Recent", "Save Session As…", "Close Window")
    alone, shared = QMenu(), QMenu()
    menubar._file(alone, viewer.panel, viewer.panel.commands)
    menubar._file(shared, viewer.panel, common.commands(viewer.host))  # as in a document
    assert all(t in [a.text() for a in alone.actions()] for t in own)
    assert not any(t in [a.text() for a in shared.actions()] for t in own)
