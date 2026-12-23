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

"""The Protein Viewer's own jobs, status bar and Log, apart from the table window's."""

from __future__ import annotations

import threading

import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest

from chemsuite.apps.viewer.commands.window import say
from chemsuite.core.jobs import check
from chemsuite.ui.shell import quitting
from chemsuite.ui.shell.jobs import FAILED, QUEUE, RUNNING
from chemsuite.ui.shell.log_window import JOBS, log_window
from tests.both_apps import viewer_context
from tests.gui import gui

pytestmark = gui


@pytest.fixture
def viewer(window):
    return viewer_context(window).open().panel


def _spin(job):
    while True:
        check(job.cancel_token)


def test_the_viewers_work_reports_only_in_the_viewer(window, viewer, qtbot) -> None:
    ctx = viewer_context(window)
    assert viewer.jobs is ctx.jobs  # what the app's own way of opening it handed the panel
    release = threading.Event()
    job = ctx.run("Docking 3 ligands…", lambda job: release.wait(10),
                  lambda result: say(ctx, "Docked 3 ligands"))  # fmt: skip
    table_job = window.jobs.run("Descriptors…", lambda job: release.wait(10),
                                lambda result: None, lane=QUEUE)  # fmt: skip
    qtbot.waitUntil(lambda: job.state == table_job.state == RUNNING, timeout=5000)
    viewer.jobs_indicator.refresh()
    window.jobs_indicator.refresh()
    assert viewer.status.jobs.button.text() == "Docking 3 ligands…"
    assert window.jobs_indicator.button.text() == "Descriptors…"
    release.set()
    qtbot.waitUntil(lambda: not job.running and not table_job.running, timeout=5000)
    assert viewer.status.text() == job.summary == "Docked 3 ligands"  # and the Log's Result
    assert "Dock" not in window.statusBar().currentMessage()


def test_log_is_the_button_after_sequence(window, viewer, qtbot) -> None:
    bar = viewer.menu_bar
    ctx = viewer_context(window)
    failed = ctx.run("Docking…", lambda job: 1 / 0, lambda result: None)
    qtbot.waitUntil(lambda: failed.state == FAILED, timeout=5000)
    ctx.jobs.failure_box.close()
    if bar.isNativeMenuBar():  # macOS: Sequence, then a Window menu holding Log
        assert [a.text() for a in bar.actions()][-2:] == ["Sequence", "Window"]
        bar.actions()[-1].menu().actions()[0].trigger()
    else:
        row = bar.cornerWidget(Qt.Corner.TopRightCorner).layout()
        sequence, log_button = (row.itemAt(i).widget() for i in range(row.count()))
        assert sequence.text() == "Sequence" and sequence.menu() is bar.sequence
        assert log_button is bar.log_button and log_button.text() == "Log"
        assert log_button.state() == "failed"
        assert window.log_button.state() == ""  # the table's button says nothing of it
        log_button.click()
        assert log_button.state() == ""  # seen
    log = log_window(ctx.jobs.runner)
    assert log.isVisible() and log.windowTitle() == "Protein Viewer Log"
    assert log.tabs.currentIndex() == JOBS
    assert failed in log.jobs.ordered() and failed not in window.jobs.runner.jobs
    log.close()


def test_closing_the_table_leaves_the_viewers_jobs_running(window, viewer, qtbot) -> None:
    ctx = viewer_context(window)
    running = ctx.run("Docking…", _spin, lambda result: None)
    qtbot.waitUntil(lambda: running.state == RUNNING, timeout=5000)
    assert quitting.jobs_question(window.jobs.runner, window, last=False) is None
    window._stop_work()
    qtbot.wait(50)
    assert running.state == RUNNING
    running.cancel()
    qtbot.waitUntil(lambda: not running.running, timeout=5000)


def test_the_sequence_menus_shortcut_works_with_the_menu_closed(viewer, qtbot) -> None:
    host = viewer.window()
    host.activateWindow()
    qtbot.waitUntil(host.isActiveWindow, timeout=5000)
    assert not viewer.sequence_shown()
    QTest.keyClick(host, Qt.Key.Key_L, Qt.KeyboardModifier.ControlModifier
                   | Qt.KeyboardModifier.ShiftModifier)  # fmt: skip
    qtbot.waitUntil(viewer.sequence_shown, timeout=5000)
