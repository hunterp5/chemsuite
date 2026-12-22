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

"""A window's jobs: their outcomes in its status bar, and none once it is gone."""

from __future__ import annotations

import threading

import pytest
from PySide6.QtWidgets import QWidget

from chemsuite.app.shell.job_host import JobHost
from chemsuite.app.shell.jobs import QUEUE, JobRunner
from chemsuite.core.jobs import check
from tests.gui import destroy_now


@pytest.fixture
def runner(qapp):
    r = JobRunner(threads=2)
    yield r
    r.shutdown()


def _spin(started: threading.Event):
    def work(job):
        started.set()
        while True:
            check(job.cancel_token)

    return work


def _host(runner: JobRunner):
    window = QWidget()
    shown: list[str] = []

    def message(text: str, ms: int) -> None:
        window.setWindowTitle(text)  # raises once the window is deleted, as a status bar does
        shown.append(text)

    host = JobHost(window, runner, current=lambda: None, name=lambda: "", message=message)
    return window, host, shown


def test_a_cancelled_job_says_so(qtbot, runner: JobRunner) -> None:
    window, host, shown = _host(runner)
    started = threading.Event()
    job = host.run("Spin…", _spin(started), lambda result: None)
    started.wait(5)
    with qtbot.waitSignal(job.done, timeout=5000):
        job.cancel()
    assert shown == ["Cancelled: Spin"]
    destroy_now(window)


def test_a_job_that_ends_after_its_window_closed_reports_nothing(qtbot, runner) -> None:
    window, host, shown = _host(runner)
    started = threading.Event()
    applied: list[object] = []
    cancelled = host.run("Spin…", _spin(started), applied.append)
    started.wait(5)
    finished = host.run("Quick…", lambda job: 1, applied.append)
    failed = host.run("Bad…", lambda job: 1 / 0, applied.append)
    destroy_now(window)  # before any outcome is delivered
    cancelled.cancel()
    for job in (cancelled, finished, failed):
        if job.running:
            qtbot.waitSignal(job.done, timeout=5000).wait()
    qtbot.wait(50)
    assert shown == [] and applied == []


def test_another_applications_jobs_report_to_its_front(qtbot, runner, monkeypatch) -> None:
    from chemsuite.app.shell import job_host
    from chemsuite.app.shell.jobs import VIEWER

    window, table, table_said = _host(runner)
    viewer, said = QWidget(), []
    parents: list[QWidget] = []
    monkeypatch.setattr(job_host, "show_error", lambda parent, *args: parents.append(parent))
    host = table.for_app(VIEWER)
    assert table.for_app(VIEWER) is host and host.runner is not runner
    assert host.runner is runner.for_app(VIEWER) and host.runner.origin == VIEWER
    host.attach(viewer, lambda text, ms: said.append(text))
    job = host.run("Bad…", lambda job: 1 / 0, lambda result: None, lane=QUEUE)
    assert job.owner is window  # the document still owns it
    qtbot.waitSignal(job.done, timeout=5000).wait()
    assert parents == [viewer] and said == ["Bad failed: division by zero"]
    assert table_said == []  # never in the table's window
    host.detach(viewer)
    destroy_now(viewer)  # closed: boxes go over the window that owns the jobs
    assert host.face() is window
    host.message("Docked 3 ligands", 1000)
    assert table_said == []
    again, later = QWidget(), []
    host.attach(again, lambda text, ms: later.append(text))
    assert later == ["Docked 3 ligands"]  # it waited for the viewer to open again
    destroy_now(again)
    destroy_now(window)


def test_a_message_that_waited_goes_with_its_document(runner) -> None:
    from chemsuite.app.shell.jobs import VIEWER

    window, open_now, later = QWidget(), [object()], []
    table = JobHost(window, runner, current=lambda: open_now[0], name=lambda: "",
                    message=lambda text, ms: None)  # fmt: skip
    host = table.for_app(VIEWER)
    host.message("Docked 3 ligands", 1000)
    open_now[0] = object()  # File ▸ Close, then another document in the same window
    host.attach(window, lambda text, ms: later.append(text))
    assert later == []
    destroy_now(window)


def test_a_long_jobs_result_is_not_wiped_out_by_done(qtbot, runner, monkeypatch) -> None:
    from chemsuite.app.shell import job_host

    monkeypatch.setattr(job_host, "NOTIFY_AFTER_S", -1)
    window, host, shown = _host(runner)
    monkeypatch.setattr(host, "notify_unseen", lambda *args: None)
    holder = []
    job = host.run("Dock…", lambda job: 1, lambda r: holder[0].set_summary("Docked 3"), lane=QUEUE)
    holder.append(job)
    qtbot.waitSignal(job.done, timeout=5000).wait()
    plain = host.run("Fit…", lambda job: 1, lambda r: None, lane=QUEUE)
    qtbot.waitSignal(plain.done, timeout=5000).wait()
    assert shown == ["Docked 3", "Fit: done"]
    destroy_now(window)
