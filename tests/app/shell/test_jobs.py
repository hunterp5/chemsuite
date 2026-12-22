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

from __future__ import annotations

import threading
import time

import pytest

from chemsuite.app.shell.jobs import RUNNING, JobRunner
from chemsuite.core.jobs import check


@pytest.fixture
def runner(qapp):
    r = JobRunner(threads=2)
    yield r
    r.shutdown()


def test_signals_arrive_on_the_gui_thread(qtbot, runner: JobRunner) -> None:
    gui = threading.get_ident()
    seen: list[tuple[str, object, bool]] = []

    def work(job):
        for i in range(3):
            job.emit_partial(i)
            job.report(i + 1, 3)
        return "ok"

    job = runner.submit("t", work)
    job.partial.connect(lambda v: seen.append(("partial", v, threading.get_ident() == gui)))
    job.finished.connect(lambda v: seen.append(("finished", v, threading.get_ident() == gui)))
    with qtbot.waitSignal(job.done, timeout=5000):
        pass
    assert seen == [
        ("partial", 0, True),
        ("partial", 1, True),
        ("partial", 2, True),
        ("finished", "ok", True),
    ]
    assert job.progress == (3, 3) and not job.running
    assert runner.active_jobs == []


def test_failure_and_cancel(qtbot, runner: JobRunner) -> None:
    errors: list[BaseException] = []
    job = runner.submit("bad", lambda job: 1 / 0)
    job.failed.connect(errors.append)
    with qtbot.waitSignal(job.done, timeout=5000):
        pass
    assert isinstance(errors[0], ZeroDivisionError)

    started = threading.Event()

    def spin(job):
        started.set()
        while True:
            check(job.cancel_token)

    job = runner.submit("spin", spin)
    started.wait(5)
    with qtbot.waitSignal(job.cancelled, timeout=5000):
        job.cancel()


def _gate():
    """A job function that waits until released, and the event that releases it."""
    release = threading.Event()

    def work(job):
        while not release.wait(0.01):
            check(job.cancel_token)
        return job.title

    return work, release


def test_queue_runs_one_at_a_time_in_order(qtbot, runner: JobRunner) -> None:
    from chemsuite.app.shell.jobs import QUEUE, QUEUED, RUNNING

    order: list[str] = []
    work, release = _gate()
    first = runner.submit("first", work, lane=QUEUE)
    second = runner.submit("second", lambda job: order.append("second"), lane=QUEUE)
    third = runner.submit("third", lambda job: order.append("third"), lane=QUEUE)
    qtbot.waitUntil(lambda: first.state == RUNNING, timeout=5000)
    assert second.state == QUEUED and third.state == QUEUED
    assert runner.queued_jobs == [second, third]
    assert runner.move(third, -1)
    assert runner.queued_jobs == [third, second]
    assert not runner.move(third, -1)  # already first
    release.set()
    qtbot.waitUntil(lambda: not second.running, timeout=5000)
    assert order == ["third", "second"]
    assert runner.active_jobs == []


def test_cancel_queued_job_ends_it_without_running(qtbot, runner: JobRunner) -> None:
    from chemsuite.app.shell.jobs import CANCELLED, QUEUE, RUNNING

    ran: list[bool] = []
    work, release = _gate()
    first = runner.submit("first", work, lane=QUEUE)
    second = runner.submit("second", lambda job: ran.append(True), lane=QUEUE)
    qtbot.waitUntil(lambda: first.state == RUNNING, timeout=5000)
    with qtbot.waitSignal(second.cancelled, timeout=1000):
        second.cancel()
    assert second.state == CANCELLED and runner.queued_jobs == []
    release.set()
    qtbot.waitUntil(lambda: not first.running, timeout=5000)
    assert ran == []


def test_quick_lane_does_not_wait_for_the_queue(qtbot, runner: JobRunner) -> None:
    from chemsuite.app.shell.jobs import FINISHED, QUEUE, QUICK

    work, release = _gate()
    heavy = runner.submit("heavy", work, lane=QUEUE)
    quick = runner.submit("quick", lambda job: 42, lane=QUICK)
    qtbot.waitUntil(lambda: quick.state == FINISHED, timeout=5000)
    assert heavy.running
    release.set()
    qtbot.waitUntil(lambda: not heavy.running, timeout=5000)


def test_long_lane_runs_beside_the_queue_one_at_a_time(qtbot, runner: JobRunner) -> None:
    from chemsuite.app.shell.jobs import FINISHED, LONG, QUEUE, QUEUED

    long_work, long_release = _gate()
    first = runner.submit("md", long_work, lane=LONG)
    second = runner.submit("md 2", lambda job: "second", lane=LONG)
    qtbot.waitUntil(lambda: first.state == RUNNING, timeout=5000)
    heavy = runner.submit("descriptors", lambda job: 1, lane=QUEUE)
    qtbot.waitUntil(lambda: heavy.state == FINISHED, timeout=5000)  # never waits for MD
    assert first.running and second.state == QUEUED
    long_release.set()
    qtbot.waitUntil(lambda: second.state == FINISHED, timeout=5000)


def test_a_job_moves_only_within_its_lane(qtbot, runner: JobRunner) -> None:
    from chemsuite.app.shell.jobs import LONG, QUEUE

    queue_work, queue_release = _gate()
    long_work, long_release = _gate()
    busy = runner.submit("busy", queue_work, lane=QUEUE)
    busy_long = runner.submit("busy md", long_work, lane=LONG)
    qtbot.waitUntil(lambda: busy.state == RUNNING and busy_long.state == RUNNING, timeout=5000)
    a = runner.submit("a", lambda job: None, lane=QUEUE)
    md = runner.submit("md", lambda job: None, lane=LONG)
    b = runner.submit("b", lambda job: None, lane=QUEUE)
    assert runner.move(b, -1)  # past "a", over the MD run between them
    assert runner.queued_jobs == [b, a, md]
    assert not runner.move(md, -1)  # first of its own lane
    queue_release.set()
    long_release.set()
    qtbot.waitUntil(lambda: runner.active_jobs == [], timeout=5000)


def test_an_unknown_lane_is_refused(runner: JobRunner) -> None:
    with pytest.raises(ValueError, match="lane"):
        runner.submit("lost", lambda job: None, lane="slow")


def test_failure_keeps_traceback_and_cancel_all_by_owner(qtbot, runner: JobRunner) -> None:
    from chemsuite.app.shell.jobs import FAILED, QUEUE

    def broken(job):
        raise ValueError("no structures")

    job = runner.submit("broken", broken, lane=QUEUE)
    qtbot.waitUntil(lambda: job.state == FAILED, timeout=5000)
    assert "ValueError: no structures" in job.error_text
    assert job.elapsed >= 0 and job.started_at is not None

    a, b = object(), object()
    work, release = _gate()
    mine = runner.submit("mine", work, lane=QUEUE, owner=a)
    other = runner.submit("other", lambda job: None, lane=QUEUE, owner=b)
    assert runner.jobs_of(a) == [mine]
    runner.cancel_all(owner=a)
    qtbot.waitUntil(lambda: not other.running, timeout=5000)
    assert mine.state == "cancelled" and other.state == "finished"
    runner.clear_finished()
    assert runner.jobs == []


def test_keep_awake_follows_the_queue(qtbot, qapp, monkeypatch) -> None:
    from chemsuite.app.shell.jobs import LONG, QUEUE
    from chemsuite.core.jobs import awake

    calls: list[bool] = []
    monkeypatch.setattr(awake.KeepAwake, "_start", lambda self: calls.append(True))
    monkeypatch.setattr(awake.KeepAwake, "_stop", lambda self: calls.append(False))
    runner = JobRunner(keep_awake=True)
    try:
        work, release = _gate()
        job = runner.submit("long", work, lane=QUEUE)
        runner.submit("quick", lambda job: None)  # the quick lane does not hold it
        assert calls == [True]
        release.set()
        qtbot.waitUntil(lambda: not job.running, timeout=5000)
        assert calls == [True, False]
        work, release = _gate()
        md = runner.submit("md", work, lane=LONG)  # a run of hours holds it too
        assert calls == [True, False, True]
        release.set()
        qtbot.waitUntil(lambda: not md.running, timeout=5000)
        assert calls == [True, False, True, False]
    finally:
        runner.shutdown()


def test_shutdown_is_clean_when_jobs_see_their_cancel(qtbot) -> None:
    runner = JobRunner()
    work, _release = _gate()
    job = runner.submit("waits", work)
    qtbot.waitUntil(lambda: job.state == RUNNING, timeout=5000)
    assert runner.shutdown() is True


def test_shutdown_does_not_wait_for_a_job_that_ignores_cancel(qtbot) -> None:
    runner = JobRunner()
    release = threading.Event()
    job = runner.submit("deaf", lambda job: release.wait(30))
    qtbot.waitUntil(lambda: job.state == RUNNING, timeout=5000)
    start = time.monotonic()
    try:
        assert runner.shutdown(timeout_ms=300) is False
        assert time.monotonic() - start < 3
    finally:
        release.set()


def test_idle_worker_processes_end_and_come_back(qtbot, runner: JobRunner) -> None:
    """Workers hold their imports and models while they live: they end once nothing has run
    for a while, and the next job starts new ones."""
    from chemsuite.app.shell import jobs

    runner._pool_workers = 1
    job = runner.submit("t", lambda job: runner.process_pool())
    with qtbot.waitSignal(job.done, timeout=5000):
        pass
    first = runner.process_pool()
    wide = runner.wide_process()
    start = runner._idle_since
    assert start is not None
    assert runner.end_idle_workers(start + jobs.POOL_IDLE_S - 1) == []
    assert runner.end_idle_workers(start + jobs.POOL_IDLE_S) == ["pool"]
    state = (runner._busy(), runner._idle_since == start, runner._wide is wide)
    ended = runner.end_idle_workers(start + jobs.WIDE_IDLE_S)
    # intermittent on the macOS and Windows runners: say which condition held it
    assert ended == ["wide"], f"busy, same idle start, same wide: {state}"
    assert first._shutdown_thread and wide._shutdown_thread
    assert not runner._idle_check.isActive()
    job = runner.submit("t", lambda job: runner.process_pool())
    with qtbot.waitSignal(job.done, timeout=5000):
        pass
    assert job.state == jobs.FINISHED and runner.process_pool() is not first


def test_workers_never_end_while_a_job_runs_or_waits(qtbot, runner: JobRunner) -> None:
    from chemsuite.app.shell import jobs

    runner._pool_workers = 1
    pool = runner.process_pool()
    release = threading.Event()
    job = runner.submit("t", lambda job: release.wait(5), lane=jobs.QUEUE)
    waiting = runner.submit("u", lambda job: None, lane=jobs.QUEUE)
    later = time.monotonic() + jobs.WIDE_IDLE_S * 2
    assert runner.end_idle_workers(later) == []
    release.set()
    with qtbot.waitSignal(waiting.done, timeout=5000):
        pass
    assert job.state == waiting.state == jobs.FINISHED
    assert runner.process_pool() is pool
    assert runner.end_idle_workers(later) == ["pool"]


def test_each_application_queues_on_its_own(qtbot, runner: JobRunner) -> None:
    from chemsuite.app.shell.jobs import QUEUE, TABLE, VIEWER

    viewer = runner.for_app(VIEWER)
    assert viewer is runner.for_app(VIEWER) and viewer.for_app(TABLE) is runner
    assert runner.runners() == viewer.runners() == [runner, viewer]
    work, release = _gate()
    descriptors = runner.submit("descriptors", work, lane=QUEUE)
    docking = viewer.submit("docking", work, lane=QUEUE)  # does not wait for the table's queue
    qtbot.waitUntil(lambda: descriptors.state == docking.state == RUNNING, timeout=5000)
    assert runner.jobs == [descriptors] and viewer.jobs == [docking]
    assert runner.origin_of(docking.id) == VIEWER and viewer.origin_of(descriptors.id) == TABLE
    release.set()
    qtbot.waitUntil(lambda: not descriptors.running and not docking.running, timeout=5000)


def test_shutdown_stops_every_applications_jobs(qtbot, qapp) -> None:
    from chemsuite.app.shell.jobs import VIEWER
    from chemsuite.core.jobs import check

    runner = JobRunner(threads=2)

    def spin(job):
        while True:
            check(job.cancel_token)

    job = runner.for_app(VIEWER).submit("docking", spin)
    qtbot.waitUntil(lambda: job.state == RUNNING, timeout=5000)
    assert runner.shutdown()
    assert job.returned


def test_windows_stays_awake_until_the_last_runner_lets_go(monkeypatch) -> None:
    from chemsuite.core.jobs import awake

    states: list[int] = []
    monkeypatch.setattr(awake.sys, "platform", "win32")
    monkeypatch.setattr(awake, "_set_execution_state", states.append)
    monkeypatch.setattr(awake.KeepAwake, "_windows_holds", 0)
    table, viewer = awake.KeepAwake(), awake.KeepAwake()
    table.hold(True)
    viewer.hold(True)
    table.hold(False)
    assert len(states) == 1  # the viewer still holds it
    viewer.hold(False)
    assert states[1:] == [awake._ES_CONTINUOUS]
