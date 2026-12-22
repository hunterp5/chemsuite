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
"""Running core jobs off the GUI thread, in two lanes.

A job function receives its :class:`Job` and uses ``job.report(done, total)``,
``job.cancel_token`` and ``job.emit_partial(value)``. It runs on a worker thread (and may fan
out to the shared process pool); its result, partial results and errors are delivered back on
the GUI thread as Qt signals. Progress is polled rather than signalled, so a busy job can never
flood the event loop.

Lanes:

- ``QUEUE``: heavy work (descriptors, conformers, MMP, maps…) runs one job at a time, in the
  order queued. Queued jobs can be cancelled or moved before they start, and the computer is
  kept awake while any is waiting or running.
- ``LONG``: a run of hours (molecular dynamics) runs one at a time in a queue of its own,
  beside ``QUEUE``, so the rest of the app's heavy work does not wait for it to end. It keeps
  the computer awake too.
- ``QUICK``: short or interactive work (opening files, a panel's statistics) starts at once on
  a small thread pool, never waiting behind the queue.

Each application of the suite (the table, the Protein Viewer) has a runner of its own: its own
lanes, worker processes and history, so neither waits for the other or lists the other's work.
While they share a process, :meth:`JobRunner.for_app` makes the others beside the first, which
stops them all on the way out.
"""

from __future__ import annotations

import itertools
import logging
import threading
import time
import traceback
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from typing import Any

from PySide6.QtCore import QObject, QRunnable, QThread, QThreadPool, QTimer, Signal, Slot

from chemsuite.core.jobs import Cancelled, CancelToken, children
from chemsuite.core.jobs.awake import KeepAwake
from chemsuite.core.jobs.parallel import default_workers, process_pool, stop_pool
from chemsuite.core.logbook import in_job

log = logging.getLogger(__name__)

QUEUE, QUICK, LONG = "queue", "quick", "long"
#: the lanes whose jobs wait their turn, one at a time each
QUEUED_LANES = (QUEUE, LONG)
#: the suite's applications, each with a runner of its own (the owner stays the document)
TABLE, VIEWER = "table", "viewer"
QUEUED, RUNNING, FINISHED, FAILED, CANCELLED = (
    "queued",
    "running",
    "finished",
    "failed",
    "cancelled",
)
ENDED = (FINISHED, FAILED, CANCELLED)
HISTORY_LIMIT = 200  # ended jobs kept for the Log window's Jobs tab
#: seconds with no job running or queued before the shared worker processes end, giving
#: their memory back (the next job starts them again in a second or two)
POOL_IDLE_S = 60.0
#: the same for the one many-threaded worker (wide_process), longer: what numba compiled
#: in it is lost with it
WIDE_IDLE_S = 300.0
#: how often an idle runner looks at its worker processes (ms)
_IDLE_CHECK_MS = 10_000

_ids = itertools.count(1)


class Job(QObject):
    """Public signals are always emitted on the GUI thread (the thread that owns the job).

    The worker emits the private ``_worker_*`` signals; they arrive at the job's own slots by
    queued connection and are re-emitted from there. Connecting plain callables directly to a
    signal emitted on a worker thread would run them on that thread in PySide6.
    """

    finished = Signal(object)
    failed = Signal(object)  # the exception
    cancelled = Signal()
    partial = Signal(object)
    done = Signal()  # after any of finished / failed / cancelled
    changed = Signal()  # state, summary or position changed

    _worker_started = Signal()
    _worker_partial = Signal(object)
    _worker_end = Signal(str, object, object)  # outcome, value, the work function (carried)

    def __init__(
        self,
        title: str,
        parent: QObject | None = None,
        *,
        lane: str = QUICK,
        owner: object = None,
        document: str = "",
    ) -> None:
        super().__init__(parent)
        self.id = next(_ids)
        self.title = title
        self.lane = lane
        self.owner = owner  # what the job belongs to (a window); its jobs end with it
        self.document = document
        #: work nobody asked for (made ahead for a view): closing the document cancels it
        #: without asking
        self.background = False
        self.state = QUEUED
        self.queued_at = time.monotonic()
        self.started_at: float | None = None
        self.ended_at: float | None = None
        #: the progress counts things the user knows (molecules, rows, ligands), so the status
        #: bar shows them ("Predicting pKa… (120/500)"); otherwise only the title
        self.counted = False
        self.summary = ""  # one line about the result ("Added 3 columns")
        self.error_text = ""  # the traceback of a failure
        #: what a cancelled job finished before stopping (see ``Cancelled.partial``), or None
        self.partial_result: Any = None
        self.cancel_token = CancelToken()
        #: set on the worker thread when the work function returns (the state follows later,
        #: on the GUI thread): what shutdown reads to name a job that is really stuck
        self.returned = False
        self._lock = threading.Lock()
        self._progress = (0, 0)
        self._worker_started.connect(self._on_started)
        self._worker_partial.connect(self._on_partial)
        self._worker_end.connect(self._on_end)

    # called from the worker thread ----------------------------------------------------------
    def report(self, done: int, total: int) -> None:
        with self._lock:
            self._progress = (int(done), int(total))

    def emit_partial(self, value: Any) -> None:
        self._worker_partial.emit(value)

    # relayed onto the GUI thread ------------------------------------------------------------
    @Slot()
    def _on_started(self) -> None:
        if self.state == QUEUED:
            self.state = RUNNING
            self.started_at = time.monotonic()
            log.info("started: %s", self.name, extra={"job": self.id})
            self.changed.emit()

    @Slot(object)
    def _on_partial(self, value: Any) -> None:
        if self.running:
            self.partial.emit(value)

    @Slot(str, object, object)
    def _on_end(self, outcome: str, value: Any, carried: list | None = None) -> None:
        if carried:
            carried.clear()  # release the work function here, on the GUI thread (see _Runnable)
        if self.state in ENDED:
            return
        self.state = outcome
        self.ended_at = time.monotonic()
        if outcome == FINISHED:
            log.info("finished in %.1f s: %s", self.elapsed, self.name, extra={"job": self.id})
            self.finished.emit(value)
        elif outcome == FAILED:
            log.error(  # the traceback goes with the record (the Log window's details)
                "failed: %s: %s",
                self.name,
                value,
                exc_info=value if isinstance(value, BaseException) else None,
                extra={"job": self.id},
            )
            self.failed.emit(value)
        else:
            self.partial_result = value
            log.info(
                "cancelled%s: %s",
                " with partial results" if value is not None else "",
                self.name,
                extra={"job": self.id},
            )
            self.cancelled.emit()
        self.done.emit()
        self.changed.emit()

    # called from the GUI thread -------------------------------------------------------------
    @property
    def name(self) -> str:
        """The title without a trailing ellipsis, for messages."""
        return self.title.rstrip("…").rstrip()

    @property
    def running(self) -> bool:
        """Not ended yet: queued or running."""
        return self.state not in ENDED

    @property
    def cancelling(self) -> bool:
        """Cancel was asked for but the work has not stopped yet."""
        return self.state == RUNNING and self.cancel_token.cancelled

    @property
    def progress(self) -> tuple[int, int]:
        with self._lock:
            return self._progress

    @property
    def elapsed(self) -> float:
        """Seconds spent running (0 while queued)."""
        if self.started_at is None:
            return 0.0
        return (self.ended_at or time.monotonic()) - self.started_at

    def set_summary(self, text: str) -> None:
        self.summary = text
        self.changed.emit()

    def cancel(self) -> None:
        self.cancel_token.cancel()
        runner = self.parent()
        if self.state == QUEUED and isinstance(runner, JobRunner):
            runner._drop_queued(self)
        else:
            self.changed.emit()  # show "Cancelling…" at once


class _Runnable(QRunnable):
    def __init__(self, job: Job, fn: Callable[[Job], Any]) -> None:
        super().__init__()
        self.setAutoDelete(True)
        self._job = job
        self._fn = fn

    def run(self) -> None:
        # The work function's closure may hold the last reference to a window or dialog. Python
        # would destroy it on this thread when the function is dropped, and Qt objects must die
        # on the GUI thread. So the function travels back in a list the GUI thread empties.
        job = self._job
        carried = [self._fn]
        self._fn = None
        outcome, value = CANCELLED, None
        if not job.cancel_token.cancelled:
            job._worker_started.emit()
            try:
                with in_job(job.id):  # what the work logs is the job's (the Log window)
                    value = carried[0](job)
                outcome = FINISHED
            except Cancelled as stopped:
                value = stopped.partial  # what was finished before the cancel, if anything
            except BaseException as err:  # noqa: BLE001 - top-level job handler; logged on end
                job.error_text = "".join(traceback.format_exception(err))
                outcome, value = FAILED, err
        job.returned = True
        job._worker_end.emit(outcome, value, carried)


class JobRunner(QObject):
    """Owns the worker threads, the job queue and the (lazily started) process pool of one
    application (*origin*: ``TABLE`` or ``VIEWER``)."""

    changed = Signal()  # a job was added, removed, moved or changed state

    def __init__(
        self,
        parent: QObject | None = None,
        *,
        threads: int = 3,
        keep_awake: bool = False,
        origin: str = TABLE,
    ) -> None:
        super().__init__(parent)
        self.origin = origin
        self._others: dict[str, JobRunner] = {}  # the other applications' (see for_app)
        self._threads = QThreadPool(self)
        self._threads.setMaxThreadCount(threads)
        #: each queued lane's one worker thread, its jobs waiting in order, and the one running
        self._lanes: dict[str, QThreadPool] = {}
        for lane in QUEUED_LANES:
            self._lanes[lane] = QThreadPool(self)
            self._lanes[lane].setMaxThreadCount(1)
        self._pool: ProcessPoolExecutor | None = None
        self._wide: ProcessPoolExecutor | None = None  # one worker, many threads (wide_process)
        self._pool_lock = threading.Lock()  # jobs on two threads may both want the pool first
        #: Settings ▸ General ▸ Processor cores, read on the GUI thread (see process_pool)
        self._pool_workers: int | None = None
        self._jobs: list[Job] = []  # every job not cleared, in the order submitted
        self._submitted: set[int] = set()  # every job's id, kept after it is cleared
        self._seen_failures: set[int] = set()
        self._waiting: list[tuple[Job, Callable[[Job], Any]]] = []  # every queued lane's
        self._current: dict[str, Job] = {}  # each queued lane's running job
        self._awake = KeepAwake() if keep_awake else None
        #: when the last job ended with nothing left to run (None: work is running or queued)
        self._idle_since: float | None = time.monotonic()
        self._idle_check = QTimer(self)
        self._idle_check.setInterval(_IDLE_CHECK_MS)
        self._idle_check.timeout.connect(self.end_idle_workers)

    # -- the suite's applications ----------------------------------------------------------------
    def _first(self) -> JobRunner:
        """The runner the others were made beside (this one, unless it is one of those)."""
        parent = self.parent()
        return parent if isinstance(parent, JobRunner) else self

    def for_app(self, origin: str) -> JobRunner:
        """The runner of application *origin*, made when first asked for."""
        first = self._first()
        if origin == first.origin:
            return first
        if origin not in first._others:
            first._others[origin] = JobRunner(
                first,
                threads=first._threads.maxThreadCount(),
                keep_awake=first._awake is not None,
                origin=origin,
            )
        return first._others[origin]

    def runners(self) -> list[JobRunner]:
        """Every application's runner in this process, for closing and quitting."""
        first = self._first()
        return [first, *first._others.values()]

    def process_pool(self) -> ProcessPoolExecutor:
        """The shared worker processes, started on first use (usually from a job's thread).

        The worker count comes from Settings, read on the GUI thread when a job is submitted:
        reading it here could create the settings hub on a worker thread, and the hub applies
        the theme to Qt widgets, which must only happen on the GUI thread.
        """
        with self._pool_lock:
            if self._pool is None:
                workers = self._pool_workers
                if workers is None and QThread.currentThread() is self.thread():
                    workers = self._configured_workers()
                self._pool = process_pool(workers or None)  # 0 or unknown: automatic
            return self._pool

    def wide_process(self) -> ProcessPoolExecutor:
        """One worker process whose numeric libraries (numba, BLAS) use as many threads as
        the shared pool has workers: for one multi-threaded task that holds Python's GIL
        (UMAP, t-SNE), which would freeze the window from a thread. Started on first use and
        kept, so what it compiles is compiled once."""
        with self._pool_lock:
            if self._wide is None:
                workers = self._pool_workers
                if workers is None and QThread.currentThread() is self.thread():
                    workers = self._configured_workers()
                self._wide = process_pool(1, threads=workers or default_workers())
            return self._wide

    @staticmethod
    def _configured_workers() -> int:
        from .settings_hub import settings_hub

        return settings_hub().settings.performance.max_workers

    # -- submitting ------------------------------------------------------------------------------
    def submit(
        self,
        title: str,
        fn: Callable[[Job], Any],
        *,
        lane: str = QUICK,
        owner: object = None,
        document: str = "",
    ) -> Job:
        if lane != QUICK and lane not in QUEUED_LANES:
            raise ValueError(f"No job lane {lane!r}")
        if self._pool is None and self._pool_workers is None:
            self._pool_workers = self._configured_workers()  # on the GUI thread, see process_pool
        self._idle_since = None
        job = Job(title, self, lane=lane, owner=owner, document=document)
        self._jobs.append(job)
        self._submitted.add(job.id)
        job.changed.connect(self.changed)
        job.done.connect(lambda: self._ended(job))
        log.info("queued (%s lane): %s", lane, job.name, extra={"job": job.id})
        if lane == QUICK:
            self._threads.start(_Runnable(job, fn))
        else:
            self._waiting.append((job, fn))
            self._pump()
        self._trim()
        self._update_awake()
        self.changed.emit()
        return job

    def _pump(self) -> None:
        for lane, threads in self._lanes.items():
            if lane in self._current:
                continue
            entry = next((e for e in self._waiting if e[0].lane == lane), None)
            if entry is not None:
                self._waiting.remove(entry)
                self._current[lane] = entry[0]
                threads.start(_Runnable(*entry))

    def _ended(self, job: Job) -> None:
        if self._current.get(job.lane) is job:
            del self._current[job.lane]
            self._pump()
        self._update_awake()
        if self._busy():
            self._idle_since = None
        else:
            self._idle_since = time.monotonic()
            self._idle_check.start()
        self.changed.emit()

    def _busy(self) -> bool:
        return bool(self._waiting) or any(job.running for job in self._jobs)

    # -- giving idle workers' memory back ------------------------------------------------------
    def end_idle_workers(self, now: float | None = None) -> list[str]:
        """End the worker processes that have had nothing to do for long enough
        (:data:`POOL_IDLE_S`, :data:`WIDE_IDLE_S`): they hold their imports and loaded models
        for as long as they live. Never while a job runs or waits, since a tool hands its job
        the pool when the job is submitted. Returns which ended ("pool", "wide")."""
        if self._busy() or self._idle_since is None:
            return []
        idle = (time.monotonic() if now is None else now) - self._idle_since
        ended: list[tuple[str, ProcessPoolExecutor]] = []
        with self._pool_lock:
            if self._pool is not None and idle >= POOL_IDLE_S:
                ended.append(("pool", self._pool))
                self._pool = None
                self._pool_workers = None  # read Settings again when they are next started
            if self._wide is not None and idle >= WIDE_IDLE_S:
                ended.append(("wide", self._wide))
                self._wide = None
            if self._pool is None and self._wide is None:
                self._idle_check.stop()
        for name, pool in ended:
            pool.shutdown(wait=False, cancel_futures=True)  # idle workers leave on their own
            log.info("ended idle worker processes (%s) after %.0f s", name, idle)
        return [name for name, _pool in ended]

    def _drop_queued(self, job: Job) -> None:
        """Cancel a job that has not started: it ends now, without running."""
        entry = next((e for e in self._waiting if e[0] is job), None)
        if entry is not None:
            self._waiting.remove(entry)
            job._on_end(CANCELLED, None, None)

    def _update_awake(self) -> None:
        if self._awake is not None:
            self._awake.hold(bool(self._current) or bool(self._waiting))

    def _trim(self) -> None:
        ended = [j for j in self._jobs if not j.running]
        for job in ended[: max(0, len(ended) - HISTORY_LIMIT)]:
            self._jobs.remove(job)

    # -- looking and managing --------------------------------------------------------------------
    @property
    def jobs(self) -> list[Job]:
        """Every job still listed: running, queued (in queue order), then ended ones."""
        return list(self._jobs)

    @property
    def queued_jobs(self) -> list[Job]:
        return [job for job, _fn in self._waiting]

    @property
    def active_jobs(self) -> list[Job]:
        return [job for job in self._jobs if job.running]

    def jobs_of(self, owner: object) -> list[Job]:
        return [job for job in self.active_jobs if job.owner is owner]

    def move(self, job: Job, delta: int) -> bool:
        """Move a queued job earlier (negative) or later in its lane's queue."""
        mine = [i for i, e in enumerate(self._waiting) if e[0].lane == job.lane]
        index = next((k for k, i in enumerate(mine) if self._waiting[i][0] is job), None)
        if index is None:
            return False
        target = max(0, min(len(mine) - 1, index + delta))
        if target == index:
            return False
        a, b = mine[index], mine[target]
        self._waiting.insert(b, self._waiting.pop(a))
        self.changed.emit()
        return True

    def remove(self, job: Job) -> None:
        """Forget an ended job (the Log window's Jobs tab)."""
        if not job.running and job in self._jobs:
            self._jobs.remove(job)
            self.changed.emit()

    def origin_of(self, job_id: int) -> str | None:
        """The application job *job_id* was started in (None: a job of none of them)."""
        return next((r.origin for r in self.runners() if job_id in r._submitted), None)

    def unseen_failures(self) -> int:
        """How many listed jobs failed since the failures were last looked at."""
        return sum(j.state == FAILED and j.id not in self._seen_failures for j in self._jobs)

    def acknowledge_failures(self) -> None:
        """The user has seen the failures (the Log window was shown)."""
        self._seen_failures |= {j.id for j in self._jobs if j.state == FAILED}
        self.changed.emit()

    def clear_finished(self) -> None:
        self._jobs = [job for job in self._jobs if job.running]
        self.changed.emit()

    def cancel_all(self, owner: object = None) -> None:
        """Cancel every job (or every job of *owner*); queued ones end at once."""
        for job in list(self.active_jobs):
            if owner is None or job.owner is owner:
                job.cancel()

    def shutdown(self, timeout_ms: int = 3000) -> bool:
        """Stop all work on the way out: cancel every job, give the threads *timeout_ms* in all
        to see it, then end the worker processes and external programs whatever they are doing.
        Every application's runner stops with the first one.

        Returns whether everything stopped. False means a job's thread is stuck in a call that
        never looks at its cancel token; the app then ends without waiting for it (see
        ``main.run_app``).
        """
        runners = self.runners()
        for runner in runners:  # all of them first: they stop side by side
            runner.cancel_all()
        deadline = time.monotonic() + timeout_ms / 1000
        stopped = [runner._stop(deadline) for runner in runners]
        children.stop_all()
        return all(stopped)

    def _stop(self, deadline: float) -> bool:
        """Wait for this runner's cancelled threads until *deadline*, then end its workers."""
        stopped = True
        for threads in (self._threads, *self._lanes.values()):
            left = max(0, int((deadline - time.monotonic()) * 1000))
            stopped = threads.waitForDone(left) and stopped
        if not stopped:
            stuck = [j.name for j in self.active_jobs if j.state == RUNNING and not j.returned]
            log.warning("still running at exit: %s", "; ".join(stuck) or "a job")
        for pool in (self._pool, self._wide):
            if pool is not None:
                stopped = stop_pool(pool) and stopped
        self._pool = self._wide = None
        if self._awake is not None:
            self._awake.hold(False)
        return stopped
