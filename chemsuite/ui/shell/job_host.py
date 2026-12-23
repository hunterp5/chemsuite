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
"""Running a window's work as jobs, the same way in every kind of window.

Work runs in the background (``JobRunner``); its progress shows in the status bar and the Jobs
window. A failure says so without blocking (details are one click away); long work that ends
while the window is not in front alerts it and posts a notification; cancelled per-row work
can keep what it finished. A *guarded* job's result is dropped when the window has moved on to
another document meanwhile.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from typing import Any

import shiboken6
from PySide6.QtCore import QEventLoop, QTimer
from PySide6.QtWidgets import QApplication, QProgressDialog, QWidget

from .error_report import details_of, show_error
from .jobs import QUEUED_LANES, QUICK, Job, JobRunner
from .jobs_ui import duration
from .settings_hub import settings_hub

log = logging.getLogger(__name__)

NOTIFY_AFTER_S = 30  # a background job this long gets a "done" notice

#: run(label, work, on_done, ...) as a callable: what panels and searchers are handed
Run = Callable[..., Job]


class JobHost:
    """The jobs of one document.

    *current* names what results apply to (the window's document): a guarded job whose
    *current* changed meanwhile is not applied. *name* is the document's name, shown with each
    job; *message* shows a line in the window's status bar.

    *window* owns the jobs: they end with it. The Protein Viewer's owner is never shown and has no
    *message*: the viewer's window is the *front* (:meth:`attach`), which shows the messages and
    has the failure boxes, progress dialogs and alerts over it. With no front the last message
    waits for the next one.
    """

    def __init__(
        self,
        window: QWidget,
        runner: JobRunner,
        *,
        current: Callable[[], object],
        name: Callable[[], str],
        message: Callable[[str, int], None] | None,
    ) -> None:
        self.window = window
        self.runner = runner
        self._current = current
        self._name = name
        self._message = message
        self._front: QWidget | None = window if message is not None else None
        #: the last message no front was there to show, and what was current then
        self._waiting: tuple[str, object] | None = None
        #: the last failure's box (kept so it is not deleted while shown)
        self.failure_box: QWidget | None = None
        #: the job whose result is being used just now, so an edit can be traced to it
        self.applying: Job | None = None
        self._watchers: list[Callable[[Job], None]] = []

    # -- the window that reports ---------------------------------------------------------------
    def attach(self, front: QWidget, message: Callable[[str, int], None]) -> None:
        """*front* reports these jobs from now on, *message* showing a line at its foot (the
        last one that found no front at once, if its document is still there)."""
        self._front, self._message = front, message
        waiting, self._waiting = self._waiting, None
        if waiting is not None and waiting[1] is self._current():
            message(waiting[0], 0)

    def detach(self, front: QWidget) -> None:
        """*front* is closing; its jobs go on (a later front may have taken over already)."""
        if self._front is front:
            self._front = self._message = None

    def message(self, text: str, ms: int) -> None:
        """Show *text* in the front's status bar for *ms*, or keep it for the next front."""
        if self._message is not None:
            self._message(text, ms)
        else:
            self._waiting = (text, self._current())

    def run(
        self,
        label: str,
        work: Callable[[Job], Any],
        on_done: Callable[[Any], None],
        *,
        wait: bool = False,
        lane: str = QUICK,
        guard: bool = False,
        keep_partial: bool = False,
        counted: bool = False,
    ) -> Job:
        """Run *work* in the background; *on_done* gets its result on the GUI thread.

        *wait* blocks (with a progress dialog) until the job ends, for callers that need the
        outcome now, such as Save from the close prompt. With *guard*, the result is dropped
        if the window has moved on to another document meanwhile. With *keep_partial*, a
        cancelled job's ``Cancelled(partial)`` still reaches *on_done*. With *counted*, the
        status bar shows the job's progress as a count (see :attr:`Job.counted`).
        """
        current = self._current()
        job = self.runner.submit(label, work, lane=lane, owner=self.window, document=self._name())
        job.counted = counted

        def use(result: Any) -> None:
            before, self.applying = self.applying, job
            try:
                on_done(result)
            finally:
                self.applying = before

        def finished(result: Any) -> None:
            if not self.alive():
                log.info("dropping the result of %r: its window is closed", label)
                job.set_summary("Not applied: the window was closed")
                return
            if guard and self._current() is not current:
                log.info("dropping the result of %r: its document is gone", label)
                job.set_summary("Not applied: the document was closed")
                return
            use(result)
            if job.lane in QUEUED_LANES and job.elapsed > NOTIFY_AFTER_S:
                # the result itself where the job gave one: "done" would wipe it out
                self.message(job.summary or f"{label.rstrip('…')}: done", 8000)
                self.notify_unseen(job, job.summary or "Done")

        job.finished.connect(finished)
        if lane in QUEUED_LANES:
            job.failed.connect(lambda err: self.alive() and self.report_failure(job, err))
        else:
            job.failed.connect(lambda err: self.alive() and self.show_error(label, err))

        def cancelled() -> None:
            if not self.alive():  # cancelled because its window closed
                return
            name = label.rstrip("…")
            if keep_partial and job.partial_result is not None:
                if guard and self._current() is not current:
                    job.set_summary("Cancelled; partial results not applied: document closed")
                    return
                use(job.partial_result)  # writes what was finished before the cancel
                kept = job.summary or "kept the finished rows"
                job.set_summary(f"Cancelled, partial results kept: {kept}")
                self.message(f"Cancelled: {name}; partial results kept", 6000)
            else:
                self.message(f"Cancelled: {name}", 3000)

        job.cancelled.connect(cancelled)
        for watcher in tuple(self._watchers):
            watcher(job)
        if wait:
            self.wait_for(job)
        return job

    def watch(self, watcher: Callable[[Job], None]) -> Callable[[], None]:
        """Call *watcher* with every job started from now on (a macro waits for its step's);
        returns the function that stops it. The job's own outcome is dealt with before
        anything the watcher connects to it."""
        self._watchers.append(watcher)
        return lambda: self._watchers.remove(watcher)

    def alive(self) -> bool:
        """Whether the window is still there: a job's outcome can arrive after it closed (the
        close cancels the window's jobs, and the cancel is delivered later)."""
        return shiboken6.isValid(self.window)

    def face(self) -> QWidget:
        """Where the jobs' boxes and alerts appear: the front while it is open, else the
        window that owns them."""
        front = self._front
        return front if front is not None and shiboken6.isValid(front) else self.window

    def wait_for(self, job: Job) -> None:
        """Block, with a progress dialog that can cancel, until *job* ends."""
        dialog = QProgressDialog(job.title, "Cancel", 0, 0, self.face())
        dialog.setWindowTitle("chemsuite")
        dialog.setMinimumDuration(400)
        dialog.setAutoClose(False)
        dialog.setAutoReset(False)
        dialog.setModal(True)
        timer = QTimer(dialog)

        def poll() -> None:
            done, total = job.progress
            if total:
                dialog.setMaximum(1000)
                dialog.setValue(int(1000 * min(done, total) / total))

        timer.timeout.connect(poll)
        timer.start(100)
        dialog.canceled.connect(job.cancel)
        loop = QEventLoop()
        job.done.connect(timer.stop)
        job.done.connect(dialog.close)
        job.done.connect(loop.quit)
        if job.running:  # `done` is delivered on this thread, so it cannot be missed
            loop.exec()
        dialog.deleteLater()

    def notify_unseen(self, job: Job, outcome: str) -> None:
        """A long job ended while the window was not in front (or was closed): alert the dock or
        taskbar and, unless Settings ▸ General turns it off, post a desktop notification."""
        face = self.face().window()
        if self._front is not None and face.isActiveWindow():
            return
        QApplication.alert(face)
        if settings_hub().settings.jobs.notify:
            from .notify import notify

            where = f" ({job.document})" if job.document else ""
            notify(f"{job.name}{where}", f"{outcome} after {duration(job.elapsed)}")

    def report_failure(self, job: Job, error: BaseException) -> None:
        """A background job failed: say so without blocking; details are one click away."""
        if job.elapsed > NOTIFY_AFTER_S:
            self.notify_unseen(job, f"Failed: {error}" if str(error) else "Failed")
        self.message(f"{job.title.rstrip('…')} failed: {error}", 10000)
        self.failure_box = show_error(
            self.face(),
            f"{job.title.rstrip('…')} failed.",
            str(error) or type(error).__name__,
            job.error_text,
        )

    def show_error(self, label: str, error: BaseException) -> None:
        self.failure_box = show_error(
            self.face(),
            f"{label.rstrip('…')} failed.",
            str(error) or type(error).__name__,
            details_of(error),
        )
