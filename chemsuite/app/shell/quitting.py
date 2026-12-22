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

"""Quitting: what closing a document window asks about running work, and what closes with
the last one.

- Closing a document window while others stay open asks only about that document's jobs.
- Closing the last one asks about every job the user started, from any window (the
  Protein Viewer's too), and
  names the background tasks that stop with them. Background work alone stops without asking.
- Once the last document window has closed, every other window (the Log, a Sketcher, tool
  windows) closes too and the app quits; ``main.run_app`` then stops whatever still runs.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import NamedTuple

from PySide6.QtCore import QCoreApplication, QObject, QTimer
from PySide6.QtWidgets import QApplication, QWidget

from . import ask
from .jobs import JobRunner


class _State:
    #: Set by ``main.run_app`` only: closing the last document window quits the app. Tests
    #: open and close windows freely without quitting the test application.
    with_last_window = False


state = _State()


def _count(n: int, word: str) -> str:
    return f"{n} {word}{'' if n == 1 else 's'}"


class Question(NamedTuple):
    """What to ask about running jobs: the question, what is running, the button's text."""

    text: str
    running: str
    action: str


def _question(jobs: int, whose: str, also: str, then: str) -> Question:
    one = jobs == 1
    return Question(
        f"Stop {'it' if one else 'them'} and {then}?",
        f"{_count(jobs, 'job')}{whose} {'is' if one else 'are'} still running or queued{also}.",
        f"Stop and {then.capitalize()}",
    )


def jobs_question(runner: JobRunner, owner: QObject, *, last: bool) -> Question | None:
    """What to ask before closing *owner*'s window, or None to close without asking.

    *last*: no other document window is open, so closing it quits the app.
    """
    if not (last and state.with_last_window):
        jobs = [j for r in runner.runners() for j in r.jobs_of(owner) if not j.background]
        if not jobs:
            return None
        return _question(len(jobs), " for this document", "", "close")
    return quit_question(runner)


def quit_question(runner: JobRunner) -> Question | None:
    """What to ask before quitting, or None when only background work (or nothing) runs."""
    active = [job for r in runner.runners() for job in r.active_jobs]
    started = [job for job in active if not job.background]
    if not started:
        return None
    background = len(active) - len(started)
    also = f" (and {_count(background, 'background task')})" if background else ""
    return _question(len(started), "", also, "quit")


def confirm(parent: QWidget, question: Question) -> bool:
    return ask.confirm(
        parent, "Jobs Running", question.running, question.action, detail=question.text
    )


def window_closed(none_left: Callable[[], bool]) -> None:
    """A document window closed; if *none_left* still holds once the close is done, close
    everything else and quit."""
    if state.with_last_window:
        QTimer.singleShot(0, lambda: none_left() and close_everything())


def close_everything() -> None:
    """Close every remaining window and leave the event loop."""
    for widget in QApplication.topLevelWidgets():
        if widget.isVisible():
            widget.close()
    QCoreApplication.exit(0)
