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
"""Garbage is collected on the GUI thread, never on a job's."""

from __future__ import annotations

import gc
import os
import subprocess
import sys
import threading
import time
import weakref
from pathlib import Path

import pytest
from PySide6.QtCore import QObject, QRunnable, QThreadPool, Signal

from chemsuite.ui.shell import collector as module
from chemsuite.ui.shell.collector import ALL, NEWER, Collector
from tests.gui import gui

pytestmark = gui


class Part(QObject):
    changed = Signal()


class Allocate(QRunnable):
    """What makes Python collect: many new objects, on a pool's thread."""

    def run(self) -> None:
        for _ in range(100):
            kept = [[] for _ in range(1000)]
            time.sleep(0.001)
        del kept


@pytest.fixture
def collector(qapp):
    made = Collector()
    yield made
    made.stop()
    gc.disable()  # the tests' own collector goes on (tests/gui.py)


def closed_part() -> weakref.ref:
    """A Qt object only the garbage collector can free."""
    part = Part()
    part.me = part
    return weakref.ref(part)


def test_a_busy_job_never_collects(collector, qtbot, monkeypatch) -> None:
    monkeypatch.setattr(collector, "_full_after", 0.0)
    threads = []

    def watch(phase: str, _info: dict) -> None:
        if phase == "start":
            threads.append(threading.current_thread() is threading.main_thread())

    gone = closed_part()
    pool = QThreadPool()
    gc.callbacks.append(watch)
    try:
        for _ in range(3):
            pool.start(Allocate())
        qtbot.waitUntil(lambda: gone() is None and pool.activeThreadCount() == 0, timeout=20_000)
    finally:
        gc.callbacks.remove(watch)
    assert threads and all(threads)


def test_what_is_due(collector, monkeypatch) -> None:
    collected = []
    clock = [100.0]
    new, takes = [5], [0.03]

    def collect(generation: int) -> None:
        collected.append(generation)
        clock[0] += takes[0]

    monkeypatch.setattr(module.gc, "get_count", lambda: (new[0], 0, 0))
    monkeypatch.setattr(module.gc, "collect", collect)
    monkeypatch.setattr(module.time, "monotonic", lambda: clock[0])
    monkeypatch.setattr(collector, "_full_after", 130.0)
    assert collector.collect_due() is None and collected == []
    new[0] = 701
    assert collector.collect_due() == NEWER
    new[0] = 0
    clock[0], takes[0] = 130.0, 2.0
    assert collector.collect_due() == ALL  # with nothing new: a closed panel is freed
    clock[0] += 199.0  # a slow one rests a hundred times as long as it took
    assert collector.collect_due() is None
    clock[0], takes[0] = clock[0] + 1.0, 0.03
    assert collector.collect_due() == ALL
    clock[0] += 29.0
    assert collector.collect_due() is None
    clock[0] += 1.0
    assert collector.collect_due() == ALL
    assert collected == [NEWER, ALL, ALL, ALL]


START = """
import gc, os
from chemsuite.ui.shell.startup import bootstrap
app, runner = bootstrap(["test"])
print("AUTOMATIC", gc.isenabled(), flush=True)
os._exit(0)
"""


def test_every_program_starts_with_it(tmp_path) -> None:
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen")
    out = subprocess.run(
        [sys.executable, "-c", START], capture_output=True, text=True, env=env, timeout=60,
        cwd=Path(__file__).resolve().parents[3],
    )  # fmt: skip
    assert "AUTOMATIC False" in out.stdout, out.stderr
