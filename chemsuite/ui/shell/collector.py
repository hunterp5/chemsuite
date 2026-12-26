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
"""Python's garbage collection, on the GUI thread only.

Python collects on whichever thread happens to allocate. When that is a job's thread and the garbage
holds Qt objects (a closed panel's, which refer to each other), they are destroyed there: the
thread holds one of Qt's locks and waits for Python's, while the GUI thread, deleting widgets,
holds Python's and waits for Qt's. The program then freezes for good (seen 2026-12-25). So automatic
collection is off, and a timer on the GUI thread collects instead: new objects as they pile up, and
everything twice a minute, so that a closed panel or document is soon freed.

Worker processes are not affected: each is started afresh, with automatic collection on.
"""

from __future__ import annotations

import gc
import time

from PySide6.QtCore import QObject, QTimer

INTERVAL_MS = 250
#: more new objects than this are looked through at once, with those that lasted one collection
NEW_OBJECTS = 700
NEWER, ALL = 1, 2  # Python's generations: each is collected with the younger
#: seconds between full collections. One reads every object there is: 32 ms with 50,000 rows and a
#: plot open (Mac)
FULL_EVERY = 30.0
#: ... and when they are slow, they wait this many times as long as the last one took
FULL_REST = 100


class Collector(QObject):
    """Collects for the whole program from its start until :meth:`stop`. Make it on the GUI
    thread."""

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._full_after = time.monotonic() + FULL_EVERY
        self._timer = QTimer(self)
        self._timer.setInterval(INTERVAL_MS)
        self._timer.timeout.connect(self.collect_due)
        gc.disable()
        self._timer.start()

    def stop(self) -> None:
        """Back to Python's own collection."""
        self._timer.stop()
        gc.enable()

    def collect_due(self) -> int | None:
        """Collect what is due; returns the oldest generation collected."""
        started = time.monotonic()
        if started >= self._full_after:
            gc.collect(ALL)
            ended = time.monotonic()
            self._full_after = ended + max(FULL_EVERY, FULL_REST * (ended - started))
            return ALL
        if gc.get_count()[0] > NEW_OBJECTS:
            gc.collect(NEWER)
            return NEWER
        return None
