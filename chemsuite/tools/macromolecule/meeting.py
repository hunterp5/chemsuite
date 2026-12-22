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
"""The table and the viewer as two programs finding each other.

A viewer with no table waits for one (the viewer's ``Door``): it listens on a local socket and says
where in a claim (``claims.py``). A table (its ``Companion``) comes to the viewer that has its
session open, or starts one and comes to that. Either may close, or die, without the other: the
table then has no viewer, and the viewer waits for a table again.
"""

from __future__ import annotations

import subprocess
import time
from collections.abc import Callable

from PySide6.QtCore import QTimer

#: how a table names the viewer it starts
MEET = "--meet="
LOOK_MS = 100
#: how long a program may take to start (s): the first time after an update is slow
START_SECONDS = 90


class Starting:
    """Waits for a program just started: until *there*, or it has ended or takes too long."""

    def __init__(self) -> None:
        self._timer: QTimer | None = None

    @property
    def active(self) -> bool:
        return self._timer is not None

    def start(
        self,
        process: subprocess.Popen,
        there: Callable[[], bool],
        failed: Callable[[], None],
    ) -> None:
        self.stop()
        until = time.monotonic() + START_SECONDS
        timer = self._timer = QTimer()
        timer.setInterval(LOOK_MS)

        def look() -> None:
            if there():
                self.stop()
            elif process.poll() is not None or time.monotonic() > until:
                self.stop()
                failed()

        timer.timeout.connect(look)
        timer.start()

    def stop(self) -> None:
        if self._timer is not None:
            self._timer.stop()
            self._timer = None
