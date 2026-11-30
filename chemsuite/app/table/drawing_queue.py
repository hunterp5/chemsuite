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
"""Structure drawings made a few at a time, so scrolling and resizing never wait for RDKit.

A drawing takes RDKit about 3 ms, and a page of a table shows tens of them: drawn as the
table painted, scrolling to new rows or dragging a column wider stuttered at 20 frames a
second. A paint now draws new structures for at most :data:`BUDGET_MS`; the cells left over
show their old drawing scaled (or nothing) and wait here, to be drawn between frames in
slices of the same length, the most recently painted first, skipping cells scrolled out of
sight. With nothing waiting, the page above and the page below are drawn ahead.

Threads cannot help: RDKit holds Python's lock while it draws, which froze the window for up
to 0.1 s at a time.
"""

from __future__ import annotations

import time
from collections import OrderedDict
from collections.abc import Callable

from PySide6.QtCore import QObject, QPersistentModelIndex, QTimer
from PySide6.QtWidgets import QTableView

#: how long a paint, or a slice between frames, may spend making drawings
BUDGET_MS = 6.0
#: cells waiting at most; the oldest (long scrolled past) are forgotten
MAX_WAITING = 400

#: makes one drawing (the cell's size, scale and marks bound in)
Draw = Callable[[], object]
#: draws ahead the rows around a view's visible ones; returns how many it drew
Ahead = Callable[[QTableView, float], int]


class DrawingQueue(QObject):
    def __init__(self, ahead: Ahead | None = None, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._spent = 0.0  # seconds spent drawing in the current paint
        self._reset_pending = False
        self._waiting: OrderedDict[tuple, tuple[QTableView, QPersistentModelIndex, Draw]] = (
            OrderedDict()
        )
        self._ahead = ahead
        #: views painted since the rows around them were last drawn ahead
        self._views: list[QTableView] = []
        self._timer = QTimer(self)
        self._timer.setInterval(0)
        self._timer.timeout.connect(self._slice)

    # -- while painting ------------------------------------------------------------------------
    def may_draw(self) -> bool:
        """Whether the paint going on may still make a drawing itself."""
        return self._spent * 1000 < BUDGET_MS

    def drew(self, seconds: float) -> None:
        """A paint spent *seconds* making a drawing."""
        self._spent += seconds
        if not self._reset_pending:  # the budget is per paint: renewed once it has ended
            self._reset_pending = True
            QTimer.singleShot(0, self._renew)

    def wait(self, key: tuple, view: QTableView, index, draw: Draw) -> None:
        """Make *key*'s drawing between frames, then repaint *index*'s cell in *view*."""
        cell = (id(view), key)  # the frozen columns share this queue with the main view
        self._waiting[cell] = (view, QPersistentModelIndex(index), draw)
        self._waiting.move_to_end(cell)
        while len(self._waiting) > MAX_WAITING:
            self._waiting.popitem(last=False)
        self.painted(view)

    def painted(self, view: QTableView) -> None:
        """*view* showed new rows: draw around them once nothing is waiting."""
        if self._ahead is not None and view not in self._views:
            self._views.append(view)
        if self._waiting or self._views:
            self._timer.start()

    def _renew(self) -> None:
        self._spent = 0.0
        self._reset_pending = False

    # -- between frames ------------------------------------------------------------------------
    def _slice(self) -> None:
        start = time.perf_counter()
        deadline = start + BUDGET_MS / 1000
        while self._waiting and time.perf_counter() < deadline:
            _key, (view, index, draw) = self._waiting.popitem(last=True)
            if not index.isValid():
                continue
            rect = view.visualRect(view.model().index(index.row(), index.column()))
            if not rect.intersects(view.viewport().rect()):
                continue  # scrolled out of sight before its turn
            draw()
            view.viewport().update(rect)
        if self._waiting:
            return
        while self._views and time.perf_counter() < deadline:
            view = self._views[0]
            if self._ahead is None or not self._ahead(view, deadline):
                self._views.pop(0)  # everything around it is drawn
        if not self._waiting and not self._views:
            self._timer.stop()

    def drain(self) -> None:
        """Make every waiting drawing now (tests, and pictures of the table)."""
        while self._waiting:
            _key, (view, index, draw) = self._waiting.popitem(last=True)
            if index.isValid():
                draw()
                view.viewport().update()
        self._views.clear()
        self._timer.stop()
