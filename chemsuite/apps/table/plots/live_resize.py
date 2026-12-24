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
"""A pyqtgraph plot that stays smooth while its pane or window is being resized.

Redrawing every point on each step of a resize took 45 ms and more for 50k points (pyqtgraph
draws on the CPU), so dragging a splitter or the window edge stuttered at about 10 frames a
second. Here the first resize of a burst is drawn properly and kept as a picture; the steps
that follow stretch that picture (about a millisecond) and leave pyqtgraph's layout alone;
once the resizing has stopped for :data:`SETTLE_MS`, the plot is laid out and drawn once at
its final size.
"""

from __future__ import annotations

import pyqtgraph as pg
from PySide6.QtCore import QSize, QTimer
from PySide6.QtGui import QPainter, QPixmap

#: quiet time after the last resize before the plot is drawn properly again
SETTLE_MS = 150
#: how far (as a ratio of width or height) the picture may be stretched before a long resize
#: draws the plot properly again on its way
MAX_STRETCH = 1.2


class LiveResize(pg.GraphicsView):
    """What makes a pyqtgraph view resize smoothly; mixed in before the view's own class."""

    #: the plot as last drawn properly, stretched while a resize goes on (None: not resizing)
    _frame: QPixmap | None = None
    #: the timer that ends a resize (None while pyqtgraph's constructor resizes the view)
    _settle: QTimer | None = None
    #: taking the picture: draw properly even though a resize has started
    _grabbing = False

    def __init__(self, *args, **kwargs) -> None:
        super().__init__(*args, **kwargs)
        self._frame_size = QSize()
        self._settle = QTimer(self)
        self._settle.setSingleShot(True)
        self._settle.setInterval(SETTLE_MS)
        self._settle.timeout.connect(self.settle)
        #: something in the plot changed while the picture stood in for it
        self._changed = False
        self.scene().changed.connect(self._on_scene_changed)

    def _on_scene_changed(self, *_regions) -> None:
        if self._frame is not None:
            self._changed = True

    @property
    def resizing(self) -> bool:
        return self._frame is not None

    def resizeEvent(self, ev) -> None:
        if self._settle is None:
            super().resizeEvent(ev)
            return
        if self._frame is not None and (self._grabbing or not self._overstretched()):
            self._settle.start()  # a later step of a resize: stretch the picture
            self.viewport().update()
            return
        self._frame = None
        super().resizeEvent(ev)
        viewport = self.viewport()
        if self.isVisible() and not viewport.size().isEmpty():
            # Marked as started first: grabbing resizes the view again (pyqtgraph's setRange).
            self._frame, self._grabbing = QPixmap(), True
            try:
                self._frame = viewport.grab()  # one proper drawing, at the new size
            finally:
                self._grabbing = False
            self._frame_size = viewport.size()
            self._changed = False
            self._settle.start()

    def _overstretched(self) -> bool:
        size, frame = self.viewport().size(), self._frame_size
        if frame.isEmpty():
            return False
        ratios = (size.width() / frame.width(), size.height() / frame.height())
        return any(not 1 / MAX_STRETCH <= r <= MAX_STRETCH for r in ratios)

    def settle(self) -> None:
        """Resizing has stopped: lay the plot out for its size and draw it properly."""
        if self._frame is None or self._settle is None or self.closed:
            return
        self._settle.stop()
        self._frame = None
        if self.viewport().size() != self._frame_size:
            super().resizeEvent(None)  # pyqtgraph's ignores the event
            self.scene().prepareForPaint()  # settle the auto-range now, not mid-paint
            self.viewport().update()
        elif self._changed:
            self.viewport().update()

    def paintEvent(self, ev) -> None:
        if self._frame is None or self._grabbing:
            super().paintEvent(ev)
            return
        painter = QPainter(self.viewport())
        painter.drawPixmap(self.viewport().rect(), self._frame)
        painter.end()


class LivePlotWidget(LiveResize, pg.PlotWidget):
    """One plot."""


class LiveView(LiveResize):
    """A scene of the caller's own, such as a grid of plots."""
