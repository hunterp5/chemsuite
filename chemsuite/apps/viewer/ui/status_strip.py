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
"""A slim status strip with a zone at each end, for a panel that reports its own news.

The window has its own status bar (``apps/table/document/status_bar.py``); a panel that is a
workbench in its own right — the Protein Workbench — says what it is doing at its own foot instead,
so the news sits where the work is. Both are the same height, hold the same font and use the same
padding (:mod:`chemsuite.ui.shell.metrics`), so the two read as one piece of chrome.

The left zone is what just happened; the right is what the pointer is over. A panel that runs
jobs of its own puts their indicator before both (:meth:`StatusStrip.set_jobs`).

It is a ``QStatusBar``, which is what lets a panel that has grown a window of its own hand the
strip to the window (``ToolWindow``'s *status*): a window's status bar reaches across its whole
foot, below the panes docked beside the panel, where a strip inside the panel would stop at the
panel's edge. In a panel with no window of its own it sits in the panel's layout instead.
"""

from __future__ import annotations

from PySide6.QtCore import QEvent, Qt
from PySide6.QtGui import QResizeEvent
from PySide6.QtWidgets import QHBoxLayout, QLabel, QSizePolicy, QStatusBar, QWidget

from chemsuite.ui.shell.metrics import STATUS_MARGIN, STATUS_PADDING, STATUS_SPACING


class StatusStrip(QStatusBar):
    """A status line: :attr:`message` at the left, :attr:`detail` at the right."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.message = QLabel()
        # A long message must not widen the panel: it is cut off instead.
        self.message.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.detail = QLabel()
        self.detail.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        for label in (self.message, self.detail):
            label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        # Not added with addWidget: QStatusBar's own layout puts 3 px above its items, which
        # pushes the text off center in a slim bar. The row fills the bar instead (resizeEvent),
        # as the window's own status bar does.
        holder = self.holder = QWidget(self)
        self.jobs: QWidget | None = None
        row = self._row = QHBoxLayout(holder)
        row.setContentsMargins(STATUS_MARGIN, 0, STATUS_MARGIN, 0)
        row.setSpacing(STATUS_SPACING)
        row.addWidget(self.message, 1)
        row.addWidget(self.detail)
        self.setSizeGripEnabled(False)
        self._fit_height()

    def _fit_height(self) -> None:
        height = self.fontMetrics().height()
        self.setFixedHeight(height + 2 * STATUS_PADDING)
        if self.jobs is not None:
            self.jobs.setMaximumHeight(height + 2)

    def resizeEvent(self, event: QResizeEvent) -> None:
        super().resizeEvent(event)
        self.holder.setGeometry(self.rect())

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.FontChange:  # Settings ▸ Theme ▸ font size
            self._fit_height()

    def set_jobs(self, jobs: QWidget) -> None:
        """Put the panel's jobs indicator at the far left, as in the window's status bar."""
        self.jobs = jobs
        self._row.insertWidget(0, jobs)
        self._fit_height()

    # -- what the panel says ------------------------------------------------------------------
    def setText(self, text: str) -> None:
        """Write the left zone. Named as a label's is: the panels wrote to a label before."""
        self.message.setText(text)
        self.message.setToolTip(text)

    def text(self) -> str:
        return self.message.text()

    def set_detail(self, text: str) -> None:
        """Write the right zone: what the pointer is over."""
        self.detail.setText(text)
