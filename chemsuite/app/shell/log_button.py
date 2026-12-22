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
"""The Log button at the right end of a menu bar (the table window's, the Protein Viewer's)."""

from __future__ import annotations

from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QAction, QColor, QIcon, QPainter, QPixmap
from PySide6.QtWidgets import QToolButton, QWidget

from .jobs_ui import FAILED_COLOUR, JobsIndicator

#: menu-bar buttons look like the menu titles next to them
BUTTON_STYLE = (
    "QToolButton { border: none; border-radius: 4px; padding: 2px 8px; }"
    "QToolButton:hover, QToolButton:open { background: palette(midlight); }"
    "QToolButton::menu-indicator { image: none; width: 0px; }"
)


def as_menu_title(button: QToolButton) -> None:
    """Make *button* look like the menu titles beside it."""
    button.setAutoRaise(True)
    button.setStyleSheet(BUTTON_STYLE)
    button.setFocusPolicy(Qt.FocusPolicy.NoFocus)
    button.setFixedHeight(button.fontMetrics().height() + 6)  # as high as a menu title


class LogButton(QToolButton):
    """Opens the Log window; a red dot shows a failure not yet seen. Running jobs show in the
    status bar, not here."""

    def __init__(self, action: QAction, indicator: JobsIndicator) -> None:
        super().__init__()
        self.indicator = indicator
        self.setDefaultAction(action)
        self.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self._shown: str | None = None
        indicator.refreshed.connect(self.refresh)
        self.refresh()

    def state(self) -> str:
        """``failed`` or ``""``."""
        return "failed" if self.indicator.runner.unseen_failures() else ""

    def refresh(self) -> None:
        state = self.state()
        if state == self._shown:  # the indicator refreshes often while jobs run
            return
        self._shown = state
        self.setIcon(_dot(FAILED_COLOUR, self) if state else QIcon())
        self.setToolTip(
            "A job failed. Show the jobs and messages." if state else "Show the jobs and messages"
        )


def _dot(colour: QColor, widget: QWidget) -> QIcon:
    size, ratio = 8, widget.devicePixelRatioF()
    pixmap = QPixmap(round(size * ratio), round(size * ratio))
    pixmap.setDevicePixelRatio(ratio)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(colour)
    painter.drawEllipse(QRectF(0.5, 0.5, size - 1, size - 1))
    painter.end()
    return QIcon(pixmap)
