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
"""The Layout menu (in Edit), and the buttons at the right end of the menu bar: tools' buttons
(Protein), then Log.

Windows and Linux show the buttons in the menu bar's corner. macOS has one menu bar for the whole
app, whose native bar shows menus only, so a tool's button is a menu holding its action there and
Log goes in a Window menu.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QAction, QColor, QIcon, QKeySequence, QPainter, QPixmap
from PySide6.QtWidgets import QHBoxLayout, QMenu, QToolButton, QWidget

from ..shell.jobs_ui import FAILED_COLOUR, JobsIndicator
from . import dock_layout

if TYPE_CHECKING:
    from .main_window import MainWindow

#: menu-bar buttons look like the menu titles next to them
BUTTON_STYLE = (
    "QToolButton { border: none; border-radius: 4px; padding: 2px 8px; }"
    "QToolButton:hover, QToolButton:open { background: palette(midlight); }"
    "QToolButton::menu-indicator { image: none; width: 0px; }"
)


def layout_menu(window: MainWindow, action: Callable) -> QMenu:
    """How the panes are arranged, and how large the table draws structures (*action* makes
    a registered command, so the zoom shortcuts work with the menu closed)."""
    menu = QMenu("&Layout", window)
    sizes = [
        action(command, title, slot, keys)
        for command, title, slot, keys in (
            ("view.larger_structures", "&Larger Structures",
             lambda: window.view.row_sizer.zoom(1),
             [QKeySequence.StandardKey.ZoomIn, "Ctrl+="]),
            ("view.smaller_structures", "&Smaller Structures",
             lambda: window.view.row_sizer.zoom(-1), [QKeySequence.StandardKey.ZoomOut]),
            ("view.reset_structure_size", "&Reset Structure Size",
             lambda: window.view.row_sizer.reset(), ["Ctrl+0"]),
        )
    ]  # fmt: skip
    window.addActions(sizes)

    def fill() -> None:
        dock_layout.fill_layout_menu(menu, window)
        menu.addSeparator()
        menu.addActions(sizes)

    menu.aboutToShow.connect(fill)
    fill()
    return menu


def install(window: MainWindow, buttons: list[tuple[str, QAction]], log: QAction) -> None:
    """Put each tool's button (*title*, *action*) and then Log in the corner of *window*'s menu
    bar; on macOS, a menu per tool and a Window menu holding Log."""
    bar = window.menuBar()
    window.bar_buttons = {}
    if bar.isNativeMenuBar():
        for title, action in buttons:
            bar.addMenu(title).addAction(action)
        bar.addMenu("&Window").addAction(log)
        return
    corner = QWidget(bar)
    row = QHBoxLayout(corner)
    row.setContentsMargins(0, 0, 8, 2)  # level with the menu titles
    row.setSpacing(2)
    for title, action in buttons:
        button = QToolButton()
        button.setText(title.replace("&", ""))
        button.setToolTip(action.toolTip())
        button.setEnabled(action.isEnabled())
        button.clicked.connect(action.trigger)
        window.bar_buttons[title.replace("&", "")] = button
    log_button = LogButton(log, window.jobs_indicator)
    for button in (*window.bar_buttons.values(), log_button):
        button.setAutoRaise(True)
        button.setStyleSheet(BUTTON_STYLE)
        button.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        button.setFixedHeight(button.fontMetrics().height() + 6)  # as high as a menu title
        row.addWidget(button)
    bar.setCornerWidget(corner, Qt.Corner.TopRightCorner)
    window.log_button = log_button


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
        return "failed" if self.indicator.unseen_failures() else ""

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
