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

"""Top-level windows other than a document's main window."""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QCloseEvent
from PySide6.QtWidgets import QMainWindow, QMenuBar, QStatusBar, QWidget

#: how often a window whose document is its own looks whether it needs saving
TITLE_MS = 500


class ToolWindow(QMainWindow):
    """A top-level window around a tool's widget, closed with its document.

    *name* gives the document's name (the title reads "Protein Viewer — Kinases") and
    *on_close* lets the widget go of the document before the window is deleted.

    *status* is the widget's own status strip, if it has one. It belongs to the window rather
    than to the widget so that it reaches across the foot of the window, below any panes
    docked beside the widget, exactly as the table's status bar does.

    *modified* is given by a widget with a document of its own (*name* is then that document's):
    whether it has unsaved changes, for the title.
    """

    def __init__(
        self,
        widget: QWidget,
        title: str,
        *,
        name: Callable[[], str],
        menu_bar: QMenuBar | None = None,
        on_close: Callable[[], None] | None = None,
        status: QStatusBar | None = None,
        modified: Callable[[], bool] | None = None,
    ) -> None:
        super().__init__(None)  # its own window: not kept above the table, its own taskbar entry
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.panel = widget
        self._title = title
        self._name = name
        self._on_close = on_close
        self._modified = modified
        self.setCentralWidget(widget)
        if menu_bar is not None:
            self.setMenuBar(menu_bar)
            menu_bar.show()
        if status is not None:
            # it was in the widget's own layout, which keeps an item for it unless it is
            # taken out before the window adopts it
            held = status.parentWidget()
            layout = held.layout() if held is not None else None
            if layout is not None:
                layout.removeWidget(status)
            self.setStatusBar(status)
        self.retitle()
        if modified is not None:  # its document counts its changes and tells nobody
            timer = QTimer(self)
            timer.timeout.connect(self.retitle)
            timer.start(TITLE_MS)

    def retitle(self) -> None:
        name = self._name()
        mark = "[*]" if self._modified is not None else ""
        self.setWindowTitle(f"{self._title} — {name}{mark}" if name else self._title)
        self.setWindowModified(self._modified is not None and self._modified())

    def bring_forward(self) -> None:
        if self.isMinimized():
            self.showNormal()
        self.show()
        self.raise_()
        self.activateWindow()

    def closeEvent(self, event: QCloseEvent) -> None:
        if self._on_close is not None:
            self._on_close()
            self._on_close = None
        super().closeEvent(event)
