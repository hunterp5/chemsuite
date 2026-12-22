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
"""Showing errors: a short message, with the details one click away and never a raw traceback.

:func:`show_error` is used for failed jobs and for uncaught exceptions (from any thread, via
:func:`install_crash_handler`). It never blocks: other work carries on while it is open.
"""

from __future__ import annotations

import traceback

import shiboken6
from PySide6.QtCore import QObject, QSize, Qt, QUrl, Signal, Slot
from PySide6.QtGui import QDesktopServices, QFontDatabase, QGuiApplication
from PySide6.QtWidgets import QApplication, QDialogButtonBox, QPlainTextEdit, QWidget

from chemsuite.core import logbook

from .ask import MessagePrompt

MAX_OPEN = 3  # more errors at once than this go to the log only
DETAILS_SIZE = QSize(560, 220)


def show_log_folder() -> None:
    folder = logbook.log_folder()
    folder.mkdir(parents=True, exist_ok=True)
    QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))


def details_of(error: BaseException) -> str:
    return "".join(traceback.format_exception(error))


_open: list[ErrorBox] = []


class ErrorBox(MessagePrompt):
    """What went wrong and why, with the technical details folded away under it."""

    def __init__(self, parent: QWidget | None, summary: str, reason: str, details: str) -> None:
        super().__init__(parent, "Error", summary, reason)
        self.details = QPlainTextEdit(details)
        self.details.setReadOnly(True)
        self.details.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.details.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont))
        self.details.setFixedSize(DETAILS_SIZE)
        self.details.hide()
        self.content.addWidget(self.details)
        action = QDialogButtonBox.ButtonRole.ActionRole
        if details:
            self.show_button = self.add_button("Show Details", action)
            self.show_button.clicked.connect(self.toggle_details)
            self.add_button("Copy Details", action).clicked.connect(
                lambda: QGuiApplication.clipboard().setText(f"{summary}\n{details}")
            )
        self.add_button("Show Log Folder", action).clicked.connect(show_log_folder)
        close = self.add_button("Close", QDialogButtonBox.ButtonRole.RejectRole)
        self.make_main(close)
        close.setFocus()
        self.buttons.rejected.connect(self.reject)

    def toggle_details(self) -> None:
        shown = self.details.isHidden()
        self.details.setVisible(shown)
        self.show_button.setText("Hide Details" if shown else "Show Details")


def show_error(
    parent: QWidget | None, summary: str, reason: str = "", details: str = ""
) -> ErrorBox | None:
    """A non-blocking error box: *summary*, *reason*, and *details* behind "Show Details"."""
    _open[:] = [b for b in _open if shiboken6.isValid(b) and b.isVisible()]
    if len(_open) >= MAX_OPEN:
        return None
    box = ErrorBox(parent, summary, reason, details)
    box.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
    box.open()
    _open.append(box)
    # Closed boxes delete themselves (and die with their window): forget them at once.
    box.destroyed.connect(lambda *_: _open.remove(box) if box in _open else None)
    if parent is not None and not parent.isActiveWindow():
        QApplication.alert(parent)
    return box


class _Bridge(QObject):
    """Carries an error from any thread to the GUI thread.

    ``error`` is connected to a slot of this object (which lives on the GUI thread), so Qt
    queues the call; a plain function would run on the emitting thread.
    """

    error = Signal(str, str)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.error.connect(self.show)

    @Slot(str, str)
    def show(self, summary: str, details: str) -> None:
        show_error(
            QApplication.activeWindow(),
            "Something went wrong in chemsuite.",
            f"{summary}\n\nYour work is still open; saving a copy now is a good idea. "
            "The full details are in the log.",
            details,
        )


_bridge: _Bridge | None = None


def install_crash_handler() -> _Bridge:
    """Log every uncaught exception in full and show a short message about it."""
    global _bridge
    _bridge = _Bridge(QApplication.instance())
    bridge = _bridge
    logbook.install_excepthooks(lambda summary, details: bridge.error.emit(summary, details))
    return bridge
