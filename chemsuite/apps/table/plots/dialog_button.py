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
"""A button in the plot settings that opens a small dialog of further settings."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QDialog, QPushButton, QWidget

from chemsuite.ui.widgets.dialogs import ToolDialog


def out_of_popup(widget: QWidget) -> QWidget:
    """Close the settings popup *widget* is in, if any (it would keep the mouse from a dialog, and
    hide a dialog of its own), and return the widget to give the dialog as its parent."""
    popup = widget.window()
    if popup.windowType() != Qt.WindowType.Popup:
        return popup
    owner = popup.parentWidget()
    popup.hide()
    return owner if owner is not None else widget


class SettingsDialog(ToolDialog):
    """Changes the plot as it is edited: Cancel puts back what was there before."""

    changed = Signal()

    def verb(self) -> str:
        return "Done"

    def edited(self) -> None:
        """A field was edited: say what is wrong, or draw it."""
        self.refresh()
        if not self.problem():
            self.changed.emit()


class DialogButton(QPushButton):
    """Holds settings that a dialog of its own edits; :attr:`changed` when they changed."""

    changed = Signal()

    def __init__(self, title: str) -> None:
        super().__init__(title)
        self.setAutoDefault(False)
        self.dialog: QDialog | None = None
        self.clicked.connect(self.open)

    def make_dialog(self, parent: QWidget) -> QDialog:
        raise NotImplementedError

    def open(self) -> None:
        if self.dialog is None:
            dialog = self.dialog = self.make_dialog(out_of_popup(self))
            dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
            dialog.finished.connect(self._closed)
            dialog.show()
        self.dialog.raise_()
        self.dialog.activateWindow()

    def _closed(self) -> None:
        self.dialog = None

    def close_dialog(self) -> None:
        """Its settings no longer apply, or the plot is closing: what was drawn stays."""
        if self.dialog is not None:
            self.dialog.done(QDialog.DialogCode.Accepted)
