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
"""The plot settings' Background: the theme's, a named color, or one the user picks."""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor, QIcon, QPainter, QPixmap
from PySide6.QtWidgets import QColorDialog, QComboBox, QWidget

from chemsuite.apps.table.plotdata.ink import GROUNDS, RGB

THEME = "Theme"
CUSTOM = "Custom"
CHOOSE = "Choose Color…"
SWATCH = 12


class BackgroundPicker(QComboBox):
    """Picks a plot's background; :attr:`changed` when the user chose another."""

    changed = Signal()

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._value: RGB | None = None
        self.setToolTip(
            "The color behind the plot, on screen and in an exported picture. Theme follows "
            "the app's theme on screen and is exported on white"
        )
        self.addItem(THEME)
        for title, rgb in GROUNDS.items():
            self.addItem(self._swatch(rgb), title)
        self.addItem(CHOOSE)
        self.activated.connect(self._activated)

    def value(self) -> RGB | None:
        """The chosen color (None: the theme's)."""
        return self._value

    def set_value(self, value: object) -> None:
        """Show *value*, three numbers 0–255; anything else is the theme's."""
        self._value = _rgb(value)
        self._show_value()

    def _show_value(self) -> None:
        """Select the value's entry; a color without a name gets one, Custom, while in use."""
        custom = self.findText(CUSTOM)
        if custom >= 0:
            self.removeItem(custom)
        if self._value is None:
            title = THEME
        else:
            title = next((name for name, rgb in GROUNDS.items() if rgb == self._value), CUSTOM)
            if title == CUSTOM:
                self.insertItem(self.findText(CHOOSE), self._swatch(self._value), CUSTOM)
        self.setCurrentIndex(self.findText(title))

    def _activated(self, index: int) -> None:
        title = self.itemText(index)
        if title == CHOOSE:
            self._show_value()  # what it stays at if the color dialog is canceled
            self._choose()
        elif title != CUSTOM:
            self._pick(GROUNDS.get(title))

    def _choose(self) -> None:
        popup = self.window()
        owner: QWidget | None = self
        if popup.windowType() == Qt.WindowType.Popup:
            # an open popup would keep the mouse from the dialog, and hide a dialog of its own
            owner = popup.parentWidget()
            popup.hide()
        start = QColor(*(self._value or GROUNDS["White"]))
        color = QColorDialog.getColor(start, owner, "Background Color")
        if color.isValid():
            self._pick((color.red(), color.green(), color.blue()))

    def _pick(self, value: RGB | None) -> None:
        if value != self._value:
            self.set_value(value)
            self.changed.emit()

    def _swatch(self, rgb: RGB) -> QIcon:
        pixmap = QPixmap(SWATCH, SWATCH)
        pixmap.fill(QColor(*rgb))
        painter = QPainter(pixmap)
        painter.setPen(self.palette().mid().color())  # an edge, so white shows on white
        painter.drawRect(0, 0, SWATCH - 1, SWATCH - 1)
        painter.end()
        return QIcon(pixmap)


def _rgb(value: object) -> RGB | None:
    if not isinstance(value, Sequence) or isinstance(value, str) or len(value) != 3:
        return None
    if not all(type(c) is int and 0 <= c <= 255 for c in value):
        return None
    r, g, b = value
    return r, g, b
