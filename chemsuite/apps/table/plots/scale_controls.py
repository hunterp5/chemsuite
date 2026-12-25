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
"""Widgets of the plot settings for color maps and value ranges."""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import Signal
from PySide6.QtGui import QColor, QIcon, QLinearGradient, QPainter, QPixmap
from PySide6.QtWidgets import QHBoxLayout, QLabel, QLineEdit, QWidget

from chemsuite.apps.table.plotdata.style import COLOR_MAPS, parse_range

from .spec import Range


def gradient_icon(key: str, width: int = 48, height: int = 12) -> QIcon:
    """A swatch of color map *key*, for its entry in the Colors list."""
    pixmap = QPixmap(width, height)
    gradient = QLinearGradient(0, 0, width, 0)
    anchors = COLOR_MAPS[key][1]
    for i, rgb in enumerate(anchors):
        gradient.setColorAt(i / max(len(anchors) - 1, 1), QColor(*rgb))
    painter = QPainter(pixmap)
    painter.fillRect(pixmap.rect(), gradient)
    painter.end()
    return QIcon(pixmap)


class RangeEdit(QWidget):
    """Two ends of a value range, each a number or empty (Auto: the data's own end)."""

    changed = Signal()

    def __init__(self, tip: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        self.low, self.high = QLineEdit(), QLineEdit()
        for edit, end in ((self.low, "Lowest"), (self.high, "Highest")):
            edit.setPlaceholderText("Auto")
            edit.setToolTip(f"{end} value of the range ({tip}); empty: the data's own")
            edit.setMaximumWidth(80)
            edit.editingFinished.connect(self._finished)
        row.addWidget(self.low)
        row.addWidget(QLabel("to"))
        row.addWidget(self.high)
        row.addStretch(1)
        self._last = self.value()

    def value(self) -> Range:
        return parse_range(self.low.text()), parse_range(self.high.text())

    def set_value(self, value: object) -> None:
        ends = value if isinstance(value, Sequence) and len(value) == 2 else (None, None)
        for edit, end in zip((self.low, self.high), ends, strict=True):
            number = end if isinstance(end, int | float) and not isinstance(end, bool) else None
            edit.setText("" if number is None else f"{number:g}")
        self._last = self.value()

    def _finished(self) -> None:
        for edit in (self.low, self.high):  # what is not a number goes back to Auto
            if parse_range(edit.text()) is None:
                edit.clear()
        if self.value() != self._last:
            self._last = self.value()
            self.changed.emit()


def side_by_side(*widgets: QWidget) -> QWidget:
    """Widgets side by side in one form row."""
    box = QWidget()
    row = QHBoxLayout(box)
    row.setContentsMargins(0, 0, 0, 0)
    row.setSpacing(8)
    for widget in widgets:
        row.addWidget(widget)
    row.addStretch(1)
    return box
