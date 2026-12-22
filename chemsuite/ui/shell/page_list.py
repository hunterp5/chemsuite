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
"""The list of pages at the left of a window with several, such as Settings."""

from __future__ import annotations

from PySide6.QtCore import QModelIndex, QRect, QSize, Qt
from PySide6.QtGui import QPainter, QPaintEvent
from PySide6.QtWidgets import (
    QFrame,
    QListWidget,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
)

from .look import SELECTION_EDGE, header_fill, selection_tint

ROW_HEIGHT = 28
WIDTH = 150
INDENT = 17
TOP = 8  # above the first page


class _PageDelegate(QStyledItemDelegate):
    def sizeHint(self, option: QStyleOptionViewItem, index: QModelIndex) -> QSize:
        return QSize(WIDTH, ROW_HEIGHT + (TOP if index.row() == 0 else 0))

    def paint(self, painter: QPainter, option: QStyleOptionViewItem, index: QModelIndex) -> None:
        palette = option.palette
        row = QRect(option.rect)
        row.setTop(row.bottom() - ROW_HEIGHT + 1)
        if option.state & QStyle.StateFlag.State_Selected:
            painter.fillRect(row, selection_tint(palette))
            edge = QRect(row)
            edge.setWidth(SELECTION_EDGE)
            painter.fillRect(edge, palette.highlight())
        painter.setPen(palette.windowText().color())
        painter.setFont(option.font)
        painter.drawText(
            row.adjusted(INDENT, 0, -4, 0),
            Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
            index.data(),
        )


class PageList(QListWidget):
    """Its colors are worked out as it paints, so they follow a change of theme."""

    def __init__(self) -> None:
        super().__init__()
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setFixedWidth(WIDTH)
        self.setItemDelegate(_PageDelegate(self))
        self.setAutoFillBackground(False)
        self.viewport().setAutoFillBackground(False)

    def paintEvent(self, event: QPaintEvent) -> None:
        painter = QPainter(self.viewport())
        painter.fillRect(self.viewport().rect(), header_fill(self.palette()))
        painter.end()
        super().paintEvent(event)
