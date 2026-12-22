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
"""Folding parts of the workbench: a section that folds down to its header (More Options), and
a side column that folds to a strip at the window's edge (the Structures list)."""

from __future__ import annotations

from PySide6.QtCore import QRect, QSize, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontMetrics, QPainter, QPaintEvent
from PySide6.QtWidgets import (
    QAbstractButton,
    QAbstractItemView,
    QFrame,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from chemsuite.app.shell.glyphs import glyph
from chemsuite.app.shell.metrics import HEADER_HEIGHT

#: px across a side column folded away: its arrow and no more, all of it a button
STRIP = 12


class FoldingSection(QWidget):
    """A header that folds the section, over ``body``, whose layout ``inside`` takes the
    section's contents."""

    def __init__(self, title: str = "", tip: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.header = QToolButton()
        self.header.setAutoRaise(True)
        self.header.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.header.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.header.setText(title)
        self.header.setToolTip(tip)
        self.header.clicked.connect(lambda: self.unfold(not self.unfolded()))

        self.body = QWidget()
        self.inside = QVBoxLayout(self.body)
        self.inside.setContentsMargins(0, 0, 0, 0)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)
        layout.addWidget(self.header)
        layout.addWidget(self.body, 1)
        self.unfold(True)

    def unfolded(self) -> bool:
        return not self.body.isHidden()

    def unfold(self, on: bool) -> None:
        """Show the body (*on*) or only the header."""
        self.body.setVisible(on)
        self.header.setArrowType(Qt.ArrowType.DownArrow if on else Qt.ArrowType.RightArrow)
        if not on:  # folded, the section is only as tall as its header
            self.setMaximumHeight(self.header.sizeHint().height() + 8)
        else:
            self.setMaximumHeight(16_777_215)


class SideHeader(QAbstractButton):
    """A side column's title bar, drawn as a docked pane's is (the same height, title and
    hairline) so the two read as one line across the window. Folded, it is the whole strip."""

    ARROW = 12  # px: the arrow's glyph
    INSET = 12  # px: where a docked pane's title starts

    def __init__(self, title: str) -> None:
        super().__init__()
        self.setText(title)
        self.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        self.setAttribute(Qt.WidgetAttribute.WA_Hover)
        self.folded = False

    def set_folded(self, on: bool) -> None:
        self.folded = on
        down = QSizePolicy.Policy.Expanding if on else QSizePolicy.Policy.Fixed
        self.setSizePolicy(QSizePolicy.Policy.Expanding, down)
        self.updateGeometry()
        self.update()

    def _title_font(self) -> QFont:
        font = QFont(self.font())
        font.setWeight(QFont.Weight.DemiBold)
        return font

    def sizeHint(self) -> QSize:
        if self.folded:
            return QSize(STRIP, HEADER_HEIGHT)
        across = QFontMetrics(self._title_font()).horizontalAdvance(self.text())
        return QSize(self.INSET + across + HEADER_HEIGHT, HEADER_HEIGHT)

    def minimumSizeHint(self) -> QSize:
        return self.sizeHint()

    def paintEvent(self, event: QPaintEvent) -> None:
        painter = QPainter(self)
        palette = self.palette()
        ink = palette.text().color()
        painter.fillRect(self.rect(), palette.window())
        if self.underMouse() or self.hasFocus():
            wash = QColor(ink)
            wash.setAlphaF(0.08)
            painter.fillRect(self.rect(), wash)
        painter.setPen(palette.mid().color())
        right, bottom = self.width() - 1, self.height() - 1
        if self.folded:
            painter.drawLine(right, 0, right, bottom)
        else:
            painter.drawLine(0, bottom, right, bottom)
        band = QRect(0, 0, self.width(), HEADER_HEIGHT - 1)  # the arrow stays at the top
        if not self.folded:
            painter.setPen(ink)
            painter.setFont(self._title_font())
            title = band.adjusted(self.INSET, 0, -HEADER_HEIGHT, 0)
            painter.drawText(title, Qt.AlignmentFlag.AlignVCenter, self.text())
            band.setLeft(band.right() + 1 - HEADER_HEIGHT)
        arrow = QRect(0, 0, self.ARROW, self.ARROW)
        arrow.moveCenter(band.center())
        glyph("next" if self.folded else "previous", ink).paint(painter, arrow)


class SideColumn(QWidget):
    """A column at the left of the workbench: a header with its title over its contents, that
    folds to a thin strip, leaving the rest of the width to what is beside it. The contents
    run to the column's edges, so it starts and ends where the view beside it does."""

    folding = Signal(bool)  # about to fold (True) or open
    folded = Signal(bool)

    def __init__(self, title: str, tip: str, contents: QAbstractItemView) -> None:
        super().__init__()
        self._title = title
        self._tip = tip
        self.contents = contents
        contents.setFrameShape(QFrame.Shape.NoFrame)
        self.header = SideHeader(title)
        self.header.clicked.connect(lambda: self.fold(not self.is_folded()))
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(self.header)
        layout.addWidget(contents, 1)
        self._draw(False)

    def is_folded(self) -> bool:
        return self.contents.isHidden()

    def fold(self, on: bool) -> None:
        """Fold to the strip (*on*), or show the column again."""
        if on != self.is_folded():
            self.folding.emit(on)
            self._draw(on)
            self.folded.emit(on)

    def _draw(self, folded: bool) -> None:
        self.contents.setVisible(not folded)
        self.header.set_folded(folded)
        self.header.setToolTip(f"Show {self._title}" if folded else self._tip)
        self.setMaximumWidth(STRIP if folded else 16_777_215)
