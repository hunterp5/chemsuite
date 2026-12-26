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
"""The axes of a parallel coordinates plot: each can be brushed, and moved by its name.

They stand in the plot's own coordinates (axis *k* at x = *k*, from y = 0 to 1); the plot does not
pan or zoom, and tells them a pixel's size whenever its own changes.
"""

from __future__ import annotations

from collections.abc import Callable

import pyqtgraph as pg
from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFontMetricsF, QPainter, QPainterPath

from chemsuite.apps.table.plotdata.ink import ink

from .scatter import HIGHLIGHT

REACH = 8.0  # pixels beside the axis that still take the mouse
HALF = 5.0  # a brush's half width
GRIP = 6.0  # pixels round a brush's end that resize it
LEAST = 3.0  # a shorter drag brushes nothing
NAME_HEIGHT = 18.0
LABEL = 80.0  # room for a brush's numbers beside the axis

Span = tuple[float, float]


class AxisBrush(pg.GraphicsObject):
    """An axis, and the range brushed on it (as heights from 0 to 1), if any."""

    #: the range changed; whether the drag has ended
    changed = Signal(bool)

    def __init__(self, at: int, value: Callable[[float], float], *, fixed: bool) -> None:
        """*value* gives the number at a height; a *fixed* axis (one value) is not brushed."""
        super().__init__()
        self.span: Span | None = None
        self.fixed = fixed
        self._value = value
        self._pixel = (0.01, 0.01)
        self._grip: float | None = None  # the brush's end that stays while the other is dragged
        self._held = 0.0  # moving a brush: from its lower end to where it is held
        self._ink = ink()
        self.setPos(at, 0)
        self.setZValue(15)

    def show_scale(self, sx: float, sy: float) -> None:
        self.prepareGeometryChange()
        self._pixel = (sx, sy)

    def show_span(self, span: Span | None) -> None:
        self.span = span
        self.update()

    def boundingRect(self) -> QRectF:
        sx, sy = self._pixel  # with the numbers beside the brush's ends
        return QRectF(-REACH * sx, -REACH * sy, (REACH + LABEL) * sx, 1 + 2 * REACH * sy)

    def shape(self) -> QPainterPath:
        """What takes the mouse: a strip along the axis."""
        sx, sy = self._pixel
        path = QPainterPath()
        path.addRect(QRectF(-REACH * sx, -REACH * sy, 2 * REACH * sx, 1 + 2 * REACH * sy))
        return path

    def paint(self, painter: QPainter, *_args) -> None:
        painter.setPen(pg.mkPen(*self._ink.text, width=1.2))
        painter.drawLine(pg.QtCore.QLineF(0, 0, 0, 1))
        if self.span is not None:
            low, high = self.span
            half = HALF * self._pixel[0]
            painter.setPen(pg.mkPen(HIGHLIGHT, width=1.2))
            painter.setBrush(QColor(*HIGHLIGHT, 70))
            painter.drawRect(QRectF(-half, low, 2 * half, high - low))
            for at in self.span:
                self._paint_number(painter, at)

    def _paint_number(self, painter: QPainter, at: float) -> None:
        """The value at a brush's end, beside it."""
        painter.save()
        painter.translate(0, at)
        painter.scale(self._pixel[0], -self._pixel[1])  # to pixels, the right way up
        text, metrics = f"{self._value(at):.4g}", QFontMetricsF(painter.font())
        width, height = metrics.horizontalAdvance(text) + 4, metrics.height()
        area = QRectF(HALF + 3, -height / 2, width, height)
        painter.fillRect(area, QColor(*self._ink.ground, 200))
        painter.setPen(QColor(*self._ink.text))
        painter.drawText(area, Qt.AlignmentFlag.AlignCenter, text)
        painter.restore()

    # -- the mouse ------------------------------------------------------------------------------
    def _part(self, y: float) -> str:
        """What of the brush is at height *y*: ``low``, ``high``, ``body`` or nothing."""
        if self.span is None:
            return ""
        near = GRIP * self._pixel[1]
        away = {"low": abs(y - self.span[0]), "high": abs(y - self.span[1])}
        end = min(away, key=away.__getitem__)
        if away[end] <= near:
            return end
        return "body" if self.span[0] < y < self.span[1] else ""

    def hoverEvent(self, ev) -> None:
        if ev.isExit() or self.fixed:
            self.unsetCursor()
            return
        body = self._part(self.mapFromScene(ev.scenePos()).y()) == "body"
        self.setCursor(Qt.CursorShape.OpenHandCursor if body else Qt.CursorShape.SizeVerCursor)

    def mouseClickEvent(self, ev) -> None:
        if ev.button() == Qt.MouseButton.LeftButton and self._part(
            self.mapFromScene(ev.scenePos()).y()
        ):
            ev.accept()
            self.show_span(None)
            self.changed.emit(True)
        else:
            ev.ignore()  # a line may be there

    def mouseDragEvent(self, ev) -> None:
        if ev.button() != Qt.MouseButton.LeftButton or self.fixed:
            ev.ignore()
            return
        ev.accept()
        if ev.isStart():
            self._take_hold(self.mapFromScene(ev.buttonDownScenePos()).y())
        y = self.mapFromScene(ev.scenePos()).y()
        if self._grip is None and self.span is not None:
            tall = self.span[1] - self.span[0]
            low = min(max(y - self._held, 0.0), 1.0 - tall)
            span = (low, low + tall)
        else:
            y, stays = min(max(y, 0.0), 1.0), self._grip or 0.0
            span = (min(y, stays), max(y, stays))
        small = ev.isFinish() and span[1] - span[0] < LEAST * self._pixel[1]
        self.show_span(None if small else span)
        self.changed.emit(ev.isFinish())

    def _take_hold(self, y: float) -> None:
        part = self._part(y)
        if part == "body":
            self._grip, self._held = None, y - self.span[0]
        elif part:
            self._grip = self.span[1] if part == "low" else self.span[0]
        else:
            self._grip = min(max(y, 0.0), 1.0)


class AxisName(pg.GraphicsObject):
    """A column's name above its axis; dragged sideways, it takes the axis along."""

    dropped = Signal(float)  # where, across the plot

    def __init__(self, text: str) -> None:
        super().__init__()
        self.text = text
        self._color = QColor(*ink().text)
        self._width = 60.0  # in pixels
        self._pixel = (0.01, 0.01)
        self.setCursor(Qt.CursorShape.SizeHorCursor)
        self.setToolTip(f"{text}: drag to move its axis")
        self.setZValue(16)

    def show_scale(self, sx: float, sy: float, width: float) -> None:
        self.prepareGeometryChange()
        self._pixel, self._width = (sx, sy), width

    def boundingRect(self) -> QRectF:
        sx, sy = self._pixel
        return QRectF(-self._width / 2 * sx, 0, self._width * sx, NAME_HEIGHT * sy)

    def paint(self, painter: QPainter, *_args) -> None:
        painter.save()
        painter.scale(self._pixel[0], -self._pixel[1])  # to pixels, the right way up
        font = painter.font()
        font.setBold(True)
        painter.setFont(font)
        painter.setPen(self._color)
        text = QFontMetricsF(font).elidedText(self.text, Qt.TextElideMode.ElideRight, self._width)
        area = QRectF(-self._width / 2, -NAME_HEIGHT, self._width, NAME_HEIGHT)
        painter.drawText(area, Qt.AlignmentFlag.AlignCenter, text)
        painter.restore()

    def mouseDragEvent(self, ev) -> None:
        if ev.button() != Qt.MouseButton.LeftButton:
            ev.ignore()
            return
        ev.accept()
        x = self.parentItem().mapFromScene(ev.scenePos()).x()
        self.setPos(x, self.pos().y())
        if ev.isFinish():
            self.dropped.emit(x)
