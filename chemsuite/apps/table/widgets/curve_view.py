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

"""A desirability curve that can be dragged, over a histogram of the values behind it.

A grid of ``low``, ``high``, ``target`` and ``width`` asks a chemist to picture the curve those
numbers make, and says nothing at all about how many of their own compounds it would accept. This
draws both: the curve, the values it scores, and what it scores them — so a shape is chosen by
seeing it rather than by running a campaign and reading the result.

Every handle is a value of the :class:`~chemsuite.apps.table.column_math.mpo.Desirability` at the
point of the curve it controls (:func:`~chemsuite.apps.table.column_math.mpo.handles`), so the
arithmetic lives in the Qt-free ``column_math.mpo`` and this file only turns pixels into values and
back. The MPO dialog and the campaign's objective grid both use it, which is why it is
here and not beside either of them.
"""

from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QKeyEvent,
    QMouseEvent,
    QPainter,
    QPainterPath,
    QPaintEvent,
    QPen,
)
from PySide6.QtWidgets import QSizePolicy, QWidget

from chemsuite.apps.table.column_math.mpo import Desirability, dragged, handles, span, steepened
from chemsuite.apps.table.model.table.numbers import format_general

#: room for the axis numbers, and nothing more
LEFT, RIGHT, TOP, BOTTOM = 34, 10, 10, 18
HANDLE_RADIUS = 5.5
#: how near a handle a press has to be to take hold of it, in pixels
GRAB = 14.0
#: pixels of vertical drag that double a sigmoid's steepness
PINCH = 40.0
BINS = 48
TICKS = (0.0, 0.5, 1.0)
HELP = (
    "Drag a point to change the curve. The middle point of an S-curve bends it: "
    "drag it up for a sharper edge, down for a gentler one."
)


class CurveView(QWidget):
    """One desirability, drawn over the values it would score and draggable by its own points."""

    #: the curve as a drag or a key changed it, while it is happening
    curveChanged = Signal(object)
    #: the drag or the key press has finished, so the change is worth remembering
    released = Signal()

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._curve = Desirability("")
        self._values = np.zeros(0, dtype=np.float64)
        self._counts: np.ndarray | None = None
        self._domain = (0.0, 1.0)
        self._held: str | None = None  # the handle being dragged
        self._last = ""  # the handle the arrow keys move
        self._pinch: tuple[float, Desirability] | None = None  # where a vertical drag began
        self._frozen = False  # a drag is on: leave the axes where they are
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setMouseTracking(True)
        self.setToolTip(HELP)

    def sizeHint(self) -> QSize:
        return QSize(320, 140)

    def minimumSizeHint(self) -> QSize:
        return QSize(180, 120)

    # -- what it shows ------------------------------------------------------------------------
    def curve(self) -> Desirability:
        return self._curve

    def is_dragging(self) -> bool:
        """Whether a handle is being held, so the view is ahead of whatever it reports to."""
        return self._held is not None

    def set_curve(self, curve: Desirability) -> None:
        """Draw *curve*. The axes keep still while a drag is in progress."""
        self._curve = curve
        if not self._frozen:
            self._rescale()
        self.update()

    def set_values(self, values: np.ndarray | None) -> None:
        """The numbers the curve would score, for the histogram and the readout; None for none."""
        if values is None:
            self._values = np.zeros(0, dtype=np.float64)
        else:
            numbers = np.asarray(values, dtype=np.float64)
            self._values = numbers[np.isfinite(numbers)]
        self._rescale()
        self.update()

    def _rescale(self) -> None:
        """The x range to draw: what the values cover and what the curve needs, together."""
        lo, hi = span(self._curve)
        if len(self._values):
            lo = min(lo, float(self._values.min()))
            hi = max(hi, float(self._values.max()))
        if not math.isfinite(lo) or not math.isfinite(hi) or hi <= lo:
            lo, hi = lo - 0.5, lo + 0.5
        self._domain = (lo, hi)
        self._counts = (
            np.histogram(self._values, bins=BINS, range=self._domain)[0]
            if len(self._values)
            else None
        )

    # -- pixels and values --------------------------------------------------------------------
    def _box(self) -> QRectF:
        return QRectF(
            LEFT,
            TOP,
            max(1.0, self.width() - LEFT - RIGHT),
            max(1.0, self.height() - TOP - BOTTOM),
        )

    def _to_x(self, value: float) -> float:
        box = self._box()
        lo, hi = self._domain
        return box.left() + box.width() * (value - lo) / (hi - lo)

    def _to_y(self, value: float) -> float:
        box = self._box()
        return box.bottom() - box.height() * min(max(value, 0.0), 1.0)

    def _value_at(self, x: float) -> float:
        box = self._box()
        lo, hi = self._domain
        return lo + (hi - lo) * (x - box.left()) / box.width()

    def _grab(self, point: QPointF) -> str | None:
        """The handle under *point*, or None: a press on bare canvas moves nothing."""
        best, found = GRAB, None
        for handle in handles(self._curve):
            away = math.hypot(point.x() - self._to_x(handle.x), point.y() - self._to_y(handle.y))
            if away <= best:
                best, found = away, handle.key
        return found

    # -- painting -----------------------------------------------------------------------------
    def paintEvent(self, _event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        palette = self.palette()
        muted = palette.dark().color()
        words = palette.placeholderText().color()  # readable on the window
        box = self._box()

        if self._counts is not None:
            self._paint_histogram(painter, muted)

        faint = QColor(muted)
        faint.setAlpha(70)
        painter.setPen(QPen(faint, 1))
        painter.setFont(self.font())
        for value in TICKS:
            y = self._to_y(value)
            painter.drawLine(QPointF(box.left(), y), QPointF(box.right(), y))
            painter.setPen(words)
            painter.drawText(
                0, int(y) - 7, LEFT - 5, 14, int(Qt.AlignmentFlag.AlignRight), f"{value:g}"
            )
            painter.setPen(QPen(faint, 1))

        self._paint_curve(painter, palette.highlight().color())
        self._paint_handles(painter, palette)
        self._paint_labels(painter, words)
        painter.end()

    def _paint_histogram(self, painter: QPainter, muted: QColor) -> None:
        counts = self._counts
        if counts is None or not counts.size:
            return
        box = self._box()
        peak = float(counts.max()) or 1.0
        width = box.width() / len(counts)
        color = QColor(muted)
        color.setAlpha(80)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(color)
        for index, count in enumerate(counts.tolist()):
            if not count:
                continue
            height = max(1.0, count / peak * box.height())
            left = box.left() + index * width
            painter.drawRect(QRectF(left + 0.5, box.bottom() - height, max(1.0, width - 1), height))

    def _paint_curve(self, painter: QPainter, color: QColor) -> None:
        box = self._box()
        steps = max(120, int(box.width()))  # a sample a pixel, so a step edge reads as vertical
        lo, hi = self._domain
        xs = np.linspace(lo, hi, steps)
        ys = self._curve.score(xs)
        path = QPainterPath()
        for index, (x, y) in enumerate(zip(xs.tolist(), ys.tolist(), strict=True)):
            if not math.isfinite(y):
                continue
            place = QPointF(self._to_x(x), self._to_y(y))
            if index == 0:
                path.moveTo(place)
            else:
                path.lineTo(place)
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.setPen(QPen(color, 2.0))
        painter.drawPath(path)

    def _paint_handles(self, painter: QPainter, palette) -> None:
        highlight = palette.highlight().color()
        for handle in handles(self._curve):
            at = QPointF(self._to_x(handle.x), self._to_y(handle.y))
            held = handle.key == self._held
            painter.setPen(QPen(palette.dark().color(), 1))
            painter.setBrush(highlight if held else palette.button())
            painter.drawEllipse(at, HANDLE_RADIUS, HANDLE_RADIUS)
            if self.hasFocus() and handle.key == self._last:
                painter.setPen(QPen(highlight, 1.5))
                painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.drawEllipse(at, HANDLE_RADIUS + 2.5, HANDLE_RADIUS + 2.5)

    def _paint_labels(self, painter: QPainter, muted: QColor) -> None:
        """Each handle's own value along the bottom, and what the curve scores, top right."""
        box = self._box()
        painter.setPen(muted)
        metrics = painter.fontMetrics()
        taken: list[tuple[float, float]] = []
        for handle in handles(self._curve):
            text = format_general(handle.x)
            width = metrics.horizontalAdvance(text) + 6.0
            left = self._to_x(handle.x) - width / 2
            if any(left < until and left + width > since for since, until in taken):
                continue
            taken.append((left, left + width))
            painter.drawText(
                QRectF(left, box.bottom() + 2, width, BOTTOM - 2),
                int(Qt.AlignmentFlag.AlignCenter),
                text,
            )
        if not len(self._values):
            return
        scores = self._curve.score(self._values)
        scores = scores[np.isfinite(scores)]
        if not len(scores):
            return
        read = (
            f"mean {scores.mean():.2f} · "
            f"{100.0 * float((scores > 0.5).mean()):.0f}% above 0.5 · "
            f"{len(scores):,}"
        )
        # a curve that runs high on the right would read through the text: sit it on the
        # widget's own background instead
        width = metrics.horizontalAdvance(read) + 8.0
        patch = QRectF(box.right() - width, box.top(), width, metrics.height() + 2.0)
        backing = QColor(self.palette().window().color())
        backing.setAlpha(225)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(backing)
        painter.drawRoundedRect(patch, 3, 3)
        painter.setPen(muted)
        painter.drawText(patch, int(Qt.AlignmentFlag.AlignCenter), read)

    # -- interaction --------------------------------------------------------------------------
    def _vertical(self, key: str) -> bool:
        return any(handle.key == key and handle.vertical for handle in handles(self._curve))

    def _change(self, curve: Desirability) -> None:
        if curve != self._curve:
            self.set_curve(curve)
            self.curveChanged.emit(curve)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() != Qt.MouseButton.LeftButton:
            super().mousePressEvent(event)
            return
        found = self._grab(event.position())
        if found is None:
            return
        self._held = self._last = found
        self._frozen = True  # the axes stay put for the whole drag
        self._pinch = (event.position().y(), self._curve) if self._vertical(found) else None
        self.update()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        if self._held is None:
            over = self._grab(event.position()) is not None
            shape = Qt.CursorShape.PointingHandCursor if over else Qt.CursorShape.ArrowCursor
            self.setCursor(shape)
            return
        if self._pinch is not None:
            since, started = self._pinch
            self._change(steepened(started, math.exp((since - event.position().y()) / PINCH)))
        else:
            self._change(dragged(self._curve, self._held, self._value_at(event.position().x())))

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        if self._held is None:
            super().mouseReleaseEvent(event)
            return
        self._held = None
        self._pinch = None
        self._frozen = False
        self._rescale()
        self.update()
        self.released.emit()

    def keyPressEvent(self, event: QKeyEvent) -> None:
        arrows = (Qt.Key.Key_Left, Qt.Key.Key_Right, Qt.Key.Key_Up, Qt.Key.Key_Down)
        key = event.key()
        every = handles(self._curve)
        if key not in arrows or not every:
            super().keyPressEvent(event)
            return
        # the arrows move the handle last touched, or the leftmost one to begin with
        found = [handle for handle in every if handle.key == self._last]
        handle = found[0] if found else every[0]
        self._last = handle.key
        step = 10.0 if event.modifiers() & Qt.KeyboardModifier.ShiftModifier else 1.0
        if handle.vertical:
            if key in (Qt.Key.Key_Left, Qt.Key.Key_Right):
                super().keyPressEvent(event)
                return
            up = key == Qt.Key.Key_Up
            self._change(steepened(self._curve, math.exp(step * (1 if up else -1) / 10.0)))
        else:
            if key in (Qt.Key.Key_Up, Qt.Key.Key_Down):
                super().keyPressEvent(event)
                return
            lo, hi = self._domain
            by = step * (hi - lo) / 100.0 * (1 if key == Qt.Key.Key_Right else -1)
            self._change(dragged(self._curve, handle.key, handle.x + by))
        self.released.emit()
