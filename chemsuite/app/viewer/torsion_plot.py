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
"""The Browser's torsion histogram: one bond's crystal statistics, its grades, its angle, the
row's conformers, and dragging to turn the bond."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import QSizePolicy, QWidget

from chemsuite.torsions import histogram
from chemsuite.torsions.score import AMBER, GREEN, NO_DATA, RED, Thresholds

#: a grade's color, on the structure and in the plot
COLORS = {
    GREEN: (0.18, 0.63, 0.30),
    AMBER: (0.96, 0.62, 0.08),
    RED: (0.85, 0.16, 0.16),
    NO_DATA: (0.62, 0.62, 0.62),
}


def signed(angle: float) -> float:
    """An angle on [0, 360) as chemists write it, on (-180, 180]."""
    return angle - 360.0 if angle > 180.0 else angle


class TorsionPlot(QWidget):
    """The picked bond's crystal histogram on (-180°, 180°], each angle shaded by its grade
    along the bottom, and a marker at the bond's angle. The row's conformers are ticks above
    the band. Dragging across it emits the angle under the pointer (what-if)."""

    #: an angle on [0, 360) dragged to
    dragged = Signal(float)

    def __init__(self) -> None:
        super().__init__()
        self.setMinimumHeight(130)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self.hist: np.ndarray | None = None
        self.angle: float | None = None
        self.grade = NO_DATA
        self.thresholds = Thresholds()
        self.ticks = np.empty(0)  # every conformer's angle, when the row has several
        self.green_share = ""  # "7 / 10 green", with the ticks
        self.setToolTip(
            "How often crystal structures show this kind of bond at each angle, highest point "
            "at the top; the band along the bottom is the grade each angle would get, and the "
            "line is the bond's own angle. Ticks under the band: each of the row's conformers, "
            "with how many of them are green. Drag across the plot to turn the bond and see "
            "how its grade changes"
        )

    def show_bond(self, hist: np.ndarray | None, angle: float | None, grade: str,
                  ticks: np.ndarray | None = None, green_share: str = "") -> None:  # fmt: skip
        self.hist, self.angle, self.grade = hist, angle, grade
        self.ticks = np.empty(0) if ticks is None else ticks
        self.green_share = green_share
        self.setCursor(
            Qt.CursorShape.SizeHorCursor if hist is not None else Qt.CursorShape.ArrowCursor
        )
        self.update()

    def _grade_of(self, value: float) -> str:
        """The grade of a height on the histogram (relative to its highest point)."""
        if value >= self.thresholds.green:
            return GREEN
        return RED if value < self.thresholds.red else AMBER

    def _area(self) -> QRectF:
        metrics = self.fontMetrics()
        return QRectF(self.rect()).adjusted(8, 8, -8, -(metrics.height() + 6))

    def angle_at(self, x: float) -> float:
        """The angle on [0, 360) under *x*, clamped to the plot."""
        area = self._area()
        f = min(max((x - area.left()) / max(area.width(), 1.0), 0.0), 1.0)
        return (f * 360.0 - 180.0) % 360.0

    def mousePressEvent(self, event) -> None:
        if self.hist is not None and event.button() == Qt.MouseButton.LeftButton:
            self.dragged.emit(self.angle_at(event.position().x()))
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:
        if self.hist is not None and event.buttons() & Qt.MouseButton.LeftButton:
            self.dragged.emit(self.angle_at(event.position().x()))
        super().mouseMoveEvent(event)

    def _x(self, plot: QRectF, angle: float) -> float:
        return plot.left() + (signed(angle) + 180.0) / 360.0 * plot.width()

    def paintEvent(self, _event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        text = self.palette().text().color()
        metrics = self.fontMetrics()
        area = self._area()
        band, rug = 6.0, 7.0  # the grade band, and under it the conformers' ticks
        plot = area.adjusted(0, 0, 0, -band - rug - 4)
        faint = QColor(text)
        faint.setAlphaF(0.35)
        p.setPen(QPen(faint, 1))
        p.drawLine(QPointF(plot.left(), plot.bottom()), QPointF(plot.right(), plot.bottom()))
        for tick in (-180, -120, -60, 0, 60, 120, 180):
            x = plot.left() + (tick + 180) / 360.0 * plot.width()
            label = f"{tick}°"
            width = metrics.horizontalAdvance(label)
            left = min(max(x - width / 2, 0.0), self.width() - width)  # the end labels stay in
            p.setPen(text)
            p.drawText(QPointF(left, area.bottom() + metrics.ascent() + 4), label)
        if self.hist is None:
            return
        # the histogram's bins run 0-360°: turned to start at -180°
        values = np.roll(self.hist, -histogram.BINS // 2)
        xs = plot.left() + (np.arange(histogram.BINS) + 0.5) / histogram.BINS * plot.width()
        ys = plot.bottom() - values * plot.height()
        path = QPainterPath(QPointF(plot.left(), plot.bottom()))
        path.lineTo(QPointF(plot.left(), float(ys[0] + ys[-1]) / 2))
        for x, y in zip(xs.tolist(), ys.tolist(), strict=True):
            path.lineTo(QPointF(x, y))
        path.lineTo(QPointF(plot.right(), float(ys[0] + ys[-1]) / 2))
        path.lineTo(QPointF(plot.right(), plot.bottom()))
        fill = QColor(self.palette().highlight().color())
        fill.setAlphaF(0.35)
        p.setPen(QPen(self.palette().highlight().color(), 1.2))
        p.setBrush(fill)
        p.drawPath(path)
        step = plot.width() / histogram.BINS
        p.setPen(Qt.PenStyle.NoPen)
        for i, value in enumerate(values.tolist()):
            p.setBrush(QColor.fromRgbF(*COLORS[self._grade_of(value)]))
            p.drawRect(QRectF(plot.left() + i * step, plot.bottom() + 2, step + 0.5, band))
        if len(self.ticks) > 1:
            heights = histogram.at(self.hist, self.ticks)  # each tick colored by its grade
            for angle, value in zip(self.ticks.tolist(), heights.tolist(), strict=True):
                x = self._x(plot, angle)
                top = plot.bottom() + band + 3
                p.setPen(QPen(QColor.fromRgbF(*COLORS[self._grade_of(value)]), 2))
                p.drawLine(QPointF(x, top), QPointF(x, top + rug))
            p.setPen(text)
            if self.green_share:
                width = metrics.horizontalAdvance(self.green_share)
                p.drawText(QPointF(plot.right() - width - 4, plot.top() + metrics.ascent()),
                           self.green_share)  # fmt: skip
        if self.angle is not None:
            x = self._x(plot, self.angle)
            p.setPen(QPen(QColor.fromRgbF(*COLORS[self.grade]), 2.5))
            p.drawLine(QPointF(x, plot.top()), QPointF(x, plot.bottom() + band + 2))
