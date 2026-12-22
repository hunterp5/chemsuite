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
"""The score curve: did the campaign learn?

One question, asked every few seconds while a run goes, so it is drawn here rather than through a
plot of the table: the molecules are not in a table until the campaign ends, and a plot kind of its
own would have to be chosen, configured and kept with the document to answer it. Afterwards the
table's own plots do more — ``Score`` against ``Step``, colored by any endpoint.

Two lines: each step's mean score as REINVENT reported it, and the best mean so far, so a run that
has stopped improving is obvious at a glance. The score is always between 0 and 1 (a desirability),
which is why the y-axis is fixed and the curve of a good run climbs rather than drifts.
"""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import QWidget

from chemsuite.apps.table.generate.learn import StepLine
from chemsuite.apps.table.plotting.style import DEFAULT_COLOR, GREY

#: the plot's margins: room for the axis numbers, and nothing more
LEFT, RIGHT, TOP, BOTTOM = 38, 10, 10, 22
#: the y-axis is a desirability, so it is always the whole range
TICKS = (0.0, 0.25, 0.5, 0.75, 1.0)


class ScoreCurve(QWidget):
    """Each step's mean score, and the best so far."""

    def __init__(self) -> None:
        super().__init__()
        self.setMinimumHeight(150)
        self._points: list[StepLine] = []
        self._wanted = 1

    def set_curve(self, points: list[StepLine], wanted: int) -> None:
        """*points* as the run reported them, over a run of *wanted* steps."""
        self._points = [point for point in points if math.isfinite(point.score)]
        self._wanted = max(1, int(wanted))
        self.update()

    def paintEvent(self, event) -> None:
        del event
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        width = self.width() - LEFT - RIGHT
        height = self.height() - TOP - BOTTOM
        if width <= 0 or height <= 0:
            return
        grid = QColor(*GREY)
        grid.setAlpha(90)
        painter.setPen(QPen(grid, 1))
        painter.setFont(self.font())
        for value in TICKS:
            y = TOP + height * (1.0 - value)
            painter.drawLine(QPointF(LEFT, y), QPointF(LEFT + width, y))
            painter.drawText(
                0, int(y) - 7, LEFT - 6, 14, int(Qt.AlignmentFlag.AlignRight), f"{value:g}"
            )
        last = self._points[-1].step if self._points else 0
        span = max(self._wanted, last, 1)
        painter.drawText(
            LEFT, self.height() - BOTTOM + 4, width, BOTTOM, int(Qt.AlignmentFlag.AlignLeft), "1"
        )
        painter.drawText(
            LEFT,
            self.height() - BOTTOM + 4,
            width,
            BOTTOM,
            int(Qt.AlignmentFlag.AlignRight),
            f"{span:,}",
        )
        if not self._points:
            return

        def at(step: int, score: float) -> QPointF:
            x = LEFT + width * (0.0 if span <= 1 else (step - 1) / (span - 1))
            return QPointF(x, TOP + height * (1.0 - min(max(score, 0.0), 1.0)))

        best = QPainterPath()
        so_far = -math.inf
        for index, point in enumerate(self._points):
            so_far = max(so_far, point.score)
            place = at(point.step, so_far)
            if index == 0:
                best.moveTo(place)
            else:
                best.lineTo(place)
        faded = QColor(*GREY)
        painter.setPen(QPen(faded, 1.5, Qt.PenStyle.DashLine))
        painter.drawPath(best)

        line = QPainterPath()
        for index, point in enumerate(self._points):
            place = at(point.step, point.score)
            if index == 0:
                line.moveTo(place)
            else:
                line.lineTo(place)
        painter.setPen(QPen(QColor(*DEFAULT_COLOR), 2.0))
        painter.drawPath(line)
