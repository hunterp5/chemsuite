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
"""A torsion histogram: one bond's crystal statistics, its grades, its angle, the row's
conformers, and (in the Browser) dragging to turn the bond."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import QSizePolicy, QWidget

from chemsuite.chem.torsions import histogram
from chemsuite.chem.torsions.energy import Profile, weights
from chemsuite.chem.torsions.graded import COLORS, signed
from chemsuite.chem.torsions.score import AMBER, GREEN, NO_DATA, RED, Thresholds


class TorsionPlot(QWidget):
    """The picked bond's crystal histogram on (-180°, 180°], each angle shaded by its grade
    along the bottom, and a marker at the bond's angle, labeled with the bond and its strain
    (what else is known of it is in the tooltip). The row's conformers are ticks above
    the band. Dragging across it emits the angle under the pointer (what-if), unless it was made
    with *draggable* False (the Macromolecule Viewer's, which only shows)."""

    #: an angle on [0, 360) dragged to
    dragged = Signal(float)

    def __init__(self, draggable: bool = True) -> None:
        super().__init__()
        self.draggable = draggable
        self.setFixedHeight(150)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self.hist: np.ndarray | None = None
        self.angle: float | None = None
        self.grade = NO_DATA
        self.thresholds = Thresholds()
        self.ticks = np.empty(0)  # every conformer's angle, when the row has several
        self.profile: Profile | None = None  # the strain profile, once it has been scanned
        #: a second profile of the same bond, drawn faint under the first: the MMFF94 curve left
        #: beside a GFN2 one, since what the two methods disagree about is the point of asking
        #: for the second (docs/qm/x4-review.md gate 3)
        self.beside: Profile | None = None
        said = (
            "How often crystal structures show this kind of bond at each angle, highest point "
            "at the top; the band along the bottom is the grade each angle would get, and the "
            "line is the bond's own angle. The second line, where it has been worked out, is "
            "what turning this molecule's own bond to each angle costs it: a common angle it "
            "runs low at is one the molecule cannot reach."
        )
        if draggable:  # the Browser's: a row's conformers, and the what-if
            said += (
                " Ticks under the band: each of the row's conformers. Drag across the plot to "
                "turn the bond and see how its grade changes"
            )
        self._said = said
        self.label: tuple[str, str] | None = None  # the marker's: the bond, and its strain
        self.setToolTip(said)

    def show_bond(
        self,
        hist: np.ndarray | None,
        angle: float | None,
        grade: str,
        ticks: np.ndarray | None = None,
        profile: Profile | None = None,
        label: tuple[str, str] | None = None,
        details: str = "",
        beside: Profile | None = None,
    ) -> None:
        """Draw a bond's histogram (None: nothing). *label* is written at the marker, its first
        line bold; *details* opens the tooltip. *beside* is a second profile of the same bond,
        drawn faint under *profile*, and the tooltip then says which curve is which."""
        self.label = label
        self.hist, self.angle, self.grade = hist, angle, grade
        self.ticks = np.empty(0) if ticks is None else ticks
        self.profile = profile if profile else None
        self.beside = beside if beside and self.profile is not None else None
        said = "\n\n".join(part for part in (details, self._drawn_with(), self._said) if part)
        self.setToolTip(said)
        self.setCursor(
            Qt.CursorShape.SizeHorCursor
            if hist is not None and self.draggable
            else Qt.CursorShape.ArrowCursor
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
        if self.draggable and self.hist is not None and event.button() == Qt.MouseButton.LeftButton:
            self.dragged.emit(self.angle_at(event.position().x()))
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:
        if self.draggable and self.hist is not None and event.buttons() & Qt.MouseButton.LeftButton:
            self.dragged.emit(self.angle_at(event.position().x()))
        super().mouseMoveEvent(event)

    def _drawn_with(self) -> str:
        """What worked the profile out, for the tooltip: the pane shows no text of its own, so
        this is the only place a chemist reads which method drew which curve."""
        if self.profile is None:
            return ""
        if self.beside is None:
            return f"The profile was worked out with {self.profile.method}."
        return (
            f"The solid profile was worked out with {self.profile.method}, "
            f"the faint one with {self.beside.method}."
        )

    def _draw_profile(self, p: QPainter, plot: QRectF, profile: Profile, pen: QPen) -> None:
        """One strain profile over the histogram, as a line: the molecule's own energy at each
        angle, read as a Boltzmann weight so the two curves share the plot's axis."""
        values = np.roll(weights(profile.energies), -histogram.BINS // 2)
        xs = plot.left() + (np.arange(histogram.BINS) + 0.5) / histogram.BINS * plot.width()
        ys = plot.bottom() - values * plot.height()
        line = QPainterPath(QPointF(plot.left(), float(ys[0] + ys[-1]) / 2))
        for x, y in zip(xs.tolist(), ys.tolist(), strict=True):
            line.lineTo(QPointF(x, y))
        line.lineTo(QPointF(plot.right(), float(ys[0] + ys[-1]) / 2))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.setPen(pen)
        p.drawPath(line)

    def _x(self, plot: QRectF, angle: float) -> float:
        return plot.left() + (signed(angle) + 180.0) / 360.0 * plot.width()

    def paintEvent(self, _event) -> None:
        if self.hist is None:  # no bond picked, or one without statistics: nothing to draw
            return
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
        if self.profile is not None:
            # The profile is drawn as Boltzmann weights, so it shares the histogram's axis: 1 at
            # the angle the molecule is happiest at, falling away as turning there costs it more.
            if self.beside is not None:  # the method not asked for, under the one that was
                dashed = QPen(faint, 1.4, Qt.PenStyle.DashLine)
                self._draw_profile(p, plot, self.beside, dashed)
            self._draw_profile(p, plot, self.profile, QPen(text, 1.6))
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
        if self.angle is not None:
            x = self._x(plot, self.angle)
            p.setPen(QPen(QColor.fromRgbF(*COLORS[self.grade]), 2.5))
            p.drawLine(QPointF(x, plot.top()), QPointF(x, plot.bottom() + band + 2))
            if self.label is not None:
                self._draw_label(p, plot, x, text)

    def _draw_label(self, p: QPainter, plot: QRectF, x: float, text: QColor) -> None:
        """The marker's label at the top of the plot, on the side of the marker with more room,
        over a wash of the background so a curve behind it does not cross the words."""
        name, strain = self.label
        bold = QFont(self.font())
        bold.setBold(True)
        above, below = QFontMetricsF(bold), QFontMetricsF(self.font())
        pad = 5.0
        width = max(above.horizontalAdvance(name), below.horizontalAdvance(strain)) + 2 * pad
        height = above.height() + below.height() + 4
        left = x + 5 if x < plot.center().x() else x - 5 - width
        box = QRectF(left, plot.top(), width, height)
        wash = QColor(self.palette().window().color())
        wash.setAlphaF(0.8)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(wash)
        p.drawRoundedRect(box, 4, 4)
        p.setPen(text)
        p.setFont(bold)
        p.drawText(QPointF(left + pad, box.top() + 2 + above.ascent()), name)
        p.setFont(self.font())
        p.drawText(QPointF(left + pad, box.top() + 2 + above.height() + below.ascent()), strain)
