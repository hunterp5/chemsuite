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
"""One compound's curve on a log concentration axis: its points (hollow when left out), the
fitted 4PL, and the IC50 with its 95% CI as a band."""

from __future__ import annotations

import math

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QEvent, Qt, Signal
from PySide6.QtGui import QColor

from chemsuite.apps.table.doseresponse.batch import Curve
from chemsuite.apps.table.doseresponse.points import Points
from chemsuite.apps.table.plotdata.style import DEFAULT_COLOR
from chemsuite.apps.table.plots.log_axis import PlotAxis
from chemsuite.apps.table.plots.panel import follow_theme, paint_axes

#: log units drawn beyond the tested concentrations on each side
MARGIN = 0.3
POINT_SIZE = 9
CURVE_STEPS = 200


class CurveView(pg.PlotWidget):
    """Click a point to leave it out of the fit, or bring it back (:attr:`pointClicked`)."""

    #: a point was clicked: its index in the shown :class:`Points`
    pointClicked = Signal(int)
    _ready = False  # Qt can report a palette while the view is still being made

    def __init__(self) -> None:
        super().__init__(axisItems={side: PlotAxis(side) for side in ("bottom", "left")})
        plot = self.getPlotItem()
        plot.setMenuEnabled(False)
        plot.hideButtons()
        self._shown: tuple | None = None  # what show_curve drew, for a change of theme
        plot.getAxis("bottom").setLogMode(True)  # labels only: the x values are log10 already
        color = QColor(*DEFAULT_COLOR)
        band = QColor(color)
        band.setAlpha(40)
        self.band = pg.LinearRegionItem(movable=False, brush=pg.mkBrush(band), pen=pg.mkPen(None))
        self.line = pg.InfiniteLine(angle=90, pen=pg.mkPen(color, style=Qt.PenStyle.DashLine))
        self.curve = pg.PlotDataItem(pen=pg.mkPen(color, width=2))
        self.scatter = pg.ScatterPlotItem(size=POINT_SIZE, hoverable=True)
        self.scatter.sigClicked.connect(self._clicked)
        for item in (self.band, self.line, self.curve, self.scatter):
            plot.addItem(item)
        self._color = color
        self._restyle()
        self.clear_curve()
        self._ready = True

    def _restyle(self) -> None:
        self._ink = follow_theme(self)
        paint_axes(self, [self.getPlotItem().getAxis(s) for s in ("bottom", "left")], self._ink)

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange and self._ready:
            self._restyle()
            if self._shown is not None:
                self.show_curve(*self._shown)

    def _clicked(self, _item, spots, *_rest) -> None:
        if len(spots):
            self.pointClicked.emit(int(spots[0].data()))

    def set_labels(self, unit: str) -> None:
        self.getPlotItem().setLabel("bottom", f"Concentration ({unit})")
        self.getPlotItem().setLabel("left", "Response")

    def clear_curve(self) -> None:
        self._shown = None
        self.scatter.setData([])
        self.curve.setData([], [])
        self.line.hide()
        self.band.hide()

    def show_curve(
        self, points: Points, curve: Curve | None, ci: tuple[float, float] | None
    ) -> None:
        """*points*, the fit when *curve* is worth drawing, and the IC50 with its CI *ci*
        (log10; an open side is infinite) when it is reported unqualified."""
        self.clear_curve()
        if not len(points):
            return
        self._shown = (points, curve, ci)
        x = np.log10(points.conc)
        low, high = float(x.min()) - MARGIN, float(x.max()) + MARGIN
        hollow = pg.mkBrush(self._ink.ground)
        filled = pg.mkBrush(self._color)
        spots = [
            {"pos": (float(xi), float(yi)), "data": i,
             "brush": hollow if out else filled, "pen": pg.mkPen(self._color, width=1.5)}
            for i, (xi, yi, out) in enumerate(zip(x, points.resp, points.excluded, strict=True))
        ]  # fmt: skip
        self.scatter.setData(spots)
        if curve is not None and curve.drawn:
            xs = np.linspace(low, high, CURVE_STEPS)
            self.curve.setData(xs, curve.fit.predict(xs))
            shown = not curve.verdict.qualifier and math.isfinite(curve.fit.log_ic50)
            if shown:
                self.line.setValue(curve.fit.log_ic50)
                self.line.show()
            if shown and ci is not None and not any(math.isnan(v) for v in ci):
                self.band.setRegion((max(ci[0], low), min(ci[1], high)))
                self.band.show()
        self.getPlotItem().setXRange(low, high, padding=0)
        self.getPlotItem().enableAutoRange(axis="y")
