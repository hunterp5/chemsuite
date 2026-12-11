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
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor

from chemsuite.app.plots.panel import PLOT_BACKGROUND, PLOT_INK
from chemsuite.doseresponse.batch import Curve
from chemsuite.doseresponse.points import Points
from chemsuite.plotting.style import DEFAULT_COLOR, log_tick_labels

#: log units drawn beyond the tested concentrations on each side
MARGIN = 0.3
POINT_SIZE = 9
CURVE_STEPS = 200


class LogAxis(pg.AxisItem):
    """Concentrations labeled as the plots label a log axis (decades as plain numbers)."""

    def logTickStrings(self, values, scale, spacing) -> list[str]:
        low, high = self.range
        return log_tick_labels(list(values), abs(high - low))


class CurveView(pg.PlotWidget):
    """Click a point to leave it out of the fit, or bring it back (:attr:`pointClicked`)."""

    #: a point was clicked: its index in the shown :class:`Points`
    pointClicked = Signal(int)

    def __init__(self) -> None:
        super().__init__(axisItems={"bottom": LogAxis("bottom")})
        self.setBackground(PLOT_BACKGROUND)
        plot = self.getPlotItem()
        plot.setMenuEnabled(False)
        plot.hideButtons()
        pen = pg.mkPen(PLOT_INK)
        for side in ("bottom", "left"):
            axis = plot.getAxis(side)
            axis.setPen(pen)
            axis.setTextPen(pen)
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
        self.clear_curve()

    def _clicked(self, _item, spots, *_rest) -> None:
        if len(spots):
            self.pointClicked.emit(int(spots[0].data()))

    def set_labels(self, unit: str) -> None:
        self.getPlotItem().setLabel("bottom", f"Concentration ({unit})")
        self.getPlotItem().setLabel("left", "Response")

    def clear_curve(self) -> None:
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
        x = np.log10(points.conc)
        low, high = float(x.min()) - MARGIN, float(x.max()) + MARGIN
        hollow = pg.mkBrush(PLOT_BACKGROUND)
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
