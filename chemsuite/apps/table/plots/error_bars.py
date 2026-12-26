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
"""Error bars, and the means they stand on, drawn over a scatter or line plot's points."""

from __future__ import annotations

from collections.abc import Sequence
from math import hypot

import numpy as np
import pyqtgraph as pg

from chemsuite.apps.table.plotdata.geometry import nearest
from chemsuite.apps.table.plotdata.ink import RGB, ink
from chemsuite.apps.table.plotdata.replicates import Replicates

from .scatter_item import ScatterItem

MEAN_SIZE = 10.0
CAP_SIZE = 9.0
LINE_WIDTH = 1.5
#: over the points and a Line's lines (8), under the selection (10)
BARS_Z, MEANS_Z, CHOSEN_Z = 8.5, 9.0, 10.5


class ErrorBars:
    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.means: Replicates | None = None
        self._bars: list = []
        self._markers: list[ScatterItem] = []
        self._chosen: ScatterItem | None = None
        self._shapes = np.empty(0, dtype=object)
        self.sizes = np.empty(0)  # of the means' markers

    def clear(self) -> None:
        for item in (*self._bars, *self._markers, self._chosen):
            if item is not None:
                self.plot.removeItem(item)
        self._bars, self._markers, self._chosen = [], [], None
        self.means = None

    # -- drawing --------------------------------------------------------------------------------
    def draw_bars(
        self,
        at: np.ndarray,
        middle: np.ndarray,
        low: np.ndarray,
        high: np.ndarray,
        colors: Sequence[RGB],
        color_of: np.ndarray,
        *,
        across: bool = False,
    ) -> None:
        """A bar from *low* to *high* (*across*: along X) with a cap at each end. An end that is
        NaN has no cap and its bar stops at *middle*; with neither end there is no bar."""
        drawn = np.isfinite(low) | np.isfinite(high)
        for code in np.unique(color_of[drawn]):
            mask = drawn & (color_of == code)
            where, ends = np.repeat(at[mask], 2), np.empty(2 * int(mask.sum()))
            ends[0::2] = np.where(np.isfinite(low[mask]), low[mask], middle[mask])
            ends[1::2] = np.where(np.isfinite(high[mask]), high[mask], middle[mask])
            capped = np.column_stack([np.isfinite(low[mask]), np.isfinite(high[mask])]).ravel()
            pen, brush = pg.mkPen(colors[code], width=LINE_WIDTH), pg.mkBrush(*colors[code])
            xs, ys = (ends, where) if across else (where, ends)
            bar = pg.PlotCurveItem(xs, ys, pen=pen, connect="pairs")
            caps = ScatterItem(
                x=xs[capped],
                y=ys[capped],
                symbol="|" if across else "_",
                size=CAP_SIZE,
                pen=None,
                brush=brush,
                pxMode=True,
            )
            for item in (bar, caps):
                item.setZValue(BARS_Z)
                self.plot.addItem(item)
                self._bars.append(item)

    def draw_means(
        self,
        means: Replicates,
        colors: Sequence[RGB],
        color_of: np.ndarray,
        shapes: np.ndarray,
        sizes: np.ndarray | None,
        highlight: RGB,
    ) -> None:
        """A marker on each mean, larger than the replicates behind it."""
        self.means = means
        self._shapes = shapes
        self.sizes = np.full(len(means.n), MEAN_SIZE) if sizes is None else sizes
        palette = np.array([pg.mkBrush(*rgb) for rgb in colors], dtype=object)
        for shape in dict.fromkeys(shapes.tolist()):
            mask = shapes == shape
            marker = ScatterItem(
                x=means.x[mask],
                y=means.y[mask],
                symbol=shape,
                size=MEAN_SIZE if sizes is None else sizes[mask],
                pen=pg.mkPen(ink().strong, width=1.2),
                brush=palette[color_of[mask]],
                pxMode=True,
            )
            marker.setZValue(MEANS_Z)
            self.plot.addItem(marker)
            self._markers.append(marker)
        self._chosen = ScatterItem(
            pen=pg.mkPen(highlight, width=1.6), brush=pg.mkBrush(*highlight, 160), pxMode=True
        )
        self._chosen.setZValue(CHOSEN_Z)
        self.plot.addItem(self._chosen)

    def show_selection(self, chosen: np.ndarray, opacity: float) -> None:
        """*chosen* says which rows are selected: a mean is marked when all of its rows are."""
        for item in (*self._bars, *self._markers):
            item.setOpacity(opacity)
        means = self.means
        if means is None or self._chosen is None:
            return
        whole = np.bincount(means.group, weights=chosen, minlength=len(means.n)) == means.n
        self._chosen.setData(
            x=means.x[whole],
            y=means.y[whole],
            size=self.sizes[whole] + 2,
            symbol=self._shapes[whole],
        )

    # -- the mouse ------------------------------------------------------------------------------
    def hit(
        self, x: float, y: float, sx: float, sy: float, radius: float, other: float
    ) -> int | None:
        """The mean of several rows under the mouse, unless a point *other* pixels away is
        nearer and shows beside the mean's marker."""
        means = self.means
        if means is None:
            return None
        i = nearest(means.x, means.y, x, y, sx, sy, radius)
        if i is None or means.n[i] < 2:
            return None  # a mean of one is that row's own point
        away = hypot((means.x[i] - x) / sx, (means.y[i] - y) / sy)
        return i if away <= max(self.sizes[i] / 2, other) else None
