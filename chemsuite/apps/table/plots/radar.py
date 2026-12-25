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
"""The Radar kind: number columns as spokes, the mean and the selected rows as outlines."""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPointF
from PySide6.QtGui import QColor, QPolygonF
from PySide6.QtWidgets import QGraphicsPolygonItem

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER
from chemsuite.apps.table.plotdata.data import numbers
from chemsuite.apps.table.plotdata.geometry import box_mask, lasso_mask, nearest
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.stats import unit_scale
from chemsuite.apps.table.plotdata.style import category_color

from .renderers import picked
from .scatter import HOVER_RADIUS
from .scatter_item import ScatterItem
from .spec import Hover, PlotSpec


class RadarRenderer:
    """Several number columns as spokes, each scaled to its own range (center: lowest value,
    rim: highest). Shows the mean of the plotted rows, and each selected row (up to
    ``MAX_ROWS``) as its own outline."""

    MAX_ROWS = 12
    RINGS = (0.25, 0.5, 0.75, 1.0)

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)
        self.spec = PlotSpec(kind="radar")
        self.columns: list[str] = []
        self.scaled = np.empty((0, 0))
        self.lows = np.empty(0)
        self.highs = np.empty(0)
        self._frame: list = []  # spokes, rings and labels
        self._shapes: list = []  # the mean and the selected rows
        self._vx = np.empty(0)  # outline corners for hover and hit tests
        self._vy = np.empty(0)
        self._voids = np.empty(0, dtype=np.int64)  # row per corner (-1: the mean)
        self._vaxis = np.empty(0, dtype=np.int64)
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole

    def clear(self) -> None:
        for item in self._frame + self._shapes:
            self.plot.removeItem(item)
        self._frame, self._shapes = [], []
        self.plot.showAxis("left")
        self.plot.showAxis("bottom")
        self.plot.showGrid(x=True, y=True, alpha=0.15)
        self.plot.getViewBox().setAspectLocked(False)

    def _angles(self) -> np.ndarray:
        n = len(self.columns)
        return np.pi / 2 - 2 * np.pi * np.arange(n) / n  # first spoke straight up, clockwise

    def _corners(self, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        r = np.nan_to_num(values, nan=0.0)
        angles = self._angles()
        return r * np.cos(angles), r * np.sin(angles)

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        self.columns = [c for c in spec.columns if c in table and table.kind(c) == NUMBER]
        if len(self.columns) < 3:
            return "Choose at least three number columns for the axes."
        self.oids = oids
        self.scaled, self.lows, self.highs = unit_scale(
            [numbers(table, c, oids) for c in self.columns],
            None if self.whole is None else [numbers(table, c, self.whole) for c in self.columns],
        )
        self.plot.hideAxis("left")
        self.plot.hideAxis("bottom")
        self.plot.showGrid(x=False, y=False)
        self.plot.getViewBox().setAspectLocked(True)
        self._draw_frame()
        return f"{len(oids):,} rows on {len(self.columns)} axes"

    def _draw_frame(self) -> None:
        line = (150, 150, 150)
        angles = self._angles()
        # invisible corners: fitting the view to the data keeps room for the axis labels
        room = ScatterItem(x=[-1.6, 1.6], y=[-1.25, 1.25], size=0, pen=None, brush=None)
        self.plot.addItem(room)
        self._frame.append(room)
        for ring in self.RINGS:
            xs = np.append(ring * np.cos(angles), ring * np.cos(angles[0]))
            ys = np.append(ring * np.sin(angles), ring * np.sin(angles[0]))
            item = pg.PlotDataItem(xs, ys, pen=pg.mkPen(*line, 90, width=1))
            self.plot.addItem(item)
            self._frame.append(item)
        for name, angle in zip(self.columns, angles, strict=True):
            spoke = pg.PlotDataItem(
                [0, np.cos(angle)], [0, np.sin(angle)], pen=pg.mkPen(*line, 140, width=1)
            )
            self.plot.addItem(spoke)
            cx, cy = np.cos(angle), np.sin(angle)
            anchor = (0.5 - 0.5 * cx, 0.5 + 0.5 * cy)
            label = pg.TextItem(name, color=ink().faint, anchor=anchor)
            label.setPos(1.08 * cx, 1.08 * cy)
            # Text is sized in pixels: in a pane not yet laid out it would span a huge range,
            # and fitting the view to it drew the radar tiny. The "room" corners keep space.
            self.plot.addItem(label, ignoreBounds=True)
            self._frame += [spoke, label]

    def _outline(self, values: np.ndarray, rgb, alpha: int, width: float, oid: int) -> None:
        xs, ys = self._corners(values)
        item = pg.PlotDataItem(
            np.append(xs, xs[0]),
            np.append(ys, ys[0]),
            pen=pg.mkPen(rgb, width=width),
            fillLevel=None,
            symbol="o",
            symbolSize=5,
            symbolPen=None,
            symbolBrush=pg.mkBrush(*rgb, 230),
        )
        fill = QGraphicsPolygonItem(QPolygonF([QPointF(x, y) for x, y in zip(xs, ys, strict=True)]))
        fill.setBrush(QColor(*rgb, alpha))
        fill.setPen(pg.mkPen(None))
        for shape in (fill, item):
            self.plot.addItem(shape)
            self._shapes.append(shape)
        self._vx = np.append(self._vx, xs)
        self._vy = np.append(self._vy, ys)
        self._voids = np.append(self._voids, np.full(len(xs), oid))
        self._vaxis = np.append(self._vaxis, np.arange(len(xs)))

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        for item in self._shapes:
            self.plot.removeItem(item)
        self._shapes = []
        self._vx, self._vy = np.empty(0), np.empty(0)
        self._voids = np.empty(0, dtype=np.int64)
        self._vaxis = np.empty(0, dtype=np.int64)
        if len(self.columns) < 3 or not len(self.oids):
            return
        with np.errstate(all="ignore"):
            mean = np.nanmean(self.scaled, axis=0)
        self._outline(mean, (120, 120, 120), 50, 2.0, -1)
        chosen = picked(selected)
        rows = np.flatnonzero(np.isin(self.oids, chosen))[: self.MAX_ROWS] if len(chosen) else []
        for n, row in enumerate(rows):
            rgb = category_color(n, str(n), special=())
            self._outline(self.scaled[row], rgb, 35, 1.8, int(self.oids[row]))

    def _nearest(self, x: float, y: float, sx: float, sy: float) -> int | None:
        return nearest(self._vx, self._vy, x, y, sx, sy, HOVER_RADIUS)

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        inside = box_mask(self._vx, self._vy, x0, x1, y0, y1)
        return np.unique(self._voids[inside & (self._voids >= 0)])

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        inside = lasso_mask(self._vx, self._vy, polygon)
        return np.unique(self._voids[inside & (self._voids >= 0)])

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        i = self._nearest(x, y, sx, sy)
        if i is None or self._voids[i] < 0:
            return np.empty(0, dtype=np.int64)
        return self._voids[[i]]

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._nearest(x, y, sx, sy)
        if i is None:
            return None
        oid, axis = int(self._voids[i]), int(self._vaxis[i])
        name = self.columns[axis]
        if oid < 0:
            with np.errstate(all="ignore"):
                mean = np.nanmean(numbers(table, name, self.oids))
            span = f"{self.lows[axis]:.4g} to {self.highs[axis]:.4g}"
            return Hover(None, "Mean of the plotted rows", (f"{name}: {mean:.4g} ({span})",))
        lines = tuple(f"{c}: {table.cell(c, oid)}" for c in self.columns)
        return Hover(oid, "", lines)
