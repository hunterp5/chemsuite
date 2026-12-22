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
"""A square matrix of named variables drawn as a heatmap, such as the Statistics Correlation
tab's r: a fixed −1 … 1 diverging scale, r printed in the cells while they hold it, and the
variables optionally ordered so the strongly correlated ones sit together."""

from __future__ import annotations

import math

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QEvent, QPointF, Signal
from PySide6.QtWidgets import QVBoxLayout, QWidget

from chemsuite.apps.table.plots.panel import follow_theme, paint_axes
from chemsuite.apps.table.plotting.heatmap import correlation_order
from chemsuite.apps.table.plotting.style import scale_colors

CMAP = "coolwarm"
STEPS = 256  # colors along the scale
CELL_INK = (40, 40, 40)  # the r in a pale cell
MAX_TEXT = 16  # more variables than this are drawn without their r in the cells


class MatrixPlot(QWidget):
    """:meth:`set_matrix` draws it; :attr:`cellDoubleClicked` gives the variables' indices in
    the matrix as it was handed over, whatever order they are drawn in."""

    cellDoubleClicked = Signal(int, int)
    _ready = False  # Qt can report a palette while the widget is still being made

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.widget = pg.PlotWidget()
        self.plot = self.widget.getPlotItem()
        self.plot.setMenuEnabled(False)
        self.plot.hideButtons()
        self.plot.layout.setContentsMargins(8, 12, 8, 8)  # room for the color bar's ends
        self.plot.getViewBox().setMouseEnabled(x=False, y=False)
        self.plot.getViewBox().invertY(True)  # the first variable at the top
        self.names: tuple[str, ...] = ()
        self.r = np.empty((0, 0))
        self.n = np.empty((0, 0), dtype=np.int64)
        self.order = np.empty(0, dtype=np.int64)  # drawn position -> index in the matrix
        self._items: list = []
        colors = scale_colors(STEPS, CMAP)
        scale = pg.ColorMap(np.linspace(0.0, 1.0, STEPS), [(*c, 255) for c in colors])
        bar = self.bar = pg.ColorBarItem(
            values=(-1.0, 1.0), colorMap=scale, interactive=False, width=12
        )
        self.plot.layout.addItem(bar, 2, 5)
        self._cluster = False
        self._restyle()
        self._ready = True
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.widget)
        scene = self.widget.scene()
        scene.sigMouseMoved.connect(self._moved)
        scene.sigMouseClicked.connect(self._clicked)

    def _restyle(self) -> None:
        axes = [self.plot.getAxis("bottom"), self.plot.getAxis("left"), self.bar.getAxis("right")]
        self._ink = follow_theme(self)
        paint_axes(self.widget, axes, self._ink)

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange and self._ready:
            self._restyle()
            self.set_matrix(self.names, self.r, self.n, cluster=self._cluster)

    @property
    def count(self) -> int:
        return len(self.names)

    def set_matrix(
        self, names: tuple[str, ...], r: np.ndarray, n: np.ndarray, *, cluster: bool = False
    ) -> None:
        for item in self._items:
            self.plot.removeItem(item)
        self._items = []
        self._cluster = cluster
        self.names, self.r, self.n = tuple(names), np.asarray(r), np.asarray(n)
        k = len(self.names)
        self.order = correlation_order(self.r) if cluster else np.arange(k, dtype=np.int64)
        if not k:
            for side in ("bottom", "left"):
                self.plot.getAxis(side).setTicks([[]])
            return
        shown = self.r[np.ix_(self.order, self.order)]
        lut = np.array(scale_colors(STEPS, CMAP), dtype=np.uint8)
        with np.errstate(invalid="ignore"):
            index = np.clip((shown + 1.0) / 2.0 * (STEPS - 1), 0, STEPS - 1)
        rgb = lut[np.nan_to_num(index).astype(np.int64)]
        rgb[np.isnan(shown)] = self._ink.blank  # too few rows, or a constant column
        cells = np.ascontiguousarray(rgb.transpose(1, 0, 2))  # image[x, y]
        image = pg.ImageItem(cells, levels=(0, 255))  # the colors as they are, never stretched
        image.setRect(pg.QtCore.QRectF(0, 0, k, k))
        self._add(image)
        if k <= MAX_TEXT:
            for row in range(k):
                for column in range(k):
                    value = float(shown[row, column])
                    if not math.isfinite(value):
                        continue
                    ink = (255, 255, 255) if abs(value) > 0.6 else CELL_INK
                    text = pg.TextItem(f"{value:.2f}", color=ink, anchor=(0.5, 0.5))
                    text.setPos(column + 0.5, row + 0.5)
                    self._add(text)
        ticks = [[(i + 0.5, self.names[j]) for i, j in enumerate(self.order)]]
        for side in ("bottom", "left"):
            self.plot.getAxis(side).setTicks(ticks)
        self.plot.setRange(xRange=(0, k), yRange=(0, k), padding=0.02)

    def _add(self, item) -> None:
        self.plot.addItem(item)
        self._items.append(item)

    def cell_at(self, x: float, y: float) -> tuple[int, int] | None:
        """``(row, column)`` in the matrix as handed over, under the view point (*x*, *y*)."""
        k = self.count
        if not (0 <= x < k and 0 <= y < k):
            return None
        return int(self.order[int(y)]), int(self.order[int(x)])

    def tip(self, row: int, column: int) -> str:
        a, b = self.names[row], self.names[column]
        text = f"{a} vs {b}\nr = {float(self.r[row, column]):.4f}\nn = {int(self.n[row, column]):,}"
        return text if row == column else f"{text}\nDouble-click to plot the pair."

    def _view_point(self, scene_pos: QPointF) -> QPointF:
        return self.plot.getViewBox().mapSceneToView(scene_pos)

    def _moved(self, scene_pos: QPointF) -> None:
        point = self._view_point(scene_pos)
        cell = self.cell_at(point.x(), point.y())
        self.widget.setToolTip(self.tip(*cell) if cell is not None else "")

    def _clicked(self, event) -> None:
        if not event.double():
            return
        point = self._view_point(event.scenePos())
        cell = self.cell_at(point.x(), point.y())
        if cell is not None:
            self.cellDoubleClicked.emit(*cell)
