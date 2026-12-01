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

"""A scatter plot whose points are pairs of compounds, not rows.

The Plot panel's points are table rows (selecting one selects its row). Some views plot
something about a *pair* instead: a SAS map (similarity against activity difference, one point
per similar pair), a matched-pair scatter (the "from" compound's value against the "to"
compound's). :class:`PairScatter` draws such points, colored by a value, with optional guide
lines that split the plot into labelled quadrants, and says which pair was clicked; what a pair
*is* stays with the panel using it.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPointF, Qt, Signal
from PySide6.QtWidgets import QToolTip, QVBoxLayout, QWidget

from chemsuite.plotting.geometry import nearest
from chemsuite.plotting.style import COLOR_MAPS, DEFAULT_MAP, scale_bins, scale_colors

#: color steps along the map (points share one brush per step: fast for 10⁵ points)
STEPS = 64
#: a click or hover finds the nearest point within this many pixels
PICK_RADIUS = 8
POINT_SIZE = 6
RING = (230, 60, 30)
GUIDE = (120, 120, 120)
NO_VALUE = (170, 170, 170)


def _color_map(key: str) -> pg.ColorMap:
    anchors = COLOR_MAPS.get(key, COLOR_MAPS[DEFAULT_MAP])[1]
    return pg.ColorMap(np.linspace(0.0, 1.0, len(anchors)), [(*c, 255) for c in anchors])


class PairScatter(QWidget):
    """Points ``(x[i], y[i])``, one per pair *i*, colored by ``values[i]``.

    :attr:`picked` carries the index of the pair clicked; :meth:`show_picked` rings pairs
    chosen elsewhere (a list beside it). *describe* (index → lines) gives a point's tooltip.
    """

    picked = Signal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.plot_widget = pg.PlotWidget()
        self.plot_widget.setBackground(None)
        self.plot = self.plot_widget.getPlotItem()
        self.plot.showGrid(x=True, y=True, alpha=0.15)
        self.plot.setMenuEnabled(False)
        self.plot.hideButtons()
        for side in ("bottom", "left"):  # similarity 0.5–0.8, not "500–800 (×0.001)"
            self.plot.getAxis(side).enableAutoSIPrefix(False)
        self.points = pg.ScatterPlotItem(pxMode=True, size=POINT_SIZE, pen=None)
        self.rings = pg.ScatterPlotItem(
            pxMode=True, size=POINT_SIZE + 8, pen=pg.mkPen(RING, width=2), brush=None
        )
        self.rings.setZValue(10)
        self.plot.addItem(self.points)
        self.plot.addItem(self.rings)
        self.x = np.empty(0)
        self.y = np.empty(0)
        self.values = np.empty(0)
        self.describe: Callable[[int], Sequence[str]] | None = None
        self._guides: list[pg.InfiniteLine] = []
        self._labels: list[tuple[pg.TextItem, int, int]] = []  # (label, side of x, side of y)
        self.bar: pg.ColorBarItem | None = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.plot_widget)
        self.plot_widget.scene().sigMouseClicked.connect(self._clicked)
        self.plot_widget.scene().sigMouseMoved.connect(self._moved)
        self.plot.getViewBox().sigRangeChanged.connect(lambda *_: self._place_labels())

    # -- data ------------------------------------------------------------------------------------
    def set_axes(self, x: str, y: str) -> None:
        self.plot.setLabel("bottom", x)
        self.plot.setLabel("left", y)

    def set_pairs(
        self,
        x: np.ndarray,
        y: np.ndarray,
        values: np.ndarray,
        *,
        cmap: str = DEFAULT_MAP,
        title: str = "",
    ) -> None:
        """Draw the pairs, colored along *cmap* by *values* (NaN: gray), with a color bar
        titled *title*."""
        self.x = np.asarray(x, dtype=np.float64)
        self.y = np.asarray(y, dtype=np.float64)
        self.values = np.asarray(values, dtype=np.float64)
        bins, lo, hi = scale_bins(self.values, STEPS)
        brushes = [pg.mkBrush(*rgb, 210) for rgb in scale_colors(STEPS, cmap)]
        gray = pg.mkBrush(*NO_VALUE, 160)
        self.points.setData(
            self.x, self.y, brush=[brushes[b] if b >= 0 else gray for b in bins.tolist()]
        )
        self.rings.setData([], [])
        self._color_bar(lo, hi, cmap, title)
        self.plot.enableAutoRange()
        self._place_labels()

    def _color_bar(self, lo: float, hi: float, cmap: str, title: str) -> None:
        if self.bar is None:
            self.bar = pg.ColorBarItem(
                values=(lo, hi), colorMap=_color_map(cmap), interactive=False, width=12
            )
            self.plot.layout.addItem(self.bar, 2, 5)
        else:
            self.bar.setColorMap(_color_map(cmap))
            self.bar.setLevels((lo, hi))
        self.bar.getAxis("right").setLabel(title)

    def show_picked(self, indices: Sequence[int]) -> None:
        """Ring these pairs (chosen elsewhere)."""
        chosen = [i for i in indices if 0 <= i < len(self.x)]
        self.rings.setData(self.x[chosen], self.y[chosen])

    # -- guides ----------------------------------------------------------------------------------
    def set_guides(self, x: float | None, y: float | None, labels: Sequence[str] = ()) -> None:
        """Dashed lines at *x* and *y* (None: none). With both, *labels* name the quadrants:
        top left, top right, bottom left, bottom right."""
        for line in self._guides:
            self.plot.removeItem(line)
        for label, _sx, _sy in self._labels:
            self.plot.removeItem(label)
        self._guides, self._labels = [], []
        pen = pg.mkPen(GUIDE, width=1, style=Qt.PenStyle.DashLine)
        for value, angle in ((x, 90), (y, 0)):
            if value is not None:
                line = pg.InfiniteLine(pos=value, angle=angle, pen=pen, movable=False)
                self.plot.addItem(line, ignoreBounds=True)
                self._guides.append(line)
        if x is not None and y is not None:
            sides = ((-1, 1), (1, 1), (-1, -1), (1, -1))
            for text, (sx, sy) in zip(labels, sides, strict=False):
                label = pg.TextItem(text, color=GUIDE)
                self.plot.addItem(label, ignoreBounds=True)  # placed by the range, not in it
                self._labels.append((label, sx, sy))
        self._place_labels()

    def _place_labels(self) -> None:
        """Each quadrant's label in its outer corner of the visible range."""
        if not self._labels:
            return
        (x0, x1), (y0, y1) = self.plot.getViewBox().viewRange()
        for label, sx, sy in self._labels:
            label.setPos(x1 if sx > 0 else x0, y1 if sy > 0 else y0)
            label.setAnchor((1.0 if sx > 0 else 0.0, 0.0 if sy > 0 else 1.0))

    # -- the mouse -------------------------------------------------------------------------------
    def nearest(self, scene_pos: QPointF) -> int | None:
        """The pair under *scene_pos* (within :data:`PICK_RADIUS` pixels), if any."""
        box = self.plot.getViewBox()
        if not len(self.x) or not box.sceneBoundingRect().contains(scene_pos):
            return None
        point = box.mapSceneToView(scene_pos)
        sx, sy = box.viewPixelSize()
        return nearest(self.x, self.y, point.x(), point.y(), sx, sy, PICK_RADIUS)

    def _clicked(self, event) -> None:
        if event.button() != Qt.MouseButton.LeftButton:
            return
        i = self.nearest(event.scenePos())
        if i is not None:
            self.show_picked([i])
            self.picked.emit(i)

    def _moved(self, scene_pos: QPointF) -> None:
        i = self.nearest(scene_pos)
        if i is None or self.describe is None:
            QToolTip.hideText()
            return
        view = self.plot_widget.mapFromScene(scene_pos)
        QToolTip.showText(self.plot_widget.mapToGlobal(view), "\n".join(self.describe(i)))
