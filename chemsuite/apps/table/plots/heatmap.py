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
"""The Heatmap plot kind: compounds × number columns as colored cells, optionally clustered,
with the dendrograms beside the rows and above the columns (``plotdata.heatmap``).

In data coordinates each cell is 1 × 1: column *j* spans x = j … j + 1, and the first drawn row
is at the top. The row dendrogram grows to the left of x = 0, the column dendrogram above the
top row.
"""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.data import number_columns, numbers
from chemsuite.apps.table.plotdata.geometry import lasso_mask
from chemsuite.apps.table.plotdata.heatmap import SCALINGS, HeatMatrix, Tree, heat_matrix
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.style import scale_colors

from .renderers import color_map
from .spec import HEATMAP, Hover, PlotSpec

STEPS = 256  # colors along the map
HIGHLIGHT = (230, 70, 20)
MAX_ROW_LABELS = 60  # more rows than this are drawn without their names
TREE_SHARE = 0.18  # a dendrogram's depth, as a share of the cells' width or height
GAP = 0.25  # cells between the matrix and a dendrogram (the selection marks sit in it)


def _tree_xy(tree: Tree) -> tuple[np.ndarray, np.ndarray]:
    """Each merge's three strokes as point pairs, for ``connect="pairs"``."""
    xs, heights = tree.segments[:, 0], tree.segments[:, 1]
    pairs = [0, 1, 1, 2, 2, 3]
    return xs[:, pairs].ravel(), heights[:, pairs].ravel()


def _count(n: int, noun: str) -> str:
    return f"{n:,} {noun}" + ("" if n == 1 else "s")


class HeatmapRenderer:
    """The chosen number columns of the plotted rows; click, box and lasso select rows."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.spec = PlotSpec(kind=HEATMAP)
        self.matrix = HeatMatrix(np.empty(0, dtype=np.int64), (), np.empty((0, 0)), np.empty(0))
        self.oids = np.empty(0, dtype=np.int64)
        self.labels: list[str] = []
        self._items: list = []
        self._marks: pg.BarGraphItem | None = None
        self._bar: pg.ColorBarItem | None = None  # beside the plot, never over the cells

    @property
    def rows(self) -> int:
        return len(self.matrix.oids)

    def clear(self) -> None:
        for item in self._items:
            self.plot.removeItem(item)
        self._items = []
        if self._marks is not None:
            self.plot.removeItem(self._marks)
            self._marks = None
        if self._bar is not None:
            self.plot.layout.removeItem(self._bar)
            if self._bar.scene() is not None:
                self._bar.scene().removeItem(self._bar)
            self._bar = None
        for side in ("bottom", "left"):
            self.plot.getAxis(side).setTicks(None)
        self.plot.showGrid(x=True, y=True, alpha=0.15)

    def _add(self, item) -> None:
        self.plot.addItem(item)
        self._items.append(item)

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        self.plot.showGrid(x=False, y=False)
        self.plot.setLabel("bottom", "")
        self.plot.setLabel("left", "")
        offered = set(number_columns(table))
        names = [n for n in spec.columns if n in offered]
        if not names:
            self.matrix = heat_matrix(oids, [], [])
            self.oids = self.matrix.oids
            return "Choose the number columns to draw."
        m = self.matrix = heat_matrix(
            oids,
            names,
            [numbers(table, n, oids) for n in names],
            scaling=spec.heat_scaling,
            cluster=spec.heat_cluster,
            linkage=spec.heat_linkage,
        )
        self.oids = m.oids
        label = spec.row_labels if spec.row_labels in table else None
        self.labels = [table.cell(label, int(o)) for o in m.oids] if label else []
        if not self.rows:
            return "No rows with a value in the chosen columns."
        lo, hi = self._draw_cells(spec)
        self._draw_trees()
        self._draw_ticks()
        if spec.legend:
            title = "Value" if spec.heat_scaling == "none" else SCALINGS[spec.heat_scaling]
            self._color_bar(lo, hi, spec, title)
        parts = [f"{self.rows:,} rows × {len(m.columns)} columns"]
        if m.left_out:
            parts.append(f"{_count(m.left_out, 'row')} without a value left out")
        if m.filled:
            parts.append(f"{_count(m.filled, 'blank cell')} given the column mean for clustering")
        if m.too_many_rows:
            parts.append("too many rows to cluster: rows in table order")
        return " · ".join(parts)

    def _draw_cells(self, spec: PlotSpec) -> tuple[float, float]:
        shown = self.matrix.shown
        finite = shown[np.isfinite(shown)]
        lo, hi = spec.color_range
        if lo is None:
            lo = float(finite.min()) if len(finite) else 0.0
        if hi is None:
            hi = float(finite.max()) if len(finite) else 1.0
        span = hi - lo if hi > lo else 1.0
        lut = np.array(scale_colors(STEPS, spec.cmap, spec.reverse), dtype=np.uint8)
        with np.errstate(invalid="ignore"):
            index = np.clip((shown - lo) / span * (STEPS - 1), 0, STEPS - 1)
        rgb = lut[np.nan_to_num(index).astype(np.int64)]
        rgb[np.isnan(shown)] = ink().blank
        # ImageItem reads image[x, y] with y upward: columns along x, the first row at the top
        cells = np.ascontiguousarray(rgb.transpose(1, 0, 2)[:, ::-1])
        image = pg.ImageItem(cells, levels=(0, 255))  # the colors as they are, never stretched
        rows, columns = shown.shape
        image.setRect(pg.QtCore.QRectF(0, 0, columns, rows))
        image.setZValue(-5)
        self._add(image)
        return lo, hi

    def _color_bar(self, lo: float, hi: float, spec: PlotSpec, title: str) -> None:
        bar = self._bar = pg.ColorBarItem(
            values=(lo, hi if hi > lo else lo + 1.0),
            colorMap=color_map(spec.cmap, spec.reverse),
            interactive=False,
            width=12,
        )
        self.plot.layout.addItem(bar, 2, 5)
        axis = bar.getAxis("right")
        axis.setPen(pg.mkPen(ink().text))
        axis.setTextPen(pg.mkPen(ink().text))
        axis.setLabel(title, color=pg.mkColor(ink().text).name())

    def _draw_trees(self) -> None:
        m, pen = self.matrix, pg.mkPen(ink().faint, width=1)
        rows, columns = len(m.oids), len(m.columns)
        if m.row_tree is not None:
            leaves, heights = _tree_xy(m.row_tree)
            depth = max(1.0, columns * TREE_SHARE)
            x, y = -GAP - heights * depth, rows - 0.5 - leaves
            self._add(pg.PlotDataItem(x, y, connect="pairs", pen=pen))
        if m.column_tree is not None:
            leaves, heights = _tree_xy(m.column_tree)
            depth = max(1.0, rows * TREE_SHARE)
            x, y = leaves + 0.5, rows + GAP + heights * depth
            self._add(pg.PlotDataItem(x, y, connect="pairs", pen=pen))

    def _draw_ticks(self) -> None:
        m = self.matrix
        rows = len(m.oids)
        self.plot.getAxis("bottom").setTicks([[(j + 0.5, n) for j, n in enumerate(m.columns)]])
        left = [(rows - 0.5 - i, t) for i, t in enumerate(self.labels)]
        self.plot.getAxis("left").setTicks([left if rows <= MAX_ROW_LABELS else []])

    # -- selection ------------------------------------------------------------------------------
    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        if self._marks is not None:
            self.plot.removeItem(self._marks)
            self._marks = None
        picked = (
            np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected
        )
        if not len(picked) or not self.rows:
            return
        drawn = np.flatnonzero(np.isin(self.oids, picked))
        if not len(drawn):
            return
        self._marks = pg.BarGraphItem(
            x0=np.full(len(drawn), -GAP * 0.8),
            y0=self.rows - 1 - drawn,
            width=GAP * 0.6,
            height=1.0,
            brush=pg.mkBrush(*HIGHLIGHT),
            pen=pg.mkPen(None),
        )
        self.plot.addItem(self._marks)

    def _cell(self, x: float, y: float) -> tuple[int, int] | None:
        """``(row index in drawing order, column index)`` under (*x*, *y*), if a cell."""
        rows, columns = self.rows, len(self.matrix.columns)
        if not (0 <= x < columns and 0 <= y < rows):
            return None
        return rows - 1 - int(y), int(x)

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        rows, columns = self.rows, len(self.matrix.columns)
        x0, x1 = sorted((x0, x1))
        y0, y1 = sorted((y0, y1))
        if x1 < 0 or x0 > columns or not rows:
            return np.empty(0, dtype=np.int64)
        bottom, top = max(0, int(np.floor(y0))), min(rows - 1, int(np.ceil(y1)) - 1)
        if top < bottom:
            return np.empty(0, dtype=np.int64)
        return self.oids[rows - 1 - np.arange(top, bottom - 1, -1)]

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        rows, columns = self.rows, len(self.matrix.columns)
        if not rows or not columns:
            return np.empty(0, dtype=np.int64)
        r, c = np.divmod(np.arange(rows * columns), columns)
        inside = lasso_mask(c + 0.5, rows - 0.5 - r, polygon)
        return self.oids[np.unique(r[inside])]

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        cell = self._cell(x, y)
        return self.oids[[cell[0]]] if cell is not None else np.empty(0, dtype=np.int64)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        cell = self._cell(x, y)
        if cell is None:
            return None
        i, j = cell
        m = self.matrix
        raw, shown = float(m.raw[i, j]), float(m.shown[i, j])
        name = m.columns[j]
        lines = [f"{name}: {raw:.4g}" if np.isfinite(raw) else f"{name}: (blank)"]
        if self.spec.heat_scaling != "none" and np.isfinite(shown):
            lines.append(f"{SCALINGS[self.spec.heat_scaling]}: {shown:.3g}")
        title = self.labels[i] if self.labels else ""
        return Hover(int(m.oids[i]), title, tuple(lines))
