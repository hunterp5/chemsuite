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
"""The Scatter Matrix kind: every chosen number column against every other.

Histograms stand on the diagonal, a scatter of each pair below it, and the pair's correlation above
it. The cells of a column share their X range and those of a row their Y range. Past
:data:`MAX_POINTS` over all the scatters, they are shaded by count (as the Density kind) rather than
drawn point by point; selecting works the same.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QPainter, qGray

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER
from chemsuite.apps.table.plotdata.data import numbers
from chemsuite.apps.table.plotdata.ink import Ink, ink
from chemsuite.apps.table.plotdata.style import scale_colors
from chemsuite.apps.table.statistics.columns import (
    CORRELATION_METHODS,
    Correlation,
    correlation_matrix,
)

from .pane_grid import (
    BOTTOM_AXIS,
    CAPTION,
    GAP,
    INNER_AXIS,
    LEAST,
    LEFT_AXIS,
    MARGIN,
    TITLE,
    TITLE_POINTS,
    Caption,
    Pane,
    PaneGrid,
)
from .renderers import DensityRenderer, HistogramRenderer
from .scatter import ScatterRenderer
from .spec import MATRIX_COLUMNS, Hover, PlotSpec

MAX_POINTS = 150_000  # drawn over all the scatters
MARKER = 4.0  # a point's size, in pixels
ROOM = 0.04  # beside the lowest and highest value, as a share of the range
R_MAP, R_STEPS = "coolwarm", 256
R_POINTS = (8, 22)  # the size of r's text: with the cell, between these
#: r's ink on a pale tint and on a deep one, whatever the theme: the tints are the same in each
ON_PALE, ON_DEEP = QColor(40, 40, 40), QColor(255, 255, 255)
DEEP = 125  # the brightness to the eye (0 to 255) below which a tint is deep


class CorrelationCell(pg.GraphicsWidget):
    """r of a pair of columns on its tint."""

    def __init__(self, parent: pg.GraphicsWidget) -> None:
        super().__init__()
        self.setParentItem(parent)
        self.r = np.nan
        self.colors = scale_colors(R_STEPS, R_MAP)

    def show_r(self, r: float) -> None:
        self.r = r
        self.update()

    @property
    def text(self) -> str:
        return f"{self.r:.2f}" if np.isfinite(self.r) else "–"

    def paint(self, painter: QPainter, *_args) -> None:
        area = QRectF(0, 0, self.size().width(), self.size().height())
        color = QColor(*ink().text)
        if np.isfinite(self.r):
            tint = QColor(*self.colors[round((self.r + 1) / 2 * (R_STEPS - 1))])
            painter.fillRect(area, tint)
            color = ON_DEEP if qGray(tint.rgb()) < DEEP else ON_PALE
        font = painter.font()
        small, large = R_POINTS
        font.setPointSizeF(min(max(min(area.width(), area.height()) / 5, small), large))
        painter.setFont(font)
        painter.setPen(color)
        painter.drawText(area, Qt.AlignmentFlag.AlignCenter, self.text)


class ScatterMatrix(PaneGrid):
    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.names: tuple[str, ...] = ()
        self.correlation: Correlation | None = None
        self.shaded = False
        self._rows = np.empty(0, dtype=np.int64)
        self._at: list[tuple[int, int]] = []  # each pane's row and column
        self._fitted: list[tuple[float, float]] = []  # what shows all of each column's values
        self._ranges: list[tuple[float, float]] = []  # and what is shown of them
        self._cells: dict[tuple[int, int], CorrelationCell] = {}
        self._below: list[Caption] = []  # the columns' names, under them and beside the rows
        self._beside: list[Caption] = []

    @property
    def oids(self) -> np.ndarray:
        return self._rows

    def clear(self) -> None:
        for pane in self._made:
            if pane.renderer is not None:
                pane.renderer.clear()
                pane.renderer = None
            pane.plot.setVisible(False)
        self.panes, self._at, self.names = [], [], ()
        self._rows = np.empty(0, dtype=np.int64)
        for item in (*self._cells.values(), *self._below, *self._beside):
            item.setVisible(False)
        self._drop_legend()

    # -- drawing --------------------------------------------------------------------------------
    def build(
        self, table: Table, spec: PlotSpec, oids: np.ndarray, _renderer: Callable, colors: Ink
    ) -> str:
        self.table = table
        self.setBackground(colors.ground)
        every = [c for c in spec.columns if c in table and table.kind(c) == NUMBER]
        names = every[:MATRIX_COLUMNS]
        self.spec = spec
        self.title.show_text(spec.plot_title, TITLE_POINTS)
        if len(names) < 2 or not len(oids):
            self.clear()
            return "Choose at least two number columns." if len(names) < 2 else "No rows."
        self.names, self._rows = tuple(names), oids
        values = [numbers(table, name, oids) for name in names]
        self.correlation = correlation_matrix(names, values, spec.correlation)
        k = len(names)
        self.shaded = len(oids) * k * (k - 1) // 2 > MAX_POINTS
        self._at = [(row, column) for row in range(k) for column in range(row + 1)]
        self._make_panes()
        shared = self._shared_spec(table, spec, oids)
        for pane, (row, column) in zip(self.panes, self._at, strict=True):
            self._draw(pane, table, shared, names[row], names[column])
            for side in ("bottom", "left"):
                axis = pane.plot.getAxis(side)
                axis.setPen(pg.mkPen(colors.text))
                axis.setTextPen(pg.mkPen(colors.text))
                axis.showLabel(False)
        self._show_cells()
        self._show_names()
        self._show_legend(spec)
        self._fitted = [_shown(v) for v in values]
        if self._following or len(self._ranges) != k:
            self._ranges = list(self._fitted)
        self._arrange()
        status = f"{len(oids):,} rows, "
        status += f"the first {k} of {len(every)} columns" if len(every) > k else f"{k} columns"
        if self.shaded:
            status += " · shaded by count: too many points to draw"
            status += ", or to color" if spec.color else ""
        return status

    def _make_panes(self) -> None:
        while len(self._made) < len(self._at):
            pane = self._new_pane()
            pane.header.setVisible(False)
            pane.plot.showGrid(x=False, y=False)  # noise in small cells, and slow to pan
            self._made.append(pane)
        scatter = DensityRenderer if self.shaded else ScatterRenderer
        for i, pane in enumerate(self._made):
            used = i < len(self._at)
            kind = None
            if used:
                row, column = self._at[i]
                kind = HistogramRenderer if row == column else scatter
            if type(pane.renderer) is not kind and pane.renderer is not None:
                pane.renderer.clear()
                pane.renderer = None
            if used and pane.renderer is None:
                pane.renderer = kind(pane.plot)
                if row != column:
                    pane.renderer.marker = MARKER
            pane.plot.setVisible(used)
        self.panes = self._made[: len(self._at)]

    def _draw(self, pane: Pane, table: Table, spec: PlotSpec, across: str, along: str) -> None:
        """One cell: *across* is its row's column, *along* its column's."""
        drawn = pane.renderer
        if isinstance(drawn, HistogramRenderer):
            pane_spec = PlotSpec(kind="histogram", x=along)
        else:
            pane_spec = replace(spec, kind="scatter", x=along, y=across)
        if isinstance(drawn, ScatterRenderer):
            drawn.whole = self._rows  # one color for each value, whichever rows a cell has
        drawn.build(table, pane_spec, self._rows)

    def _show_cells(self) -> None:
        k = len(self.names)
        for row in range(k):
            for column in range(row + 1, k):
                if (row, column) not in self._cells:
                    self._cells[row, column] = CorrelationCell(self.canvas)
        for (row, column), cell in self._cells.items():
            used = column < k
            cell.setVisible(used)
            if used:
                cell.show_r(float(self.correlation.r[row, column]))

    def _show_names(self) -> None:
        while len(self._below) < len(self.names):
            self._below.append(Caption(self.canvas))
            self._beside.append(Caption(self.canvas, vertical=True))
        for captions in (self._below, self._beside):
            for i, caption in enumerate(captions):
                caption.show_text(self.names[i] if i < len(self.names) else "")

    # -- where the cells stand ------------------------------------------------------------------
    def _arrange(self) -> None:
        size = self.canvas.size()
        left, top = MARGIN, MARGIN
        right, bottom = size.width() - MARGIN, size.height() - MARGIN
        if self.legend is not None:
            right -= self.legend.width()
            self.legend.setPos(right, top + (TITLE if self.title.text else 0))
            right -= GAP
        if self.title.text:
            self.title.setGeometry(QRectF(left, top, max(right - left, LEAST), TITLE))
            top += TITLE
        k = len(self.names)
        if not k:
            return
        left += CAPTION + LEFT_AXIS
        bottom -= CAPTION + BOTTOM_AXIS
        width = max((right - left - GAP * (k - 1)) / k, LEAST)
        height = max((bottom - top - GAP * (k - 1)) / k, LEAST)

        def corner(row: int, column: int) -> tuple[float, float]:
            return left + column * (width + GAP), top + row * (height + GAP)

        for pane, (row, column) in zip(self.panes, self._at, strict=True):
            x, y = corner(row, column)
            labeled_y = column == 0 and row > 0  # the first cell is a histogram: counts
            labeled_x = row == k - 1
            beside = LEFT_AXIS if labeled_y else INNER_AXIS
            beneath = BOTTOM_AXIS if labeled_x else INNER_AXIS
            for side, shown in (("left", labeled_y), ("bottom", labeled_x)):
                pane.plot.getAxis(side).setStyle(showValues=shown)
            pane.plot.getAxis("left").setWidth(beside)
            pane.plot.getAxis("bottom").setHeight(beneath)
            pane.plot.setGeometry(QRectF(x - beside, y, width + beside, height + beneath))
            pane.plot.layout.activate()
        for (row, column), cell in self._cells.items():
            if column < k:
                cell.setGeometry(QRectF(*corner(row, column), width, height))
        for i in range(k):
            x, y = corner(i, i)
            self._below[i].setGeometry(QRectF(x, bottom + BOTTOM_AXIS, width, CAPTION))
            self._beside[i].setGeometry(QRectF(MARGIN, y, CAPTION, height))
        self._show_ranges()

    # -- the view -------------------------------------------------------------------------------
    def fit(self) -> None:
        if self.names:
            self._ranges = list(self._fitted)
            self._show_ranges()

    def _show_ranges(self, but: Pane | None = None) -> None:
        with self._quietly():
            for pane, (row, column) in zip(self.panes, self._at, strict=True):
                if pane is but and row != column:
                    continue
                up = self._ranges[row]
                if row == column:
                    counts = pane.renderer.counts
                    up = (0.0, max(float(counts.max()), 1.0) * (1 + ROOM) if len(counts) else 1.0)
                pane.box.setRange(xRange=self._ranges[column], yRange=up, padding=0)
        self.moved.emit()

    def _range_changed(self, moved: Pane) -> None:
        if self._syncing or moved not in self.panes:
            return
        row, column = self._at[self.panes.index(moved)]
        x, y = moved.box.viewRange()
        self._ranges[column] = (x[0], x[1])
        if row != column:
            self._ranges[row] = (y[0], y[1])
        self._show_ranges(but=moved)

    # -- the mouse ----------------------------------------------------------------
    def hover_at(self, pos: QPointF) -> Hover | None:
        for (row, column), cell in self._cells.items():
            if cell.isVisible() and cell.sceneBoundingRect().contains(pos):
                method = CORRELATION_METHODS[self.spec.correlation]
                lines = (f"{method} r = {cell.r:.3f}" if np.isfinite(cell.r) else "No r",)
                lines += (f"{int(self.correlation.n[row, column]):,} rows with both",)
                return Hover(None, f"{self.names[row]} and {self.names[column]}", lines)
        return super().hover_at(pos)


def _shown(values: np.ndarray) -> tuple[float, float]:
    """The range that shows all of *values*, with a little room."""
    finite = values[np.isfinite(values)]
    if not len(finite):
        return 0.0, 1.0
    low, high = float(finite.min()), float(finite.max())
    room = (high - low) * ROOM or max(abs(low), 1.0) * ROOM
    return low - room, high + room
