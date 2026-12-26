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
"""The Parallel Coordinates kind: an axis per number column, each scaled to its own range, and a
line per row.

A range dragged along an axis is a brush: the rows within all the brushes are the selection. When
something else is selected the brushes go, for they would no longer say what is.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pyqtgraph as pg

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER
from chemsuite.apps.table.plotdata.data import numbers
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.parallel import (
    Brush,
    alone,
    inside,
    nearest_line,
    through_box,
    through_lasso,
    unscale,
)
from chemsuite.apps.table.plotdata.stats import unit_scale

from .brushes import NAME_HEIGHT, AxisBrush, AxisName
from .legend import PlotLegend
from .line_picture import LinePicture
from .renderers import picked
from .scatter import DIMMED, HIGHLIGHT, ScatterRenderer
from .scatter_item import ScatterItem
from .spec import PARALLEL_COLUMNS, Hover, PlotSpec

#: rows brushed: past this many, a drag draws a sample of them, and they are selected at its end
MAX_LIVE = 2_000
#: pixels round the axes: half a name beside them, the numbers and names above and below
SIDE, ABOVE, BELOW = 44.0, 48.0, 26.0
NEAR = 6.0  # pixels from a line that still hit it
Lines = tuple[np.ndarray, tuple[int, int, int]]  # which rows, and their color


def _alpha(count: int) -> int:
    """The more lines, the fainter each."""
    return int(np.clip(200 * (100 / max(count, 1)) ** 0.35, 40, 200))


class ParallelRenderer(ScatterRenderer):
    def __init__(self, plot: pg.PlotItem) -> None:
        super().__init__(plot)
        self.columns: list[str] = []
        self.values = np.empty((0, 0))
        self.scaled = np.empty((0, 0))
        self.brushes: dict[str, tuple[float, float]] = {}  # in the column's own units
        self.new_brushes = False  # set from outside: their rows are yet to be selected
        self.axes: list[AxisBrush] = []
        self.names: list[AxisName] = []
        self._numbers: list[tuple[pg.TextItem, pg.TextItem]] = []  # each axis's highest and lowest
        self._room: ScatterItem | None = None  # what the view is fitted to
        self._selected: list = []
        self._chosen = np.empty(0, dtype=np.bool_)
        self._groups_drawn: list[Lines] = []
        self._dragging = False
        #: the user brushed: the rows within the brushes (None: the brushes went by themselves)
        self.brushed: Callable[[np.ndarray | None], None] | None = None
        #: the user moved an axis: the columns drawn, in their new order
        self.reordered: Callable[[list[str]], None] | None = None
        self._box = plot.getViewBox()
        self._box.sigResized.connect(self._resized)

    def clear(self) -> None:
        super().clear()
        numbers_drawn = [text for pair in self._numbers for text in pair]
        for item in (*self.axes, *self.names, *numbers_drawn, *self._selected):
            self.plot.removeItem(item)
        if self._room is not None:
            self.plot.removeItem(self._room)
            self._room = None
        self.axes, self.names, self._numbers, self._selected = [], [], [], []
        self.columns = []
        for side in ("left", "bottom"):
            self.plot.showAxis(side)
        self.plot.showGrid(x=True, y=True, alpha=0.15)
        self._box.setMouseEnabled(True, True)
        self._box.setDefaultPadding()

    # -- drawing --------------------------------------------------------------------------------
    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        every = [c for c in spec.columns if c in table and table.kind(c) == NUMBER]
        columns = every[:PARALLEL_COLUMNS]
        if len(columns) < 2:
            self.oids, self.scaled = np.empty(0, dtype=np.int64), np.empty((0, 0))
            self.x = self.y = np.empty(0)
            self._chosen = np.empty(0, dtype=np.bool_)
            return "Choose at least two number columns."
        self.columns = columns
        values = np.column_stack([numbers(table, c, oids) for c in columns])
        there = np.isfinite(values).any(axis=1)
        self.oids, self.values = oids[there], values[there]
        self.scaled, self._lows, self._highs = unit_scale(list(self.values.T))
        # a row's card stands by the last of its values
        last = len(columns) - 1 - np.argmax(np.isfinite(self.scaled[:, ::-1]), axis=1)
        self.x, self.y = last.astype(np.float64), self.scaled[np.arange(len(last)), last]
        self._take_brushes(spec.brushes)
        self._legend_sections = []
        self._groups_drawn = [
            (mask, rgb) for mask, rgb, _label in self._groups(table, spec) if mask.any()
        ]
        if self._legend_sections and spec.legend:
            self._legend = PlotLegend(self._legend_sections)
            self._legend.attach(self.plot)
        self._draw_axes()
        self._chosen = np.zeros(len(self.oids), dtype=np.bool_)
        self._lay_out()
        self._draw_lines()
        status = f"{len(self.oids):,} rows on "
        shown = len(columns)
        status += f"the first {shown} of {len(every)}" if len(every) > shown else str(shown)
        status += " axes"
        left = len(oids) - len(self.oids)
        return status + (f" · {left:,} rows without a value" if left else "")

    def _take_brushes(self, given: tuple[Brush, ...]) -> None:
        brushes = {name: (low, high) for name, low, high in given if name in self.columns}
        self.new_brushes = bool(brushes) and brushes != self.brushes
        self.brushes = brushes

    def _draw_axes(self) -> None:
        for side in ("left", "bottom"):
            self.plot.hideAxis(side)
        self.plot.showGrid(x=False, y=False)
        self._box.setMouseEnabled(False, False)  # a drag always means a brush, a box or a lasso
        self._box.setDefaultPadding(0)
        self._room = ScatterItem(x=[0, 1], y=[0, 1], size=0, pen=None, brush=None)
        self.plot.addItem(self._room)
        for k, name in enumerate(self.columns):
            low, high = float(self._lows[k]), float(self._highs[k])
            axis = AxisBrush(
                k, lambda at, ends=(low, high): unscale(at, *ends), fixed=not high > low
            )
            axis.changed.connect(lambda ended, k=k: self._brush(k, ended))
            title = AxisName(name)
            title.dropped.connect(lambda x, k=k: self._drop_axis(k, x))
            ends = []
            for value, anchor in ((high, (0.5, 1)), (low, (0.5, 0))):
                text = f"{value:.4g}" if np.isfinite(value) else "–"
                ends.append(pg.TextItem(text, color=ink().faint, anchor=anchor))
            for item in (axis, title, *ends):
                self.plot.addItem(item, ignoreBounds=True)
            self.axes.append(axis)
            self.names.append(title)
            self._numbers.append((ends[0], ends[1]))
        self._show_brushes()

    def _show_brushes(self) -> None:
        for k, (name, axis) in enumerate(zip(self.columns, self.axes, strict=True)):
            span = self.brushes.get(name)
            if span is not None and not axis.fixed:
                low, high = self._lows[k], self._highs[k]
                at = [float(np.clip((v - low) / (high - low), 0, 1)) for v in span]
                axis.show_span((at[0], at[1]))
            else:
                axis.show_span(None)

    def _area(self) -> tuple[float, float]:
        """The axes' area in pixels."""
        beside = 2 * SIDE + (self._legend.width() + 10 if self._legend is not None else 0)
        size = self._box.size()
        return max(size.width() - beside, 20.0), max(size.height() - ABOVE - BELOW, 20.0)

    def _lay_out(self) -> None:
        """Keep the same room for the names and numbers round the axes, whatever the plot's size."""
        if not self.columns or self._room is None:
            return
        gaps = len(self.columns) - 1
        width, height = self._area()
        sx, sy = gaps / width, 1 / height
        size = self._box.size()
        left, bottom = -SIDE * sx, -BELOW * sy
        self._room.setData(
            x=[left, left + size.width() * sx], y=[bottom, bottom + size.height() * sy], size=0
        )
        apart = width / gaps
        for k, (axis, name, (high, low)) in enumerate(
            zip(self.axes, self.names, self._numbers, strict=True)
        ):
            axis.show_scale(sx, sy)
            name.show_scale(sx, sy, max(apart - 6, 12.0))
            name.setPos(k, 1 + (ABOVE - NAME_HEIGHT - 4) * sy)
            high.setPos(k, 1 + 2 * sy)
            low.setPos(k, -2 * sy)

    def _resized(self, *_args) -> None:
        self._lay_out()

    def _draw_lines(self) -> None:
        for item in self._layers:
            self.plot.removeItem(item)
        self._layers = self._drawn(self._groups_drawn, _alpha(len(self.oids)), 0)
        self._dim()

    def _drawn(self, groups: list[Lines], alpha: int, z: float, *, bold: bool = False) -> list:
        """Items for the lines of *groups*, in the plot."""
        codes = np.full(len(self.oids), -1)
        for code, (mask, _rgb) in enumerate(groups):
            codes[mask] = code
        drawn = codes >= 0
        if not drawn.any():
            return []
        colors = [rgb for _mask, rgb in groups]
        items: list = [
            LinePicture(
                self.scaled[drawn], codes[drawn], colors, alpha, bold=bold, quick=self._dragging
            )
        ]
        single = alone(self.scaled) & drawn[:, None]
        for code, rgb in enumerate(colors):  # the values no line shows
            rows, axes = np.nonzero(single & (codes == code)[:, None])
            if len(rows):
                dots = {"size": 5, "pen": None, "brush": pg.mkBrush(*rgb, alpha)}
                items.append(ScatterItem(x=axes.astype(float), y=self.scaled[rows, axes], **dots))
        for item in items:
            item.setZValue(z)
            self.plot.addItem(item, ignoreBounds=True)
        return items

    # -- the selection and the brushes ----------------------------------------------------------
    def within(self) -> np.ndarray:
        """The rows within the brushes."""
        return self.oids[self._within()]

    def _within(self) -> np.ndarray:
        spans = {self.columns.index(name): span for name, span in self.brushes.items()}
        return inside(self.values, spans)

    def brush_setting(self) -> tuple[Brush, ...]:
        return tuple((name, low, high) for name, (low, high) in self.brushes.items())

    def _brush(self, k: int, ended: bool) -> None:
        span = self.axes[k].span
        if span is None:
            self.brushes.pop(self.columns[k], None)
        else:
            low, high = float(self._lows[k]), float(self._highs[k])
            self.brushes[self.columns[k]] = (
                unscale(span[0], low, high),
                unscale(span[1], low, high),
            )
        self._dragging = not ended
        chosen = self._within()
        if self._dragging and np.count_nonzero(chosen) > MAX_LIVE:
            self._chosen = chosen  # the rest of the app is told when the brush is let go
            self._draw_selected()
            self._dim()
        elif self.brushed is not None:
            self.brushed(self.within())

    def _drop_axis(self, k: int, x: float) -> None:
        name = self.columns[k]
        others = [c for c in self.columns if c != name]
        before = sum(1 for i, c in enumerate(self.columns) if c != name and i < x)
        others.insert(before, name)
        self._lay_out()  # the name goes back, if its axis stays
        if others != self.columns and self.reordered is not None:
            self.reordered(others)

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        if not self.columns:
            return
        self._chosen = np.isin(self.oids, picked(selected))
        if self.brushes and not np.array_equal(self._chosen, self._within()):
            self.brushes = {}
            self._show_brushes()
            if self.brushed is not None:
                self.brushed(None)
        self._draw_selected()
        self._dim()

    def _draw_selected(self) -> None:
        for item in self._selected:
            self.plot.removeItem(item)
        rows = np.flatnonzero(self._chosen)
        count = len(rows)
        if self._dragging and count > MAX_LIVE:  # a sample, until the brush is let go
            rows = rows[:: -(-count // MAX_LIVE)]
        mask = np.zeros(len(self.oids), dtype=np.bool_)
        mask[rows] = True
        groups = [(mask, HIGHLIGHT)] if len(rows) else []
        self._selected = self._drawn(groups, min(_alpha(len(rows)) + 55, 255), 5, bold=True)

    def _dim(self) -> None:
        for layer in self._layers:
            layer.setOpacity(DIMMED if self._chosen.any() or self.brushes else 1.0)

    # -- hits -----------------------------------------------------------------------------------
    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        return self.oids[through_box(self.scaled, x0, y0, x1, y1)]

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        return self.oids[through_lasso(self.scaled, polygon)]

    def _nearest(self, x: float, y: float, sx: float, sy: float) -> int | None:
        return nearest_line(self.scaled, x, y, sx, sy, NEAR)

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        i = self._nearest(x, y, sx, sy)
        return self.oids[[i]] if i is not None else np.empty(0, dtype=np.int64)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = None if self._dragging else self._nearest(x, y, sx, sy)
        if i is None:
            return None
        oid = int(self.oids[i])
        return Hover(oid, "", tuple(f"{c}: {table.cell(c, oid)}" for c in self.columns))
