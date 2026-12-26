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
"""The Pie kind: one slice per value of a column, sized by rows or by a column's sum.

Where each wedge lies is worked out Qt-free in ``plotdata/pie.py``. **Hole** makes it a donut. The
pie draws no axes and locks its aspect, as the Radar does, so it stays round.
"""

from __future__ import annotations

import math

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QRectF
from PySide6.QtGui import QPainterPath
from PySide6.QtWidgets import QGraphicsPathItem

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.data import categories, numbers
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.pie import MAX_SLICES, Slices, slices
from chemsuite.apps.table.plotdata.stats import AGGREGATES, aggregate
from chemsuite.apps.table.plotdata.style import category_color

from .legend import Categories, PlotLegend, Section
from .scatter import HIGHLIGHT, SPECIAL, brush
from .spec import Hover, PlotSpec

LABEL_AT = 1.12  # where a slice's label sits, in radii from the center
SMALLEST_LABEL = 0.03  # slices below this share are left unlabeled: the text would collide
SQUARE = QRectF(-1.0, -1.0, 2.0, 2.0)  # the unit circle's bounding box


def _wedge(start: float, span: float, hole: float) -> QPainterPath:
    """One slice of the unit circle, from *hole* (0: a pie) out to the rim.

    Qt measures its arcs counterclockwise in a box whose y grows downward, while a plot's y grows
    upward: the view flips the path, so an angle given to ``arcTo`` comes out negated. Both are
    negated here, and ``test_a_pie_draws_each_slice_where_its_label_is`` checks the pixels.
    """
    path = QPainterPath()
    degrees, sweep = -math.degrees(start), -math.degrees(span)
    if hole <= 0:
        path.moveTo(0.0, 0.0)
        path.arcTo(SQUARE, degrees, sweep)
        path.closeSubpath()
        return path
    inside = QRectF(-hole, -hole, 2 * hole, 2 * hole)
    path.arcMoveTo(inside, degrees)
    path.arcTo(inside, degrees, sweep)
    path.arcTo(SQUARE, degrees + sweep, -sweep)
    path.closeSubpath()
    return path


class PieRenderer:
    """A slice per value of a text column, sized by the row count or a number column's sum."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)
        self.codes = np.empty(0, dtype=np.int64)  # slice per row (-1: not in one)
        self.slices: Slices | None = None
        self.spec = PlotSpec(kind="pie")
        self.sections: list[Section] = []
        self.colors: list[tuple[int, int, int]] = []
        self.counts: list[int] = []
        self._items: list = []
        self._legend: PlotLegend | None = None
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole

    @property
    def legend(self) -> PlotLegend | None:
        return self._legend

    @property
    def hole(self) -> float:
        return min(max(self.spec.hole, 0), 90) / 100.0

    def clear(self) -> None:
        for item in self._items:
            self.plot.removeItem(item)
        self._items = []
        self.sections = []
        self.slices = None
        if self._legend is not None:
            self._legend.detach()
            self._legend = None
        self.plot.showAxis("left")
        self.plot.showAxis("bottom")
        self.plot.showGrid(x=True, y=True, alpha=0.15)
        self.plot.getViewBox().setAspectLocked(False)

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        if not spec.x or spec.x not in table:
            return "Choose a text column to divide the pie by."
        self.oids = oids
        cats = categories(table, spec.x, oids, limit=MAX_SLICES, among=self.whole)
        self.codes, self.counts = cats.codes, cats.counts
        counted = not (spec.y and spec.y in table)
        values = None if counted else numbers(table, spec.y, oids)
        how = "count" if counted else "sum"
        summed = aggregate(values, self.codes, len(cats.labels), how)
        self.slices = slices(cats.labels, summed.value)
        self.colors = [
            category_color(code, label, special=SPECIAL) for code, label in enumerate(cats.labels)
        ]
        self._bare_axes()
        if self.slices.problem:
            return self.slices.problem
        if not len(self.slices.starts):
            return "Nothing to divide: the values add up to zero."
        self._draw(spec)
        self._show_legend(spec)
        what = "rows" if counted else f"{AGGREGATES[how].lower()} of {spec.y}"
        parts = [f"{len(cats.labels)} slices of {len(oids):,} rows, by {what}"]
        if not counted:
            blank = len(oids) - int(summed.count.sum())
            if blank:
                parts.append(f"{blank:,} blank or not a number")
        return " · ".join(parts)

    def _bare_axes(self) -> None:
        self.plot.hideAxis("left")
        self.plot.hideAxis("bottom")
        self.plot.showGrid(x=False, y=False)
        self.plot.getViewBox().setAspectLocked(True)

    def _draw(self, spec: PlotSpec) -> None:
        """A wedge per slice, with its share written outside the rim."""
        drawn = self.slices
        if drawn is None:
            return
        hole = self.hole
        for code, (start, span) in enumerate(zip(drawn.starts, drawn.spans, strict=True)):
            if span == 0:
                continue
            item = QGraphicsPathItem(_wedge(start, span, hole))
            item.setBrush(brush(self.colors[code], 220))
            item.setPen(pg.mkPen(*ink().ground, 160))
            item.setToolTip(f"{drawn.labels[code]}: {100 * drawn.shares[code]:.1f}%")
            self.plot.addItem(item)
            self._items.append(item)
            if drawn.shares[code] >= SMALLEST_LABEL:
                self._label(code, start + span / 2, drawn.shares[code])

    def _label(self, code: int, angle: float, share: float) -> None:
        drawn = self.slices
        if drawn is None:
            return
        text = pg.TextItem(
            f"{drawn.labels[code]} {100 * share:.0f}%", color=ink().text, anchor=(0.5, 0.5)
        )
        text.setPos(LABEL_AT * math.cos(angle), LABEL_AT * math.sin(angle))
        self.plot.addItem(text, ignoreBounds=True)
        self._items.append(text)

    def _show_legend(self, spec: PlotSpec) -> None:
        drawn = self.slices
        if not spec.legend or drawn is None:
            return
        items = tuple(
            (self.colors[code], f"{label} ({self.counts[code]:,})")
            for code, label in enumerate(drawn.labels)
        )
        self.sections = [Categories(spec.x or "", items)]
        self._legend = PlotLegend(self.sections)
        self._legend.attach(self.plot)

    # -- the selection --------------------------------------------------------------------------
    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        """A slice holding a selected row is drawn in the highlight color's outline."""
        chosen = (
            np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected
        )
        held: set[int] = set()
        if len(chosen) and len(self.oids):
            mask = np.isin(self.oids, chosen) & (self.codes >= 0)
            held = {int(code) for code in np.unique(self.codes[mask])}
        wedges = [item for item in self._items if isinstance(item, QGraphicsPathItem)]
        for code, item in enumerate(wedges):
            inside = code in held
            item.setPen(pg.mkPen(HIGHLIGHT, width=2.5) if inside else pg.mkPen(*ink().ground, 160))
            item.setOpacity(1.0 if inside or not held else 0.5)

    def _rows_of(self, code: int | None) -> np.ndarray:
        if code is None:
            return np.empty(0, dtype=np.int64)
        return self.oids[self.codes == code]

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        at = self.slices.at(x, y, self.hole) if self.slices is not None else None
        return self._rows_of(at)

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        """The slices the box's center touches: a pie has no points to enclose."""
        return self.hit_point((x0 + x1) / 2, (y0 + y1) / 2, 1.0, 1.0)

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        middle = polygon.mean(axis=0)
        return self.hit_point(float(middle[0]), float(middle[1]), 1.0, 1.0)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        drawn = self.slices
        at = drawn.at(x, y, self.hole) if drawn is not None else None
        if at is None or drawn is None:
            return None
        lines = [f"{100 * drawn.shares[at]:.1f}% of the whole", f"{self.counts[at]:,} rows"]
        if self.spec.y and self.spec.y in table:
            lines.insert(0, f"Sum of {self.spec.y}: {drawn.values[at]:.4g}")
        return Hover(None, drawn.labels[at], tuple(lines))
