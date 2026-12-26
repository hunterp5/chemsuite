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
"""The Distribution kind: a column's cumulative curve, or its values against a distribution.

The arithmetic is Qt-free in ``plotdata/distribution.py``. A text column as Color draws a curve
per category, so distributions compare; a click selects the compound nearest the mouse, and a box
or a lasso the compounds inside it.
"""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import TEXT
from chemsuite.apps.table.plotdata.data import categories, log_values, numbers
from chemsuite.apps.table.plotdata.distribution import (
    REFERENCES,
    cumulative,
    quantiles,
    quartile_line,
)
from chemsuite.apps.table.plotdata.geometry import box_mask, lasso_mask, nearest
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.style import DEFAULT_COLOR, category_color

from .legend import Categories, PlotLegend, Section
from .scatter import HIGHLIGHT, SPECIAL, below_zero, brush, shown_value
from .scatter_item import ScatterItem
from .spec import Hover, PlotSpec

HOVER_RADIUS = 10.0
POINT_SIZE = 5.0
# A cumulative curve rises at each value and stays flat until the next: pyqtgraph's "right" holds
# each share rightwards from the value that reached it. Only "left", "right" and "center" are
# drawn — any other name raises inside paint(), where pyqtgraph swallows it and the curve
# silently goes missing, so test_a_cumulative_curve_really_paints paints one.
STEP = "right"


class DistributionRenderer:
    """A cumulative distribution or a Q-Q plot of one number column, a curve per category."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)
        self.x = np.empty(0)
        self.y = np.empty(0)
        self.spec = PlotSpec(kind="distribution")
        self.sections: list[Section] = []
        self.colored = False  # whether a column's categories draw a curve each
        self._items: list = []
        self._legend: PlotLegend | None = None
        self._overlay = ScatterItem(
            pen=pg.mkPen(HIGHLIGHT, width=1.6), brush=brush(HIGHLIGHT, 160), pxMode=True
        )
        self._overlay.setZValue(10)
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole
        self.marker = POINT_SIZE

    @property
    def legend(self) -> PlotLegend | None:
        return self._legend

    def clear(self) -> None:
        for item in self._items:
            self.plot.removeItem(item)
        self._items = []
        self.sections = []
        self.colored = False
        if self._overlay.scene() is not None:
            self.plot.removeItem(self._overlay)
        if self._legend is not None:
            self._legend.detach()
            self._legend = None

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        if not spec.y or spec.y not in table:
            return "Choose a number column."
        values = numbers(table, spec.y, oids)
        nonpositive = 0
        if spec.log_x and spec.view == "cumulative":
            values, nonpositive = log_values(values)
        curves = self._curves(table, spec, oids, values)
        self._draw(curves, spec)
        self._join(curves)
        self._name_axes(spec)
        self.plot.addItem(self._overlay)
        drawn = sum(len(curve) for _label, _rgb, curve in curves)
        parts = [f"{drawn:,} rows"]
        if len(curves) > 1:
            parts.append(f"{len(curves)} curves by {spec.color}")
        left_out = sum(curve.left_out for _label, _rgb, curve in curves)
        if left_out:
            parts.append(f"{left_out:,} blank or not a number")
        unplaced = sum(curve.nonpositive for _label, _rgb, curve in curves)
        if unplaced:
            parts.append(f"{unplaced:,} at or below zero left out (log-normal)")
        return " · ".join(parts + below_zero(nonpositive))

    def _curves(self, table: Table, spec: PlotSpec, oids: np.ndarray, values: np.ndarray) -> list:
        """``(label, color, curve)`` for each category of the Color column, or one for all."""
        groups: list[tuple[str | None, tuple[int, int, int], np.ndarray]] = []
        if spec.color and spec.color in table and table.kind(spec.color) == TEXT:
            cats = categories(table, spec.color, oids, among=self.whole)
            for code, label in enumerate(cats.labels):
                rgb = category_color(code, label, special=SPECIAL)
                groups.append((f"{label} ({cats.counts[code]:,})", rgb, cats.codes == code))
            if spec.legend:
                items = tuple((rgb, label) for label, rgb, _mask in groups)
                self.sections = [Categories(spec.color, items)]
                self._legend = PlotLegend(self.sections)
                self._legend.attach(self.plot)
            self.colored = True
        else:
            groups.append((None, DEFAULT_COLOR, np.ones(len(oids), dtype=bool)))
        made = []
        for label, rgb, mask in groups:
            if spec.view == "qq":
                curve = quantiles(oids[mask], values[mask], spec.reference)
            else:
                curve = cumulative(oids[mask], values[mask])
            made.append((label, rgb, curve))
        return made

    def _draw(self, curves: list, spec: PlotSpec) -> None:
        """Each curve as a step line (cumulative) or as points (Q-Q), and its reference line."""
        for label, rgb, curve in curves:
            if not len(curve):
                continue
            if spec.view == "cumulative":
                item = pg.PlotDataItem(
                    curve.x, curve.y, pen=pg.mkPen(rgb, width=2.0), stepMode=STEP, name=label
                )
            else:
                item = ScatterItem(
                    x=curve.x,
                    y=curve.y,
                    size=self.marker,
                    pen=None,
                    brush=brush(rgb),
                    pxMode=True,
                    name=label,
                )
            self.plot.addItem(item)
            self._items.append(item)
            if spec.view == "qq" and (line := quartile_line(curve)) is not None:
                drawn = pg.PlotDataItem(
                    [line.x0, line.x1], [line.y0, line.y1], pen=pg.mkPen(ink().strong, width=1.2)
                )
                drawn.setZValue(-5)
                self.plot.addItem(drawn)
                self._items.append(drawn)

    def _join(self, curves: list) -> None:
        """Every point of every curve as one set, so a hit maps back to its row."""
        if not curves:
            self.oids = np.empty(0, dtype=np.int64)
            self.x = self.y = np.empty(0)
            return
        self.oids = np.concatenate([curve.oids for _l, _c, curve in curves])
        self.x = np.concatenate([curve.x for _l, _c, curve in curves])
        self.y = np.concatenate([curve.y for _l, _c, curve in curves])

    def _name_axes(self, spec: PlotSpec) -> None:
        if spec.view == "qq":
            self.plot.setLabel("bottom", f"{REFERENCES[spec.reference]} quantile")
            self.plot.setLabel("left", spec.y)
            return
        self.plot.setLabel("bottom", spec.y)
        self.plot.setLabel("left", "Rows at or below (%)")

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = (
            np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected
        )
        mask = (
            np.isin(self.oids, chosen)
            if len(chosen) and len(self.oids)
            else np.zeros(len(self.oids), bool)
        )
        self._overlay.setData(x=self.x[mask], y=self.y[mask], size=self.marker + 3)

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        return self.oids[box_mask(self.x, self.y, x0, x1, y0, y1)]

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        return self.oids[lasso_mask(self.x, self.y, polygon)]

    def _nearest(self, x: float, y: float, sx: float, sy: float) -> int | None:
        return nearest(self.x, self.y, x, y, sx, sy, HOVER_RADIUS)

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        i = self._nearest(x, y, sx, sy)
        return self.oids[[i]] if i is not None else np.empty(0, dtype=np.int64)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._nearest(x, y, sx, sy)
        if i is None:
            return None
        oid, spec = int(self.oids[i]), self.spec
        lines = [f"{spec.y}: {table.cell(spec.y, oid)}"]
        if spec.view == "cumulative":
            lines.append(f"{self.y[i]:.3g}% at or below {shown_value(self.x[i], spec.log_x):.4g}")
        else:
            lines.append(f"{REFERENCES[spec.reference]} quantile: {self.x[i]:.4g}")
        if self.colored:
            lines.append(f"{spec.color}: {table.cell(spec.color, oid)}")
        return Hover(oid, "", tuple(lines))
