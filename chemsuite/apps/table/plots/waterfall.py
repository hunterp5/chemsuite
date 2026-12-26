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
"""The Waterfall kind: a bar per compound, sorted by a column.

Where each bar stands is worked out Qt-free in ``plotdata/waterfall.py``. The bars are painted
as one path per color rather than an item per bar, so tens of thousands of compounds draw in one
pass; a click, a box or a lasso works on the ranked points (rank, value).
"""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6.QtGui import QPainterPath

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import TEXT
from chemsuite.apps.table.plotdata.data import categories, numbers
from chemsuite.apps.table.plotdata.geometry import box_mask, lasso_mask
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.style import DEFAULT_COLOR, category_color
from chemsuite.apps.table.plotdata.waterfall import BAR_WIDTH, ORDERS, Ranking, rank

from .legend import Categories, PlotLegend, Section
from .scatter import HIGHLIGHT, SPECIAL, brush
from .spec import Hover, PlotSpec

OUTLINE_UNTIL = 400  # bars are outlined only while there are few enough for it to be seen


def _bars(ranking: Ranking, mask: np.ndarray) -> QPainterPath:
    """One path over the bars of *mask*: a rectangle from the baseline to each value."""
    path = QPainterPath()
    half = BAR_WIDTH / 2
    ranks = ranking.ranks[mask]
    bottom, top = ranking.bottom[mask], ranking.top[mask]
    for at, low, high in zip(ranks, bottom, top, strict=True):
        path.addRect(at - half, min(low, high), BAR_WIDTH, abs(high - low))
    return path


class WaterfallRenderer:
    """Compounds ranked by a number column, each a bar from the baseline to its value."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)
        self.x = np.empty(0)  # each bar's rank, for the cards and the selection
        self.y = np.empty(0)  # and its value
        self.ranking: Ranking | None = None
        self.spec = PlotSpec(kind="waterfall")
        self.sections: list[Section] = []
        self.labels: list[str] = []  # a category per bar, when colored
        self._items: list = []
        self._overlay: pg.PlotDataItem | None = None
        self._legend: PlotLegend | None = None
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole
        self.marker = 7.0  # a selected compound's mark, in pixels

    @property
    def legend(self) -> PlotLegend | None:
        return self._legend

    def clear(self) -> None:
        for item in (*self._items, self._overlay):
            if item is not None:
                self.plot.removeItem(item)
        self._items = []
        self._overlay = None
        self.sections = []
        self.ranking = None
        if self._legend is not None:
            self._legend.detach()
            self._legend = None

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        if not spec.y or spec.y not in table:
            return "Choose a number column to rank by."
        values = numbers(table, spec.y, oids)
        self.ranking = rank(oids, values, spec.order, spec.baseline)
        ranking = self.ranking
        self.oids, self.y = ranking.oids, ranking.values
        self.x = ranking.ranks
        self._draw(table, spec, oids)
        self.plot.setLabel("bottom", f"Compounds, {ORDERS[spec.order].lower()}")
        self.plot.setLabel("left", spec.y)
        parts = [f"{len(ranking):,} bars"]
        if len(ranking):
            parts.append(f"{ranking.values[0]:.4g} to {ranking.values[-1]:.4g}")
        if ranking.left_out:
            parts.append(f"{ranking.left_out:,} blank or not a number")
        return " · ".join(parts)

    def _draw(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> None:
        """A path of bars per color, and the overlay that marks the selected compounds."""
        ranking = self.ranking
        if ranking is None or not len(ranking):
            return
        outline = pg.mkPen(*ink().ground, 120) if len(ranking) <= OUTLINE_UNTIL else None
        for mask, rgb, label in self._groups(table, spec, oids):
            if not mask.any():
                continue
            item = pg.QtWidgets.QGraphicsPathItem(_bars(ranking, mask))
            item.setBrush(brush(rgb, 210))
            item.setPen(outline or pg.mkPen(None))
            item.setToolTip(label or "")
            self.plot.addItem(item)
            self._items.append(item)
        self._overlay = pg.PlotDataItem(
            [], [], pen=None, symbol="o", symbolSize=self.marker, symbolBrush=HIGHLIGHT
        )
        self._overlay.setZValue(10)
        self.plot.addItem(self._overlay)

    def _groups(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> list:
        """One group of bars per value of the Color column, or all of them in one color."""
        self.labels = []
        n = len(self.oids)
        if not spec.color or spec.color not in table or table.kind(spec.color) != TEXT:
            return [(np.ones(n, dtype=bool), DEFAULT_COLOR, None)]
        cats = categories(table, spec.color, self.oids, among=self.whole)
        colors = [
            category_color(code, label, special=SPECIAL) for code, label in enumerate(cats.labels)
        ]
        self.labels = [cats.labels[code] for code in cats.codes]
        groups = [
            (cats.codes == code, colors[code], f"{label} ({cats.counts[code]:,})")
            for code, label in enumerate(cats.labels)
        ]
        if spec.legend:
            items = tuple((rgb, label) for _mask, rgb, label in groups)
            self.sections = [Categories(spec.color, items)]
            self._legend = PlotLegend(self.sections)
            self._legend.attach(self.plot)
        return groups

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = (
            np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected
        )
        if self._overlay is None:
            return
        mask = (
            np.isin(self.oids, chosen)
            if len(chosen) and len(self.oids)
            else np.zeros(len(self.oids), bool)
        )
        self._overlay.setData(self.x[mask], self.y[mask])
        dimmed = bool(len(chosen)) and bool(
            np.isin(self.oids if self.whole is None else self.whole, chosen).any()
        )
        for item in self._items:
            item.setOpacity(0.45 if dimmed else 1.0)

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        return self.oids[box_mask(self.x, self.y, x0, x1, y0, y1)]

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        return self.oids[lasso_mask(self.x, self.y, polygon)]

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        at = self.ranking.at(x, y) if self.ranking is not None else None
        return self.oids[[at]] if at is not None else np.empty(0, dtype=np.int64)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        at = self.ranking.at(x, y) if self.ranking is not None else None
        if at is None or self.ranking is None:
            return None
        oid = int(self.oids[at])
        lines = [f"{self.spec.y}: {table.cell(self.spec.y, oid)}", f"Rank {at + 1:,}"]
        if self.labels:
            lines.append(f"{self.spec.color}: {self.labels[at]}")
        return Hover(oid, "", tuple(lines))
