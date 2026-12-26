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
#: above this many bars each is thinner than a pixel, so they are drawn as lines rather than
#: filled rectangles: filling a path of 50,000 rectangles takes Qt tens of seconds a frame, and
#: drawing 50,000 separate lines still takes about a second
LINES_ABOVE = 2_000
#: the widest a plot is taken to be, in pixels: thin bars falling in one column become one line
MOST_COLUMNS = 4_000


def _bar_lines(
    ranking: Ranking,
    mask: np.ndarray,
    window: tuple[float, float] | None = None,
    columns: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """The bars of *mask* as one segment each, for ``connect="pairs"``.

    *window* keeps only the ranks in view. With *columns*, the bars left are gathered into that
    many columns across the window and each column becomes one segment, from the lowest value in
    it to the highest. A screen cannot show more than one bar per pixel column, so the picture is
    the same while the painting is bounded by the width of the plot, not by the compounds: the
    window is read again whenever the view moves, so zooming in brings the single bars back.
    """
    ranks = ranking.ranks[mask].astype(float)
    bottom, top = ranking.bottom[mask], ranking.top[mask]
    low_edge, high_edge = window if window else (0.0, float(ranking.ranks[-1]))
    if window is not None:
        inside = (ranks >= low_edge - 1.0) & (ranks <= high_edge + 1.0)
        ranks, bottom, top = ranks[inside], bottom[inside], top[inside]
    if columns > 1 and len(ranks) > columns:
        span = max(high_edge - low_edge, 1.0)
        at = np.clip(((ranks - low_edge) / span * (columns - 1)).astype(np.int64), 0, columns - 1)
        low = np.full(columns, np.inf)
        high = np.full(columns, -np.inf)
        np.minimum.at(low, at, np.minimum(bottom, top))
        np.maximum.at(high, at, np.maximum(bottom, top))
        held = np.isfinite(low)
        ranks = low_edge + np.flatnonzero(held) / (columns - 1) * span
        bottom, top = low[held], high[held]
    x = np.repeat(ranks, 2)
    y = np.empty(2 * len(ranks))
    y[0::2], y[1::2] = bottom, top
    return x, y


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
        self._thin: list[tuple[np.ndarray, pg.PlotCurveItem]] = []  # bars gathered into columns
        self._watching = False
        self._overlay: pg.PlotDataItem | None = None
        self._legend: PlotLegend | None = None
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole
        self.marker = 7.0  # a selected compound's mark, in pixels

    @property
    def legend(self) -> PlotLegend | None:
        return self._legend

    def _columns(self) -> int:
        """How many pixel columns the plot has to draw thin bars into."""
        width = self.plot.getViewBox().boundingRect().width()
        return int(min(max(width, 1.0), MOST_COLUMNS))

    def _window(self) -> tuple[float, float]:
        """The ranks in view, which is all of them until the plot is zoomed or panned."""
        (low, high), _y = self.plot.getViewBox().viewRange()
        return float(low), float(high)

    def _view_moved(self, *_args) -> None:
        """Gather the thin bars again for the ranks now in view."""
        ranking = self.ranking
        if ranking is None:
            return
        window, columns = self._window(), self._columns()
        for mask, item in self._thin:
            x, y = _bar_lines(ranking, mask, window, columns)
            item.setData(x, y, connect="pairs")

    def clear(self) -> None:
        if self._watching:
            self.plot.getViewBox().sigRangeChanged.disconnect(self._view_moved)
            self._watching = False
        self._thin = []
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
        thin = len(ranking) > LINES_ABOVE
        for mask, rgb, label in self._groups(table, spec, oids):
            if not mask.any():
                continue
            if thin:
                # the view has not been ranged over the new bars yet, so the first picture
                # covers the whole ranking; _view_moved narrows it as soon as it settles
                x, y = _bar_lines(ranking, mask, None, self._columns())
                item = pg.PlotCurveItem(x, y, connect="pairs", pen=pg.mkPen(rgb, width=1))
                self._thin.append((mask, item))
            else:
                item = pg.QtWidgets.QGraphicsPathItem(_bars(ranking, mask))
                item.setBrush(brush(rgb, 210))
                item.setPen(outline or pg.mkPen(None))
            item.setToolTip(label or "")
            self.plot.addItem(item)
            self._items.append(item)
        if self._thin and not self._watching:
            self.plot.getViewBox().sigRangeChanged.connect(self._view_moved)
            self._watching = True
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
