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
"""What each plot type draws, and which rows a click, box, lasso or hover hits.

A renderer draws into a pyqtgraph ``PlotItem`` from table data and answers hit tests in data
coordinates with row oids; the panel owns the controls and the shared selection.

Scatter points are drawn as a few *layers* (one per color step or category) rather than one
brush per point: pyqtgraph then draws 200k points quickly.
"""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER
from chemsuite.apps.table.plotdata.data import (
    categories,
    log_values,
    numbers,
    xy,
)
from chemsuite.apps.table.plotdata.geometry import box_mask, jitter, lasso_mask
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.stats import (
    AGGREGATES,
    aggregate,
    bin_of,
    box_stats,
    density_edges,
    density_grid,
    fit_distribution,
    histogram_edges,
)
from chemsuite.apps.table.plotdata.style import (
    COLOR_MAPS,
    DEFAULT_COLOR,
    DEFAULT_MAP,
)

from .scatter import (
    HIGHLIGHT,
    POINT_SIZE,
    LineRenderer,
    ScatterRenderer,
    any_chosen,
    below_zero,
    brush,
    shown_value,
)
from .scatter_item import ScatterItem
from .spec import Hover, PlotSpec


def color_map(key: str, reverse: bool = False) -> pg.ColorMap:
    """A color map of :data:`COLOR_MAPS` for pyqtgraph images."""
    anchors = COLOR_MAPS.get(key, COLOR_MAPS[DEFAULT_MAP])[1]
    colors = anchors[::-1] if reverse else anchors
    return pg.ColorMap(np.linspace(0.0, 1.0, len(colors)), [(*c, 255) for c in colors])


class HistogramRenderer:
    """Counts per bin for a number column, or per value for a text column (a bar chart)."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)
        self.bins = np.empty(0, dtype=np.int64)  # bin per oid (-1: not drawn)
        self.left = np.empty(0)
        self.right = np.empty(0)
        self.counts = np.empty(0)
        self.labels: list[str] | None = None
        self.spec = PlotSpec(kind="histogram")
        self._bars: pg.BarGraphItem | None = None
        self._overlay: pg.BarGraphItem | None = None
        self._curve: pg.PlotDataItem | None = None
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole

    def clear(self) -> None:
        for item in (self._bars, self._overlay, self._curve):
            if item is not None:
                self.plot.removeItem(item)
        self._bars = self._overlay = self._curve = None
        self.plot.getAxis("bottom").setTicks(None)

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        if not spec.x or spec.x not in table:
            return "Choose a column."
        self.oids = oids
        if table.kind(spec.x) == NUMBER:
            values = numbers(table, spec.x, oids)
            values, below = log_values(values) if spec.log_x else (values, 0)
            every = values
            if self.whole is not None:
                every = numbers(table, spec.x, self.whole)
                every = log_values(every)[0] if spec.log_x else every
            edges = histogram_edges(every, spec.bins)
            self.bins = bin_of(values, edges)
            self.left, self.right = edges[:-1], edges[1:]
            self.labels = None
            missing = int((self.bins < 0).sum()) - below
            curve = spec.curve if not spec.log_x else None
            fit = fit_distribution(values, curve) if curve else None
        else:
            cats = categories(table, spec.x, oids, limit=40, among=self.whole)
            self.bins = cats.codes
            positions = np.arange(len(cats.labels), dtype=float)
            self.left, self.right = positions - 0.4, positions + 0.4
            self.labels = cats.labels
            self.plot.getAxis("bottom").setTicks(
                [[(i, label[:18]) for i, label in enumerate(cats.labels)]]
            )
            missing = below = 0
            fit = None
        nbins = len(self.left)
        self.counts = np.bincount(self.bins[self.bins >= 0], minlength=nbins).astype(float)
        self._bars = pg.BarGraphItem(
            x0=self.left,
            x1=self.right,
            height=self.counts,
            brush=brush(DEFAULT_COLOR, 190),
            pen=pg.mkPen(*ink().ground, 120),
        )
        self.plot.addItem(self._bars)
        self.plot.setLabel("bottom", spec.x)
        self.plot.setLabel("left", "Rows")
        unit = "bins" if self.labels is None else "groups"
        status = f"{int(self.counts.sum()):,} rows in {nbins} {unit}"
        if missing:
            status += f" · {missing:,} blank or not a number"
        status += "".join(" · " + part for part in below_zero(below))
        if fit is not None:
            xs, ys = fit.curve(edges)
            self._curve = self.plot.plot(xs, ys, pen=pg.mkPen(ink().text, width=2))
            self._curve.setZValue(12)
            status += " · " + fit.describe()
        elif spec.curve and self.labels is None:
            status += " · too few distinct values to fit"
        return status

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = (
            np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected
        )
        if self._overlay is not None:
            self.plot.removeItem(self._overlay)
            self._overlay = None
        if self._bars is not None:
            dimmed = any_chosen(chosen, self.oids, self.whole)
            self._bars.setOpacity(0.55 if dimmed else 1.0)
        if not len(chosen) or not len(self.oids):
            return
        mask = np.isin(self.oids, chosen) & (self.bins >= 0)
        heights = np.bincount(self.bins[mask], minlength=len(self.left)).astype(float)
        self._overlay = pg.BarGraphItem(
            x0=self.left, x1=self.right, height=heights, brush=brush(HIGHLIGHT, 220), pen=None
        )
        self._overlay.setZValue(10)
        self.plot.addItem(self._overlay)

    def _bins_between(self, x0: float, x1: float) -> np.ndarray:
        lo, hi = sorted((x0, x1))
        return np.flatnonzero((self.right >= lo) & (self.left <= hi))

    def _rows_in(self, bins: np.ndarray) -> np.ndarray:
        return self.oids[np.isin(self.bins, bins)] if len(bins) else np.empty(0, dtype=np.int64)

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        return self._rows_in(self._bins_between(x0, x1))

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        return self._rows_in(self._bins_between(polygon[:, 0].min(), polygon[:, 0].max()))

    def _bar_at(self, x: float, y: float) -> int | None:
        hit = np.flatnonzero((self.left <= x) & (x <= self.right))
        if not len(hit):
            return None
        i = int(hit[0])
        return i if 0 <= y <= max(self.counts[i], 0.0) or self.counts[i] == 0 else None

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        i = self._bar_at(x, y)
        return self._rows_in(np.array([i])) if i is not None else np.empty(0, dtype=np.int64)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._bar_at(x, y)
        if i is None:
            return None
        if self.labels is not None:
            title = self.labels[i]
        else:
            log = self.spec.log_x
            title = f"{shown_value(self.left[i], log):.4g} to {shown_value(self.right[i], log):.4g}"
        return Hover(None, title, (f"{int(self.counts[i]):,} rows",))


class BoxRenderer(ScatterRenderer):
    """Box plots of a number column per group of a text column, over a jittered strip.

    The strip has one point per row so rows can be clicked, boxed, lassoed and hovered just
    like a scatter plot (it reuses the scatter hit tests and selection overlay).
    """

    BOX_HALF = 0.35
    JITTER = 0.5
    MAX_GROUPS = 30

    def __init__(self, plot: pg.PlotItem) -> None:
        super().__init__(plot)
        self.codes = np.empty(0, dtype=np.int64)
        self.labels: list[str] = []
        self.stats: list = []
        self._box_items: list = []

    def clear(self) -> None:
        super().clear()
        for item in self._box_items:
            self.plot.removeItem(item)
        self._box_items = []
        self.plot.getAxis("bottom").setTicks(None)

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = PlotSpec(kind="box", x=spec.x, y=spec.y, log_y=spec.log_y)
        if not spec.y or spec.y not in table:
            return "Choose a number column."
        values = numbers(table, spec.y, oids)
        values, below = log_values(values) if spec.log_y else (values, 0)
        ok = np.isfinite(values)
        missing = int((~ok).sum()) - below
        self.oids, self.y = oids[ok], values[ok]
        if spec.x and spec.x in table:
            cats = categories(table, spec.x, self.oids, limit=self.MAX_GROUPS, among=self.whole)
            self.codes, self.labels = cats.codes, cats.labels
        else:
            self.codes, self.labels = np.zeros(len(self.oids), dtype=np.int64), [spec.y]
        self.x = self.codes + jitter(self.oids, self.JITTER)
        self.sizes = np.full(len(self.oids), POINT_SIZE - 2)
        strip = ScatterItem(
            x=self.x,
            y=self.y,
            size=POINT_SIZE - 2,
            pen=ink().outline,
            brush=brush(DEFAULT_COLOR, 110),
            pxMode=True,
        )
        self.plot.addItem(strip)
        self._layers = [strip]
        self.plot.addItem(self._overlay)
        self._draw_boxes()
        self.plot.getAxis("bottom").setTicks(
            [[(i, label[:18]) for i, label in enumerate(self.labels)]]
        )
        self.plot.setLabel("bottom", spec.x or "")
        self.plot.setLabel("left", spec.y)
        groups = len(self.labels)
        status = f"{len(self.oids):,} values in {groups} group{'s' if groups != 1 else ''}"
        status += f" · {missing:,} blank or not a number" if missing else ""
        return status + "".join(" · " + part for part in below_zero(below))

    def _draw_boxes(self) -> None:
        half = self.BOX_HALF
        self.stats = [box_stats(self.y[self.codes == i]) for i in range(len(self.labels))]
        drawn = [(i, b) for i, b in enumerate(self.stats) if b is not None]
        if not drawn:
            return
        boxes = pg.BarGraphItem(
            x0=[i - half for i, _ in drawn],
            x1=[i + half for i, _ in drawn],
            y0=[b.q1 for _, b in drawn],
            height=[b.q3 - b.q1 for _, b in drawn],
            brush=brush(DEFAULT_COLOR, 45),
            pen=pg.mkPen(DEFAULT_COLOR, width=1.5),
        )
        xs: list[float] = []
        ys: list[float] = []
        for i, b in drawn:  # median, two whiskers and their caps, as line segments
            for x0, y0, x1, y1 in (
                (i - half, b.median, i + half, b.median),
                (i, b.q3, i, b.high),
                (i, b.q1, i, b.low),
                (i - half / 2, b.high, i + half / 2, b.high),
                (i - half / 2, b.low, i + half / 2, b.low),
            ):
                xs += [x0, x1]
                ys += [y0, y1]
        lines = pg.PlotDataItem(xs, ys, connect="pairs", pen=pg.mkPen(DEFAULT_COLOR, width=2))
        for item in (boxes, lines):
            item.setZValue(5)
            self.plot.addItem(item)
            self._box_items.append(item)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._nearest(x, y, sx, sy)
        if i is not None:
            oid = int(self.oids[i])
            lines = [f"{self.spec.y}: {table.cell(self.spec.y, oid)}"]
            if self.spec.x:
                lines.append(f"{self.spec.x}: {self.labels[int(self.codes[i])]}")
            return Hover(oid, "", tuple(lines))
        group = int(round(x))
        if 0 <= group < len(self.stats) and abs(x - group) <= self.BOX_HALF:
            box = self.stats[group]
            if box is not None and box.low <= y <= box.high:
                return Hover(None, self.labels[group], (box.describe(log=self.spec.log_y),))
        return None


def picked(selected: frozenset[int] | np.ndarray) -> np.ndarray:
    return np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected


class BarRenderer(HistogramRenderer):
    """One bar per group of a column: the mean (median, sum…) of a number column, or the row
    count. Clicking, boxing or lassoing a bar selects its rows."""

    MAX_GROUPS = 40

    def __init__(self, plot: pg.PlotItem) -> None:
        super().__init__(plot)
        self.spec = PlotSpec(kind="bar")
        self.how = "count"
        self.spread = np.empty(0)
        self.members = np.empty(0, dtype=np.int64)
        self._errors: pg.ErrorBarItem | None = None

    def clear(self) -> None:
        super().clear()
        if self._errors is not None:
            self.plot.removeItem(self._errors)
            self._errors = None

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        if not spec.x or spec.x not in table:
            return "Choose a column to group by."
        self.how = spec.aggregate if spec.y and spec.y in table else "count"
        self.oids = oids
        cats = categories(table, spec.x, oids, limit=self.MAX_GROUPS, among=self.whole)
        self.bins, self.labels = cats.codes, cats.labels
        positions = np.arange(len(cats.labels), dtype=float)
        self.left, self.right = positions - 0.4, positions + 0.4
        values = numbers(table, spec.y, oids) if self.how != "count" else None
        groups = aggregate(values, self.bins, len(cats.labels), self.how)
        self.counts = np.nan_to_num(groups.value)  # bar heights
        self.spread, self.members = groups.spread, groups.count
        self._bars = pg.BarGraphItem(
            x0=self.left,
            x1=self.right,
            height=self.counts,
            brush=brush(DEFAULT_COLOR, 190),
            pen=pg.mkPen(*ink().ground, 120),
        )
        self.plot.addItem(self._bars)
        if spec.errors and self.how == "mean":
            spread = np.nan_to_num(self.spread)
            self._errors = pg.ErrorBarItem(
                x=positions,
                y=self.counts,
                top=spread,
                bottom=spread,
                beam=0.25,
                pen=pg.mkPen(ink().strong, width=1.5),
            )
            self._errors.setZValue(12)
            self.plot.addItem(self._errors)
        self.plot.getAxis("bottom").setTicks(
            [[(i, label[:18]) for i, label in enumerate(cats.labels)]]
        )
        self.plot.setLabel("bottom", spec.x)
        what = AGGREGATES[self.how]
        self.plot.setLabel("left", "Rows" if self.how == "count" else f"{what} {spec.y}")
        status = f"{len(oids):,} rows in {len(cats.labels)} groups"
        if self.how != "count":
            blank = len(oids) - int(self.members.sum())
            if blank:
                status += f" · {blank:,} blank or not a number"
        return status

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = picked(selected)
        if self._overlay is not None:
            self.plot.removeItem(self._overlay)
            self._overlay = None
        if self._bars is not None:
            dimmed = any_chosen(chosen, self.oids, self.whole)
            self._bars.setOpacity(0.55 if dimmed else 1.0)
        if not len(chosen) or not len(self.oids):
            return
        groups = np.unique(self.bins[np.isin(self.oids, chosen) & (self.bins >= 0)])
        if not len(groups):
            return
        self._overlay = pg.BarGraphItem(
            x0=self.left[groups],
            x1=self.right[groups],
            height=self.counts[groups],
            brush=brush(HIGHLIGHT, 200),
            pen=None,
        )
        self._overlay.setZValue(10)
        self.plot.addItem(self._overlay)

    def _bar_at(self, x: float, y: float) -> int | None:
        hit = np.flatnonzero((self.left <= x) & (x <= self.right))
        if not len(hit):
            return None
        i = int(hit[0])
        height = float(self.counts[i])
        return i if min(0.0, height) <= y <= max(0.0, height) or height == 0 else None

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._bar_at(x, y)
        if i is None:
            return None
        rows = int((self.bins == i).sum())
        if self.how == "count":
            return Hover(None, self.labels[i], (f"{rows:,} rows",))
        value = f"{AGGREGATES[self.how]}: {self.counts[i]:.4g}"
        if self.how == "mean" and np.isfinite(self.spread[i]):
            value += f" ± {self.spread[i]:.3g} (SD)"
        return Hover(None, self.labels[i], (value, f"{int(self.members[i]):,} of {rows:,} rows"))


class DensityRenderer:
    """Where the points are crowded: a 2D histogram of X and Y, shaded by count (log scale).
    The points are not drawn, but box, lasso and click select the rows beneath."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)
        self.x = np.empty(0)
        self.y = np.empty(0)
        self.grid = None
        self.spec = PlotSpec(kind="density")
        self._image: pg.ImageItem | None = None
        self._overlay = ScatterItem(
            pen=pg.mkPen(HIGHLIGHT, width=1.2), brush=brush(HIGHLIGHT, 160), pxMode=True
        )
        self._overlay.setZValue(10)
        self._bar: pg.ColorBarItem | None = None
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole

    def shade_to(self, densest: float) -> None:
        """Shade the counts from 1 to *densest*, the most in any pane of a split plot."""
        if self._image is not None and densest > 1:
            self._image.setLevels((np.log1p(1.0), np.log1p(densest)))

    def clear(self) -> None:
        if self._image is not None:
            self.plot.removeItem(self._image)
            self._image = None
        if self._overlay.scene() is not None:
            self.plot.removeItem(self._overlay)

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        if not spec.x or not spec.y:
            return "Choose number columns for X and Y."
        data = xy(table, spec.x, spec.y, oids, log_x=spec.log_x, log_y=spec.log_y)
        self.oids, self.x, self.y = data.oids, data.x, data.y
        edges = None
        if self.whole is not None:
            every = xy(table, spec.x, spec.y, self.whole, log_x=spec.log_x, log_y=spec.log_y)
            edges = density_edges(every.x, every.y, spec.bins)
        self.grid = density_grid(self.x, self.y, spec.bins, edges)
        self.plot.setLabel("bottom", spec.x)
        self.plot.setLabel("left", spec.y)
        if self.grid is None:
            return "No rows with both values."
        grid = self.grid
        shade = np.where(grid.counts > 0, np.log1p(grid.counts), np.nan)
        self._image = pg.ImageItem(shade)
        self._image.setColorMap(color_map(spec.cmap, spec.reverse))
        x0, x1 = grid.x_edges[0], grid.x_edges[-1]
        y0, y1 = grid.y_edges[0], grid.y_edges[-1]
        self._image.setRect(pg.QtCore.QRectF(x0, y0, x1 - x0, y1 - y0))
        self._image.setZValue(-5)
        self.plot.addItem(self._image)
        self.plot.addItem(self._overlay)
        nx, ny = grid.counts.shape
        parts = [f"{len(self.oids):,} points on a {nx} × {ny} grid"]
        parts.append(f"densest cell {int(grid.counts.max()):,}")
        if data.missing:
            parts.append(f"{data.missing:,} rows without both values")
        return " · ".join(parts + below_zero(data.nonpositive))

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = picked(selected)
        mask = (
            np.isin(self.oids, chosen)
            if len(chosen) and len(self.oids)
            else np.zeros(len(self.oids), bool)
        )
        self._overlay.setData(x=self.x[mask], y=self.y[mask], size=POINT_SIZE)

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        return self.oids[box_mask(self.x, self.y, x0, x1, y0, y1)]

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        return self.oids[lasso_mask(self.x, self.y, polygon)]

    def _cell_rows(self, x: float, y: float) -> tuple[tuple[int, int] | None, np.ndarray]:
        cell = self.grid.cell_at(x, y) if self.grid is not None else None
        if cell is None:
            return None, np.empty(0, dtype=np.int64)
        inside = (self.grid.cell[:, 0] == cell[0]) & (self.grid.cell[:, 1] == cell[1])
        return cell, self.oids[inside]

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        return self._cell_rows(x, y)[1]

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        cell, rows = self._cell_rows(x, y)
        if cell is None or not len(rows):
            return None
        g, spec = self.grid, self.spec
        i, j = cell
        x0, x1 = (shown_value(v, spec.log_x) for v in g.x_edges[i : i + 2])
        y0, y1 = (shown_value(v, spec.log_y) for v in g.y_edges[j : j + 2])
        lines = (f"{spec.x}: {x0:.4g} to {x1:.4g}", f"{spec.y}: {y0:.4g} to {y1:.4g}")
        return Hover(None, f"{len(rows):,} rows", lines)


RENDERERS = {
    "scatter": ScatterRenderer,
    **dict.fromkeys(GUIDES, ScatterRenderer),
    "line": LineRenderer,
    "histogram": HistogramRenderer,
    "bar": BarRenderer,
    "box": BoxRenderer,
    "density": DensityRenderer,
}
