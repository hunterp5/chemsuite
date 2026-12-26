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
from PySide6.QtGui import QTransform

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER, TEXT
from chemsuite.apps.table.plotdata.colored_bars import STACKABLE, Segments, place
from chemsuite.apps.table.plotdata.contours import (
    drawn_contours,
    enclosed_by,
    levels,
    shades,
    smooth,
)
from chemsuite.apps.table.plotdata.data import (
    Categories as Grouping,
)
from chemsuite.apps.table.plotdata.data import (
    categories,
    log_values,
    numbers,
    xy,
)
from chemsuite.apps.table.plotdata.geometry import box_mask, lasso_mask
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.stats import (
    AGGREGATES,
    aggregate,
    aggregate_series,
    bin_of,
    density_edges,
    density_grid,
    fit_distribution,
    histogram_edges,
)
from chemsuite.apps.table.plotdata.style import (
    COLOR_MAPS,
    DEFAULT_COLOR,
    DEFAULT_MAP,
    category_color,
)

from .box import BoxRenderer
from .colored_bars import ColoredBars
from .legend import Categories, PlotLegend, Section
from .scatter import (
    HIGHLIGHT,
    POINT_SIZE,
    SPECIAL,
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
        #: what a legend says of these bars (a split bar chart's colors), as a scatter's
        self.sections: list[Section] = []
        self._legend: PlotLegend | None = None

    @property
    def legend(self) -> PlotLegend | None:
        """The legend drawn in the plot's corner, if any."""
        return self._legend

    def clear(self) -> None:
        for item in (self._bars, self._overlay, self._curve):
            if item is not None:
                self.plot.removeItem(item)
        self._bars = self._overlay = self._curve = None
        self.plot.getAxis("bottom").setTicks(None)
        self.sections = []
        if self._legend is not None:
            self._legend.detach()
            self._legend = None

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


def picked(selected: frozenset[int] | np.ndarray) -> np.ndarray:
    return np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected


def _splitting(table: Table, spec: PlotSpec) -> bool:
    """Whether a bar chart's bars are split by its Color column (a text column of the table)."""
    return bool(spec.color) and spec.color in table and table.kind(spec.color) == TEXT


class BarRenderer(HistogramRenderer):
    """One bar per group of a column: the mean (median, sum…) of a number column, or the row
    count. Clicking, boxing or lassoing a bar selects its rows.

    With a text column as Color each group's bar is split into one segment per value of it,
    side by side or stacked (:mod:`.colored_bars`); a segment is then what is hovered and
    what a click selects.
    """

    MAX_GROUPS = 40

    def __init__(self, plot: pg.PlotItem) -> None:
        super().__init__(plot)
        self.spec = PlotSpec(kind="bar")
        self.how = "count"
        self.spread = np.empty(0)
        self.members = np.empty(0, dtype=np.int64)
        self._errors: pg.ErrorBarItem | None = None
        #: the segments of a split bar chart (None: one bar per group)
        self.segments: Segments | None = None
        self.series = np.empty(0, dtype=np.int64)  # series per oid
        self.series_labels: list[str] = []
        self.series_colors: list[tuple[int, int, int]] = []
        self.colored = ColoredBars(plot)

    def clear(self) -> None:
        super().clear()
        if self._errors is not None:
            self.plot.removeItem(self._errors)
            self._errors = None
        self.colored.clear()
        self.segments = None
        self.series_labels = []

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
        if _splitting(table, spec):
            return self._build_split(table, spec, oids, values, cats)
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

    # -- split by a second column ---------------------------------------------------------------
    def _build_split(
        self,
        table: Table,
        spec: PlotSpec,
        oids: np.ndarray,
        values: np.ndarray | None,
        cats: Grouping,
    ) -> str:
        """The bars of each group split by *spec*'s Color column, side by side or stacked."""
        series = categories(table, spec.color, oids, among=self.whole)
        self.series, self.series_labels = series.codes, series.labels
        self.series_colors = [
            category_color(code, label, special=SPECIAL) for code, label in enumerate(series.labels)
        ]
        cells = aggregate_series(
            values, self.bins, len(cats.labels), self.series, len(series.labels), self.how
        )
        mode = spec.stack if self.how in STACKABLE else "grouped"
        self.segments = place(cells.value, cells.count, cells.spread, mode)
        self.counts = np.nan_to_num(cells.value).sum(axis=1)  # the group totals
        self.spread, self.members = cells.spread, cells.count
        grouped = mode == "grouped"
        self.colored.draw(
            self.segments,
            self.series_colors,
            errors=spec.errors and self.how == "mean" and grouped,
        )
        if spec.legend:
            items = tuple(
                (self.series_colors[code], f"{label} ({series.counts[code]:,})")
                for code, label in enumerate(series.labels)
            )
            self.sections = [Categories(spec.color, items)]
            self._legend = PlotLegend(self.sections)
            self._legend.attach(self.plot)
        self._name_axes(spec, cats.labels, percent=mode == "percent")
        status = (
            f"{len(oids):,} rows in {len(cats.labels)} groups × "
            f"{len(series.labels)} {spec.color} values"
        )
        if self.how != "count":
            blank = len(oids) - int(self.members.sum())
            if blank:
                status += f" · {blank:,} blank or not a number"
        if self.segments.unshared:
            status += f" · {self.segments.unshared:,} groups add up to nothing, drawn empty"
        return status

    def _name_axes(self, spec: PlotSpec, labels: list[str], *, percent: bool) -> None:
        self.plot.getAxis("bottom").setTicks([[(i, label[:18]) for i, label in enumerate(labels)]])
        self.plot.setLabel("bottom", spec.x)
        counted = self.how == "count"
        what = "Rows" if counted else f"{AGGREGATES[self.how]} {spec.y}"
        self.plot.setLabel(
            "left", f"Share of {'rows' if counted else spec.y} (%)" if percent else what
        )

    def _cells_of(self, chosen: np.ndarray) -> np.ndarray:
        """A ``(groups, series)`` mask of the segments holding any of these rows."""
        shape = self.segments.shape if self.segments is not None else (0, 0)
        cells = np.zeros(shape, dtype=bool)
        mask = np.isin(self.oids, chosen) & (self.bins >= 0)
        if mask.any():
            cells[self.bins[mask], self.series[mask]] = True
        return cells

    def _segment_rows(self, group: int, series: int) -> np.ndarray:
        return self.oids[(self.bins == group) & (self.series == series)]

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        if self.segments is not None:
            chosen = picked(selected)
            dimmed = any_chosen(chosen, self.oids, self.whole)
            self.colored.show_selected(self._cells_of(chosen), dimmed)
            return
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

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        if self.segments is None:
            return super().hit_point(x, y, sx, sy)
        cell = self.segments.at(x, y)
        return self._segment_rows(*cell) if cell else np.empty(0, dtype=np.int64)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        if self.segments is not None:
            return self._hover_segment(x, y)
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

    def _hover_segment(self, x: float, y: float) -> Hover | None:
        """One segment of a split bar: its group, its value, and its share where stacked."""
        segments = self.segments
        cell = segments.at(x, y) if segments is not None else None
        if cell is None or segments is None:
            return None
        group, series = cell
        rows = int(segments.count[group, series])
        title = f"{self.labels[group]} · {self.series_labels[series]}"
        if self.how == "count":
            lines = [f"{rows:,} rows"]
        else:
            value = f"{AGGREGATES[self.how]}: {segments.value[group, series]:.4g}"
            if self.how == "mean" and np.isfinite(segments.spread[group, series]):
                value += f" ± {segments.spread[group, series]:.3g} (SD)"
            lines = [value, f"{rows:,} rows"]
        if segments.share is not None:
            lines.append(f"{segments.share[group, series]:.3g}% of {self.labels[group]}")
        return Hover(None, title, tuple(lines))


class DensityRenderer:
    """Where the points are crowded: a 2D histogram of X and Y, shaded by count (log scale), as
    a smooth surface, or as contours enclosing shares of the points (:data:`STYLES`).

    The points are not drawn, but box, lasso and click select the rows beneath."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)
        self.x = np.empty(0)
        self.y = np.empty(0)
        self.grid = None
        self.spec = PlotSpec(kind="density")
        #: the smooth density behind the contours, and the level of each share drawn
        self.density: np.ndarray | None = None
        #: the largest value shaded (counts, or the smooth density), for a split plot's scale
        self.densest = 0.0
        self.levels: list[tuple[float, float]] = []
        self._contours: list = []
        self._image: pg.ImageItem | None = None
        self._overlay = ScatterItem(
            pen=pg.mkPen(HIGHLIGHT, width=1.2), brush=brush(HIGHLIGHT, 160), pxMode=True
        )
        self._overlay.setZValue(10)
        self._bar: pg.ColorBarItem | None = None
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole
        self.marker = POINT_SIZE  # a selected point's

    def shade_to(self, densest: float) -> None:
        """Shade the counts from 1 to *densest*, the most in any pane of a split plot."""
        if self._image is not None and densest > 1:
            self._image.setLevels((np.log1p(1.0), np.log1p(densest)))

    def clear(self) -> None:
        if self._image is not None:
            self.plot.removeItem(self._image)
            self._image = None
        for item in self._contours:
            self.plot.removeItem(item)
        self._contours = []
        self.density = None
        self.levels = []
        self.densest = 0.0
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
        smoothed = spec.density_style in ("smooth", "smooth_contours")
        if smoothed or drawn_contours(spec.density_style):
            self.density = smooth(grid.counts)
        counts = self.density if smoothed and self.density is not None else grid.counts
        shade = np.where(counts > 0, np.log1p(counts), np.nan)
        self.densest = float(counts.max()) if counts.size else 0.0
        x0, x1 = grid.x_edges[0], grid.x_edges[-1]
        y0, y1 = grid.y_edges[0], grid.y_edges[-1]
        rect = pg.QtCore.QRectF(x0, y0, x1 - x0, y1 - y0)
        if shades(spec.density_style):
            self._image = pg.ImageItem(shade)
            self._image.setColorMap(color_map(spec.cmap, spec.reverse))
            self._image.setRect(rect)
            self._image.setZValue(-5)
            self.plot.addItem(self._image)
        if drawn_contours(spec.density_style) and self.density is not None:
            self._draw_contours(self.density, rect)
        self.plot.addItem(self._overlay)
        nx, ny = grid.counts.shape
        parts = [f"{len(self.oids):,} points on a {nx} × {ny} grid"]
        parts.append(f"densest cell {int(grid.counts.max()):,}")
        if self.levels:
            shares = ", ".join(f"{100 * share:.0f}%" for share, _level in self.levels)
            parts.append(f"contours at {shares}")
        if data.missing:
            parts.append(f"{data.missing:,} rows without both values")
        return " · ".join(parts + below_zero(data.nonpositive))

    def _draw_contours(self, density: np.ndarray, rect) -> None:
        """One line per share of the points, in the plot's ink, over the shading."""
        self.levels = levels(density)
        if not self.levels:
            return
        nx, ny = density.shape
        place = QTransform()
        place.translate(rect.left(), rect.top())
        place.scale(rect.width() / max(nx, 1), rect.height() / max(ny, 1))
        strongest = max(share for share, _level in self.levels)
        for share, level in self.levels:
            curve = pg.IsocurveItem(data=density, level=level)
            # the tightest contour is the strongest line, so the crowd reads at a glance
            width = 1.0 + 1.2 * (strongest - share) / max(strongest, 1e-9)
            curve.setPen(pg.mkPen(ink().strong, width=width))
            curve.setTransform(place)
            curve.setZValue(-2)
            curve.setToolTip(f"{100 * share:.0f}% of the compounds are inside")
            self.plot.addItem(curve)
            self._contours.append(curve)

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = picked(selected)
        mask = (
            np.isin(self.oids, chosen)
            if len(chosen) and len(self.oids)
            else np.zeros(len(self.oids), bool)
        )
        self._overlay.setData(x=self.x[mask], y=self.y[mask], size=self.marker)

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
        lines = [f"{spec.x}: {x0:.4g} to {x1:.4g}", f"{spec.y}: {y0:.4g} to {y1:.4g}"]
        if self.levels and self.density is not None:
            share = enclosed_by(float(self.density[i, j]), self.levels)
            inside = f"inside the {100 * share:.0f}% contour" if share else "outside the contours"
            lines.append(inside)
        return Hover(None, f"{len(rows):,} rows", tuple(lines))


RENDERERS = {
    "scatter": ScatterRenderer,
    **dict.fromkeys(GUIDES, ScatterRenderer),
    "line": LineRenderer,
    "histogram": HistogramRenderer,
    "bar": BarRenderer,
    "box": BoxRenderer,
    "density": DensityRenderer,
}
