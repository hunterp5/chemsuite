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
from PySide6.QtCore import QPointF
from PySide6.QtGui import QColor, QPolygonF
from PySide6.QtWidgets import QGraphicsPolygonItem

from chemsuite.apps.table.chemspace.medchem_space import GUIDES, Guide
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER
from chemsuite.apps.table.plotdata.data import (
    BLANK_LABEL,
    OTHER_LABEL,
    categories,
    log_values,
    numbers,
    xy,
)
from chemsuite.apps.table.plotdata.geometry import box_mask, jitter, lasso_mask, nearest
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
    mean_by_x,
)
from chemsuite.apps.table.plotdata.style import (
    COLOR_MAPS,
    DEFAULT_COLOR,
    DEFAULT_MAP,
    GRAY,
    category_color,
    marker_sizes,
    scale_bins,
    scale_colors,
)

from .fit_lines import NEUTRAL, draw_fits
from .legend import Categories, ColorScale, PlotLegend, Section, size_scale
from .scatter_item import ScatterItem
from .shapes import CIRCLE, point_shapes
from .spec import Hover, PlotSpec

SCALE_STEPS = 24
POINT_SIZE = 7.0
HIGHLIGHT = (230, 70, 20)
DIMMED = 0.3  # opacity of unselected points while something is selected
HOVER_RADIUS = 10.0
SPECIAL = (OTHER_LABEL, BLANK_LABEL)  # categories drawn gray


def color_map(key: str, reverse: bool = False) -> pg.ColorMap:
    """A color map of :data:`COLOR_MAPS` for pyqtgraph images."""
    anchors = COLOR_MAPS.get(key, COLOR_MAPS[DEFAULT_MAP])[1]
    colors = anchors[::-1] if reverse else anchors
    return pg.ColorMap(np.linspace(0.0, 1.0, len(colors)), [(*c, 255) for c in colors])


def _shown(value: float, log: bool) -> float:
    """A coordinate as the axis labels it: on a log axis, the value whose log10 it is."""
    return 10**value if log else value


def _below_zero(count: int) -> list[str]:
    """The status part for rows a log axis leaves out."""
    return [f"{count:,} rows at or below zero left out (log axis)"] if count else []


def _brush(rgb: tuple[int, int, int], alpha: int = 200):
    return pg.mkBrush(*rgb, alpha)


def _any_chosen(chosen: np.ndarray, oids: np.ndarray, whole: np.ndarray | None) -> bool:
    """Whether a row drawn is chosen, in any pane of a split plot: the others then step back."""
    return bool(len(chosen)) and bool(np.isin(oids if whole is None else whole, chosen).any())


class ScatterRenderer:
    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)
        self.x = np.empty(0)
        self.y = np.empty(0)
        self.sizes = np.empty(0)
        #: each point's marker shape (None: all circles)
        self.shapes: np.ndarray | None = None
        self._layers: list[pg.ScatterPlotItem] = []
        self._legend: PlotLegend | None = None
        self._legend_sections: list[Section] = []
        self._overlay = ScatterItem(
            pen=pg.mkPen(HIGHLIGHT, width=1.6), brush=_brush(HIGHLIGHT, 160), pxMode=True
        )
        self._overlay.setZValue(10)
        self._fit_lines: list[pg.PlotDataItem] = []
        self._guide_items: list = []
        self._color_codes: np.ndarray | None = None
        self.spec = PlotSpec()
        self._color_values: np.ndarray | None = None
        self._color_labels: list[str] | None = None
        #: the rows of every pane when this draws one of a split plot (:mod:`.trellis`): the
        #: categories, groups and bins are theirs, so that the panes agree
        self.whole: np.ndarray | None = None

    @property
    def sections(self) -> list[Section]:
        """What a legend says of the colors and sizes drawn."""
        return self._legend_sections

    def clear(self) -> None:
        for layer in self._layers:
            self.plot.removeItem(layer)
        self._layers = []
        if self._overlay.scene() is not None:
            self.plot.removeItem(self._overlay)
        for line in self._fit_lines:
            self.plot.removeItem(line)
        self._fit_lines = []
        for item in self._guide_items:
            self.plot.removeItem(item)
        self._guide_items = []
        if self._legend is not None:
            self._legend.detach()
            self._legend = None

    # -- drawing --------------------------------------------------------------------------------
    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        """Draw; returns a status line."""
        self.clear()
        self.spec = spec
        guide = GUIDES.get(spec.kind)
        if not spec.x or not spec.y:
            return "Choose a pActivity column." if guide else "Choose number columns for X and Y."
        if guide is not None and not (spec.x in table and spec.y in table):
            needed = " and ".join(c for c in (spec.x, spec.y) if c not in table)
            return f"No {needed} column: use Plot ▸ MedChem ▸ {guide.title}…"
        data = xy(table, spec.x, spec.y, oids, log_x=spec.log_x, log_y=spec.log_y)
        self.oids, self.x, self.y = data.oids, data.x, data.y
        self._draw_guide(guide)
        self._draw_points(table, spec)
        self.plot.setLabel("bottom", spec.x)
        self.plot.setLabel("left", spec.y)
        parts = [f"{len(self.oids):,} points"]
        if data.missing:
            parts.append(f"{data.missing:,} rows without both values")
        parts += _below_zero(data.nonpositive)
        if spec.fit:
            parts.extend(self._draw_fits(spec))
            parts += ["fitted to the log₁₀ values"] if spec.log_x or spec.log_y else []
        return " · ".join(parts)

    def _draw_points(self, table: Table, spec: PlotSpec) -> None:
        """The points at :attr:`x`, :attr:`y` (of :attr:`oids`), colored and sized by *spec*,
        then the selection overlay."""
        n = len(self.oids)
        self.sizes = (
            marker_sizes(numbers(table, spec.size, self.oids), *spec.point_sizes, *spec.size_range)
            if spec.size
            else np.full(n, POINT_SIZE)
        )
        self._color_values = None
        self._color_labels = None
        self._color_codes = None
        self._legend_sections = []
        groups = self._groups(table, spec)
        if spec.size:
            values = numbers(table, spec.size, self.oids)
            sizes = size_scale(spec.size, values, *spec.point_sizes, *spec.size_range)
            self._legend_sections += [sizes] if sizes is not None else []
        self.shapes = None
        if spec.shape and spec.shape in table:
            self.shapes, section = point_shapes(table, spec.shape, self.oids, self.whole)
            self._legend_sections.append(section)
        if self._legend_sections and spec.legend:
            self._legend = PlotLegend(self._legend_sections)
            self._legend.attach(self.plot)
        split_scale = self.whole is not None and self._color_values is not None
        if n and (split_scale or self.shapes is not None):
            self._draw_as_one(groups, bool(spec.size))
            groups = []
        for mask, rgb, label in groups:
            if not mask.any():
                continue
            layer = ScatterItem(
                x=self.x[mask],
                y=self.y[mask],
                # one size for all points is much faster than an array of equal sizes
                size=self.sizes[mask] if spec.size else POINT_SIZE,
                pen=ink().outline,
                brush=_brush(rgb),
                pxMode=True,
                name=label,
            )
            self.plot.addItem(layer)
            self._layers.append(layer)
        self.plot.addItem(self._overlay)

    def _draw_as_one(self, groups: list, sized: bool) -> None:
        """The points as one layer (or one per shape) with a brush each: a layer per color step
        costs more to draw than the points do in a pane of few, or when each is cut by shape."""
        brushes = np.empty(len(self.oids), dtype=object)
        for mask, rgb, _label in groups:
            brushes[mask] = _brush(rgb)
        shapes = np.full(len(self.oids), CIRCLE) if self.shapes is None else self.shapes
        for shape in dict.fromkeys(shapes.tolist()):
            mask = shapes == shape
            layer = ScatterItem(
                x=self.x[mask],
                y=self.y[mask],
                size=self.sizes[mask] if sized else POINT_SIZE,
                symbol=shape,
                pen=ink().outline,
                brush=brushes[mask],
                pxMode=True,
            )
            self.plot.addItem(layer)
            self._layers.append(layer)

    def _draw_guide(self, guide: Guide | None) -> None:
        """A MedChem plot's regions and reference lines behind the points, in data coordinates."""
        if guide is None:
            return
        for region in guide.regions:
            polygon = QPolygonF([QPointF(x, y) for x, y in region.polygon])
            item = QGraphicsPolygonItem(polygon)
            fill = QColor(*region.rgb, 70)
            item.setBrush(fill)
            pen = pg.mkPen(QColor(*region.rgb, 230), width=1.5)
            pen.setCosmetic(True)
            item.setPen(pen)
            item.setZValue(-10)
            item.setToolTip(region.label)
            self.plot.addItem(item)
            self._guide_items.append(item)
        for slope, intercept, label in guide.lines:
            x = np.array([-50.0, 50.0])
            line = pg.PlotDataItem(
                x,
                slope * x + intercept,
                pen=pg.mkPen((150, 150, 150), width=1, style=pg.QtCore.Qt.PenStyle.DashLine),
            )
            line.setZValue(-10)
            self.plot.addItem(line, ignoreBounds=True)
            self._guide_items.append(line)
            # Label each line where it leaves the top of the data, clear of the points.
            finite = self.y[np.isfinite(self.y)]
            top = float(finite.max()) if len(finite) else intercept
            text = pg.TextItem(label, color=(130, 130, 130), anchor=(1, 0))
            text.setPos((top - intercept) / slope, top)
            self.plot.addItem(text, ignoreBounds=True)
            self._guide_items.append(text)

    def _draw_fits(self, spec: PlotSpec) -> list[str]:
        """One curve overall, or one per category when coloring by a text column."""
        if self._color_labels is None or self._color_codes is None:
            groups = [(np.ones(len(self.x), dtype=np.bool_), NEUTRAL, None)]
        else:
            groups = [
                (self._color_codes == code, category_color(code, label, special=SPECIAL), label)
                for code, label in enumerate(self._color_labels)
            ]
        lines, notes = draw_fits(self.plot, self.x, self.y, groups, spec.fit_model, spec.fit_degree)
        self._fit_lines.extend(lines)
        return notes

    def _groups(self, table: Table, spec: PlotSpec):
        n = len(self.oids)
        if not spec.color or spec.color not in table:
            return [(np.ones(n, dtype=np.bool_), DEFAULT_COLOR, None)]
        if table.kind(spec.color) == NUMBER:
            values = numbers(table, spec.color, self.oids)
            self._color_values = values
            bins, lo, hi = scale_bins(values, SCALE_STEPS, *spec.color_range)
            colors = scale_colors(SCALE_STEPS, spec.cmap, spec.reverse)
            blank = bins == -1
            scale = ColorScale(spec.color, tuple(colors), lo, hi, blank=bool(blank.any()))
            self._legend_sections.append(scale)
            return [(blank, GRAY, BLANK_LABEL)] + [
                (bins == step, colors[step], None) for step in range(SCALE_STEPS)
            ]
        cats = categories(table, spec.color, self.oids, among=self.whole)
        self._color_labels = cats.labels
        self._color_codes = cats.codes
        groups = [
            (
                cats.codes == code,
                category_color(code, label, special=SPECIAL),
                f"{label} ({cats.counts[code]:,})",
            )
            for code, label in enumerate(cats.labels)
        ]
        items = tuple((rgb, label) for _mask, rgb, label in groups)
        self._legend_sections.append(Categories(spec.color, items))
        return groups

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = (
            np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected
        )
        mask = (
            np.isin(self.oids, chosen)
            if len(chosen) and len(self.oids)
            else np.zeros(len(self.oids), bool)
        )
        size = self.sizes[mask] + 2 if self.spec.size else POINT_SIZE + 2
        shapes = CIRCLE if self.shapes is None else self.shapes[mask]
        self._overlay.setData(x=self.x[mask], y=self.y[mask], size=size, symbol=shapes)
        opacity = DIMMED if _any_chosen(chosen, self.oids, self.whole) else 1.0
        for layer in self._layers:
            layer.setOpacity(opacity)

    # -- hits -----------------------------------------------------------------------------------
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
        oid = int(self.oids[i])
        spec = self.spec
        lines = [f"{spec.x}: {table.cell(spec.x, oid)}", f"{spec.y}: {table.cell(spec.y, oid)}"]
        for extra in dict.fromkeys((spec.color, spec.size, spec.shape)):
            if extra and extra in table and extra not in (spec.x, spec.y):
                lines.append(f"{extra}: {table.cell(extra, oid)}")
        return Hover(oid, "", tuple(lines))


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
            brush=_brush(DEFAULT_COLOR, 190),
            pen=pg.mkPen(*ink().ground, 120),
        )
        self.plot.addItem(self._bars)
        self.plot.setLabel("bottom", spec.x)
        self.plot.setLabel("left", "Rows")
        unit = "bins" if self.labels is None else "groups"
        status = f"{int(self.counts.sum()):,} rows in {nbins} {unit}"
        if missing:
            status += f" · {missing:,} blank or not a number"
        status += "".join(" · " + part for part in _below_zero(below))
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
            dimmed = _any_chosen(chosen, self.oids, self.whole)
            self._bars.setOpacity(0.55 if dimmed else 1.0)
        if not len(chosen) or not len(self.oids):
            return
        mask = np.isin(self.oids, chosen) & (self.bins >= 0)
        heights = np.bincount(self.bins[mask], minlength=len(self.left)).astype(float)
        self._overlay = pg.BarGraphItem(
            x0=self.left, x1=self.right, height=heights, brush=_brush(HIGHLIGHT, 220), pen=None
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
            title = f"{_shown(self.left[i], log):.4g} to {_shown(self.right[i], log):.4g}"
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
            brush=_brush(DEFAULT_COLOR, 110),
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
        return status + "".join(" · " + part for part in _below_zero(below))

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
            brush=_brush(DEFAULT_COLOR, 45),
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
            brush=_brush(DEFAULT_COLOR, 190),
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
            dimmed = _any_chosen(chosen, self.oids, self.whole)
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
            brush=_brush(HIGHLIGHT, 200),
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


class LineRenderer(ScatterRenderer):
    """Points joined in X order: one line, or one per category when colored by text. Rows
    sharing an X value (replicates, a time point) are joined through their mean."""

    def __init__(self, plot: pg.PlotItem) -> None:
        super().__init__(plot)
        self._lines: list[pg.PlotDataItem] = []

    def clear(self) -> None:
        super().clear()
        for line in self._lines:
            self.plot.removeItem(line)
        self._lines = []

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        status = super().build(table, spec, oids)
        if not len(self.oids):
            return status
        if self._color_codes is not None and self._color_labels is not None:
            groups = [
                (self._color_codes == code, category_color(code, label, special=SPECIAL))
                for code, label in enumerate(self._color_labels)
            ]
        else:
            groups = [(np.ones(len(self.oids), dtype=np.bool_), DEFAULT_COLOR)]
        for mask, rgb in groups:
            if mask.sum() < 2:
                continue
            xs, ys = mean_by_x(self.x[mask], self.y[mask])
            if len(xs) < 2:
                continue
            line = pg.PlotDataItem(xs, ys, pen=pg.mkPen(rgb, width=2.5))
            line.setZValue(8)  # over the points, as fitted lines are
            self.plot.addItem(line)
            self._lines.append(line)
        return status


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
            pen=pg.mkPen(HIGHLIGHT, width=1.2), brush=_brush(HIGHLIGHT, 160), pxMode=True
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
        return " · ".join(parts + _below_zero(data.nonpositive))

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
        x0, x1 = (_shown(v, spec.log_x) for v in g.x_edges[i : i + 2])
        y0, y1 = (_shown(v, spec.log_y) for v in g.y_edges[j : j + 2])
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
