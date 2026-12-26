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
"""A scatter plot's points, with their colors, sizes, shapes, fits and error bars, and the line
plot that joins them. The other point plots build on :class:`ScatterRenderer`."""

from __future__ import annotations

from dataclasses import replace
from math import hypot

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
from chemsuite.apps.table.plotdata.geometry import box_mask, lasso_mask, nearest
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.replicates import SPREADS, Replicates, replicates
from chemsuite.apps.table.plotdata.several_y import AS_IS, SeveralY, several_y
from chemsuite.apps.table.plotdata.stats import (
    mean_by_x,
)
from chemsuite.apps.table.plotdata.style import (
    DEFAULT_COLOR,
    GRAY,
    category_color,
    marker_sizes,
    scale_bins,
    scale_colors,
)

from .error_bars import ErrorBars
from .fit_lines import NEUTRAL, draw_fits
from .legend import Categories, ColorScale, PlotLegend, Section, size_scale
from .right_axis import RightAxis
from .scatter_item import ScatterItem
from .shapes import CIRCLE, point_shapes
from .spec import Hover, PlotSpec

SCALE_STEPS = 24
POINT_SIZE = 7.0
REPLICATE_SIZE = 5.0  # behind the means of error bars
FADED = 80  # and their alpha: an SVG keeps a color's, not an item's opacity
HIGHLIGHT = (230, 70, 20)
DIMMED = 0.3  # opacity of unselected points while something is selected
HOVER_RADIUS = 10.0
SPECIAL = (OTHER_LABEL, BLANK_LABEL)  # categories drawn gray


def shown_value(value: float, log: bool) -> float:
    """A coordinate as the axis labels it: on a log axis, the value whose log10 it is."""
    return 10**value if log else value


def _ends(middle: np.ndarray, error: np.ndarray, log: bool) -> tuple[np.ndarray, np.ndarray]:
    """Where bars of ± *error* about *middle* end; on a log axis, whose *middle* is a log10, no
    lower end (NaN) at zero or below."""
    if not log:
        return middle - error, middle + error
    value = 10**middle
    return log_values(value - error)[0], log_values(value + error)[0]


def below_zero(count: int) -> list[str]:
    """The status part for rows a log axis leaves out."""
    return [f"{count:,} rows at or below zero left out (log axis)"] if count else []


def brush(rgb: tuple[int, int, int], alpha: int = 200):
    return pg.mkBrush(*rgb, alpha)


def any_chosen(chosen: np.ndarray, oids: np.ndarray, whole: np.ndarray | None) -> bool:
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
            pen=pg.mkPen(HIGHLIGHT, width=1.6), brush=brush(HIGHLIGHT, 160), pxMode=True
        )
        self._overlay.setZValue(10)
        self._fit_lines: list = []  # the curves, and their bands
        self.errors = ErrorBars(plot)
        self.marker = POINT_SIZE  # a point's size without a Size column, in pixels
        self.point_size = self.marker
        self._guide_items: list = []
        self._color_codes: np.ndarray | None = None
        self.spec = PlotSpec()
        self._color_values: np.ndarray | None = None
        self._color_labels: list[str] | None = None
        self._category_colors: list[tuple[int, int, int]] = []
        #: the points when several Y columns are drawn: *oids* may then repeat
        self.several: SeveralY | None = None
        #: the rows of every pane when this draws one of a split plot (:mod:`.trellis`): the
        #: categories, groups and bins are theirs, so that the panes agree
        self.whole: np.ndarray | None = None

    @property
    def legend(self) -> PlotLegend | None:
        """The legend drawn in the plot's corner, if any."""
        return self._legend

    @property
    def sections(self) -> list[Section]:
        """What a legend says of the colors and sizes drawn."""
        return self._legend_sections

    def clear(self) -> None:
        for layer in self._layers:
            self.plot.removeItem(layer)
        self._layers = []
        self.errors.clear()
        self.several = None
        self.plot.hideAxis("right")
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
        parts = self._place_points(table, spec, oids)
        self._draw_guide(guide)
        self._draw_points(table, spec)
        summed = self._draw_errors(table, spec)
        self.plot.setLabel("bottom", spec.x)
        self.plot.setLabel("left", ", ".join(c for c in spec.ys if c not in spec.right_y))
        parts += summed
        if spec.fit:
            parts.extend(self._draw_fits(spec))
            parts += ["fitted to the log₁₀ values"] if spec.log_x or spec.log_y else []
        return " · ".join(parts)

    def _place_points(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> list[str]:
        """Where the rows' points are, and the right axis when it is used; the status's part."""
        if not spec.several:
            data = xy(table, spec.x, spec.y, oids, log_x=spec.log_x, log_y=spec.log_y)
            self.oids, self.x, self.y = data.oids, data.x, data.y
            parts = [f"{len(self.oids):,} points"]
            if data.missing:
                parts.append(f"{data.missing:,} rows without both values")
            return parts + below_zero(data.nonpositive)
        found = self.several = several_y(
            table,
            spec.x,
            (spec.y, *spec.more_y),
            spec.right_y,
            oids,
            self.whole,
            log_x=spec.log_x,
            log_y=spec.log_y,
            y_axis=spec.y_axis,
            right_axis=spec.right_axis,
        )
        self.oids, self.x, self.y = found.oids, found.x, found.placed
        axis = self.plot.getAxis("right")
        if spec.right_y and isinstance(axis, RightAxis):
            self.plot.showAxis("right")
            axis.setLabel(spec.right_label or ", ".join(spec.right_y))
            axis.setLogMode(spec.log_y)
            axis.follow(found.placing)
        parts = [f"{len(self.oids):,} points of {len(found.names)} columns"]
        if found.missing:
            parts.append(f"{found.missing:,} without both values")
        if found.nonpositive:
            parts.append(f"{found.nonpositive:,} at or below zero left out (log axis)")
        return parts

    def _draw_points(self, table: Table, spec: PlotSpec) -> None:
        """The points at :attr:`x`, :attr:`y` (of :attr:`oids`), colored and sized by *spec*,
        then the selection overlay."""
        n = len(self.oids)
        self.point_size = REPLICATE_SIZE if self._averaged else self.marker
        self.sizes = (
            marker_sizes(numbers(table, spec.size, self.oids), *spec.point_sizes, *spec.size_range)
            if spec.size
            else np.full(n, self.point_size)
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
            among = self.whole
            if among is None and self.several is not None:
                among = np.unique(self.oids)  # the legend counts rows, not points
            self.shapes, section = point_shapes(table, spec.shape, self.oids, among)
            colored = [s for s in self._legend_sections if isinstance(s, Categories)]
            if spec.shape == spec.color and len(colored[0].items) == len(section.items):
                self._legend_sections.remove(colored[0])  # the column is explained once
                section = replace(section, colors=tuple(rgb for rgb, _label in colored[0].items))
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
                size=self.sizes[mask] if spec.size else self.point_size,
                pen=self._outline(),
                brush=self._fill(rgb),
                pxMode=True,
                name=label,
            )
            self.plot.addItem(layer)
            self._layers.append(layer)
        self.plot.addItem(self._overlay)

    @property
    def _averaged(self) -> bool:
        """Whether the points stand behind the means of error bars."""
        return self.spec.error_bars in SPREADS

    def _outline(self):
        return None if self._averaged else ink().outline

    def _fill(self, rgb: tuple[int, int, int]):
        return brush(rgb, FADED) if self._averaged else brush(rgb)

    def _draw_as_one(self, groups: list, sized: bool) -> None:
        """The points as one layer (or one per shape) with a brush each: a layer per color step
        costs more to draw than the points do in a pane of few, or when each is cut by shape."""
        brushes = np.empty(len(self.oids), dtype=object)
        for mask, rgb, _label in groups:
            brushes[mask] = self._fill(rgb)
        shapes = np.full(len(self.oids), CIRCLE) if self.shapes is None else self.shapes
        for shape in dict.fromkeys(shapes.tolist()):
            mask = shapes == shape
            layer = ScatterItem(
                x=self.x[mask],
                y=self.y[mask],
                size=self.sizes[mask] if sized else self.point_size,
                symbol=shape,
                pen=self._outline(),
                brush=brushes[mask],
                pxMode=True,
            )
            self.plot.addItem(layer)
            self._layers.append(layer)

    # -- error bars -----------------------------------------------------------------------------
    def _draw_errors(self, table: Table, spec: PlotSpec) -> list[str]:
        """Each row's own error bars, or the means of replicates with theirs; the status's part."""
        if not spec.error_bars or not len(self.oids):
            return []
        colors, color_of = [ink().strong], np.zeros(len(self.oids), dtype=np.int64)
        if self._color_codes is not None and self._color_labels is not None:
            colors = self._category_colors
            color_of = self._color_codes
        if spec.error_bars == "column":
            if self.several is not None:
                return ["error bars from a column need a single Y column"]
            if not spec.error_column or spec.error_column not in table:
                return ["choose a column for the error bars"]
            error = numbers(table, spec.error_column, self.oids)
            low, high = _ends(self.y, np.where(error > 0, error, np.nan), spec.log_y)
            self.errors.draw_bars(self.x, self.y, low, high, colors, color_of)
            return [f"± {spec.error_column}"]
        means = self._replicates(table, spec)
        color_of = color_of[means.first]
        self.errors.draw_bars(
            means.x, means.y, means.y - means.dy, means.y + means.dy, colors, color_of
        )
        self.errors.draw_bars(
            means.y, means.x, means.x - means.dx, means.x + means.dx, colors, color_of, across=True
        )
        shapes = np.full(len(means.n), CIRCLE, dtype=object)
        if self.shapes is not None:
            shapes = np.where(means.alike(self.shapes), self.shapes[means.first], CIRCLE)
        self.errors.draw_means(
            means,
            *self._mean_colors(means, colors, color_of),
            shapes,
            means.mean(self.sizes) if spec.size else None,
            HIGHLIGHT,
        )
        alone = int((means.n == 1).sum())
        note = f"{len(means.n):,} means ± {SPREADS[spec.error_bars]}"
        return [f"{note} ({alone:,} of one row, without a bar)" if alone else note]

    def _replicates(self, table: Table, spec: PlotSpec) -> Replicates:
        """The rows drawn, as groups: those that share X, or a value of the replicates column,
        and are of one category (a blank there is a replicate of nothing)."""
        keys = [] if self._color_codes is None else [self._color_codes]
        if self.shapes is not None and spec.kind != "line":  # a line joins its color's means
            keys.append(np.unique(self.shapes.astype(str), return_inverse=True)[1])
        column = spec.replicates if spec.replicates in table else None
        if column is not None:
            cats = categories(table, column, self.oids, limit=max(1, len(self.oids)))
            codes = cats.codes.copy()
            if BLANK_LABEL in cats.labels[-1:]:
                blank = codes == len(cats.labels) - 1
                codes[blank] = len(cats.labels) + np.arange(int(blank.sum()))
            keys.append(codes)
        return replicates(self.x, self.y, keys, spec.error_bars or "sd", same_x=column is None)

    def _mean_colors(
        self, means: Replicates, colors: list, color_of: np.ndarray
    ) -> tuple[list, np.ndarray]:
        """The means' colors: their category's, or that of their rows' mean value."""
        if self._color_codes is not None:
            return colors, color_of
        scale = next((s for s in self._legend_sections if isinstance(s, ColorScale)), None)
        if self._color_values is None or scale is None:
            return [DEFAULT_COLOR], color_of
        values = means.mean(self._color_values)
        steps = scale_bins(values, SCALE_STEPS, scale.lo, scale.hi)[0]
        return [*scale.colors, GRAY], steps  # -1, no value, is the last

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
                (self._color_codes == code, rgb, label)
                for code, (rgb, label) in enumerate(
                    zip(self._category_colors, self._color_labels, strict=True)
                )
            ]
        y, placings = self.y, None
        if self.several is not None:
            y = self.several.y
            placings = [self.several.placing_of(code) for code in range(len(groups))]
        lines, notes = draw_fits(
            self.plot,
            self.x,
            y,
            groups,
            spec.fit_model,
            spec.fit_degree,
            placings,
            band=spec.fit_band,
        )
        self._fit_lines.extend(lines)
        return notes

    def _groups(self, table: Table, spec: PlotSpec):
        n = len(self.oids)
        if self.several is not None:
            return self._columns_as_groups(self.several)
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
        self._category_colors = [
            category_color(code, label, special=SPECIAL) for code, label in enumerate(cats.labels)
        ]
        groups = [
            (
                cats.codes == code,
                self._category_colors[code],
                f"{label} ({cats.counts[code]:,})",
            )
            for code, label in enumerate(cats.labels)
        ]
        items = tuple((rgb, label) for _mask, rgb, label in groups)
        self._legend_sections.append(Categories(spec.color, items))
        return groups

    def _columns_as_groups(self, several: SeveralY) -> list:
        """A color for each Y column: from here on they are the points' categories."""
        self._color_labels, self._color_codes = list(several.names), several.series
        self._category_colors = [
            category_color(code, name, special=()) for code, name in enumerate(several.names)
        ]
        labels = [
            name if code < several.left else f"{name} (right axis)"
            for code, name in enumerate(several.names)
        ]
        items = tuple(zip(self._category_colors, labels, strict=True))
        self._legend_sections.append(Categories("Y", items))
        return [(several.series == code, rgb, name) for code, (rgb, name) in enumerate(items)]

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = (
            np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected
        )
        mask = (
            np.isin(self.oids, chosen)
            if len(chosen) and len(self.oids)
            else np.zeros(len(self.oids), bool)
        )
        size = self.sizes[mask] + 2 if self.spec.size else self.point_size + 2
        shapes = CIRCLE if self.shapes is None else self.shapes[mask]
        self._overlay.setData(x=self.x[mask], y=self.y[mask], size=size, symbol=shapes)
        opacity = DIMMED if any_chosen(chosen, self.oids, self.whole) else 1.0
        self.errors.show_selection(mask, opacity)
        for layer in self._layers:
            layer.setOpacity(opacity)

    # -- hits -----------------------------------------------------------------------------------
    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        return self._rows(box_mask(self.x, self.y, x0, x1, y0, y1))

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        return self._rows(lasso_mask(self.x, self.y, polygon))

    def _rows(self, hit: np.ndarray) -> np.ndarray:
        """The rows of the points *hit*, each once."""
        return self.oids[hit] if self.several is None else np.unique(self.oids[hit])

    def _nearest(self, x: float, y: float, sx: float, sy: float) -> int | None:
        return nearest(self.x, self.y, x, y, sx, sy, HOVER_RADIUS)

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        i = self._nearest(x, y, sx, sy)
        mean = self._mean_at(i, x, y, sx, sy)
        if mean is not None:
            return self.oids[self.errors.means.group == mean]
        return self.oids[[i]] if i is not None else np.empty(0, dtype=np.int64)

    def _mean_at(self, i: int | None, x: float, y: float, sx: float, sy: float) -> int | None:
        """The mean under the mouse, when it is that rather than the point *i*."""
        away = np.inf if i is None else hypot((self.x[i] - x) / sx, (self.y[i] - y) / sy)
        return self.errors.hit(x, y, sx, sy, HOVER_RADIUS, away)

    def _hover_mean(self, table: Table, i: int) -> Hover:
        """A mean: what its rows share, its value and spread, and how many they are."""
        spec, means = self.spec, self.errors.means
        first = int(means.first[i])
        y, placing = spec.y, AS_IS
        if self.several is not None:
            code = int(self.several.series[first])
            y, placing = self.several.names[code], self.several.placing_of(code)
        named = spec.replicates if spec.replicates in table else spec.color
        shared = named in table and (named == spec.replicates or self._color_codes is not None)
        title = table.cell(named, int(self.oids[first])) if shared else ""
        lines = []
        for name, value, half, log in (
            (spec.x, means.x[i], means.dx[i], spec.log_x),
            (y, placing.value(means.y[i]), means.dy[i] / placing.slope, spec.log_y),
        ):
            text = f"{name}: {shown_value(value, log):.4g}"
            if np.isfinite(half) and log:  # the bar is not as long on both sides
                text += f" ({10 ** (value - half):.4g} to {10 ** (value + half):.4g})"
            elif np.isfinite(half):
                text += f" ± {half:.3g}"
            lines.append(text)
        lines.append(f"{SPREADS[spec.error_bars]}, n = {means.n[i]:,}")
        return Hover(None, title, tuple(lines))

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._nearest(x, y, sx, sy)
        mean = self._mean_at(i, x, y, sx, sy)
        if mean is not None:
            return self._hover_mean(table, mean)
        if i is None:
            return None
        oid = int(self.oids[i])
        spec = self.spec
        lines = [
            f"{spec.x}: {table.cell(spec.x, oid)}",
            *(f"{y}: {table.cell(y, oid)}" for y in spec.ys),
        ]
        for extra in dict.fromkeys((spec.error_column, spec.color, spec.size, spec.shape)):
            if extra and extra in table and extra not in (spec.x, *spec.ys):
                lines.append(f"{extra}: {table.cell(extra, oid)}")
        return Hover(oid, "", tuple(lines))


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
                (self._color_codes == code, rgb) for code, rgb in enumerate(self._category_colors)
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
