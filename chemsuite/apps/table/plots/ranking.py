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
"""The Ranking Curves kind: ROC, precision-recall and enrichment, a curve per score column.

The curves and their metrics are worked out Qt-free in ``plotdata/ranking.py``; this draws them,
names each in the legend with its score, and maps a stretch of a curve back to the compounds
ranked there. Every curve is drawn over the same compounds — those with an activity and a value
in every score column — so the columns are compared on one set.
"""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER
from chemsuite.apps.table.plotdata.data import number_columns, numbers
from chemsuite.apps.table.plotdata.geometry import box_mask, lasso_mask, nearest
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.ranking import (
    CURVES,
    MAX_SCORES,
    Curve,
    active_mask,
    curve,
)
from chemsuite.apps.table.plotdata.style import category_color

from .legend import Categories, PlotLegend, Section
from .scatter import HIGHLIGHT, brush
from .scatter_item import ScatterItem
from .spec import Hover, PlotSpec

HOVER_RADIUS = 12.0
SCALE = 100.0  # the curves are drawn as percentages, which their axes are labeled in
#: what each curve's axes are called
AXES = {
    "roc": ("Inactives passed", "Actives found"),
    "pr": ("Actives found (recall)", "Of those taken (precision)"),
    "enrichment": ("Of the ranked list", "Actives found"),
}
NEEDS_ACTIVES = "Choose the column that says which compounds are active."
NEEDS_SCORES = "Choose at least one score column."
#: said when the set cannot give a curve at all
ONE_CLASS = "Every compound is active, or none is: a ranking curve needs both."


def _percent(value: float) -> str:
    return f"{100 * value:.0f}%"


def labels_of(table: Table, spec: PlotSpec, oids: np.ndarray) -> np.ndarray | None:
    """1 for an active, 0 for an inactive and -1 for a row that says neither; None without a
    usable Actives column."""
    column = spec.actives
    if not column or column not in table:
        return None
    if table.kind(column) == NUMBER:
        values = numbers(table, column, oids)
        active = active_mask(values, spec.active_cutoff, spec.active_test)
        return np.where(np.isfinite(values), active.astype(np.int64), -1)
    wanted = spec.active_value.strip().casefold()
    if not wanted:
        return None
    texts = [table.cell(column, int(o)).strip() for o in oids]
    said = np.array([t.casefold() for t in texts], dtype=object)
    blank = np.array([t == "" for t in texts])
    return np.where(blank, -1, (said == wanted).astype(np.int64))


class RankingRenderer:
    """ROC, precision-recall or enrichment curves, one per score column."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.oids = np.empty(0, dtype=np.int64)  # the compounds every curve ranks
        self.x = np.empty(0)  # every curve's points, for hits and cards
        self.y = np.empty(0)
        self.curves: list[Curve] = []
        self.spec = PlotSpec(kind="ranking")
        self.sections: list[Section] = []
        self._of_curve = np.empty(0, dtype=np.int64)  # which curve each point belongs to
        self._at_point = np.empty(0, dtype=np.int64)  # and which point of it
        self._items: list = []
        self._legend: PlotLegend | None = None
        self._overlay = ScatterItem(
            pen=pg.mkPen(HIGHLIGHT, width=1.6), brush=brush(HIGHLIGHT, 160), pxMode=True
        )
        self._overlay.setZValue(10)
        self.whole: np.ndarray | None = None  # as ScatterRenderer.whole
        self.marker = 6.0

    @property
    def legend(self) -> PlotLegend | None:
        return self._legend

    def clear(self) -> None:
        for item in self._items:
            self.plot.removeItem(item)
        self._items = []
        self.curves = []
        self.sections = []
        if self._overlay.scene() is not None:
            self.plot.removeItem(self._overlay)
        if self._legend is not None:
            self._legend.detach()
            self._legend = None

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = spec
        names = [n for n in spec.columns if n in set(number_columns(table))][:MAX_SCORES]
        labels = labels_of(table, spec, oids)
        self._name_axes(spec)
        if labels is None:
            return NEEDS_ACTIVES
        if not names:
            return NEEDS_SCORES
        scored = [numbers(table, name, oids) for name in names]
        complete = (labels >= 0) & np.all([np.isfinite(values) for values in scored], axis=0)
        kept = oids[complete]
        self.oids = kept
        if not len(kept):
            return "No compound has an activity and every score."
        shared = labels[complete]
        if not shared.sum() or shared.sum() == len(shared):
            return ONE_CLASS
        for code, (name, values) in enumerate(zip(names, scored, strict=True)):
            drawn = curve(name, kept, values[complete], shared, spec.ranking, spec.best_scores)
            self.curves.append(drawn)
            self._draw(drawn, category_color(code, name, special=()))
        self._gather()
        self._draw_chance(spec, shared)
        self._show_legend(spec)
        self.plot.addItem(self._overlay)
        actives = int(shared.sum())
        parts = [f"{len(kept):,} compounds, {actives:,} active ({_percent(actives / len(kept))})"]
        if left := len(oids) - len(kept):
            parts.append(f"{left:,} without an activity or a score")
        parts += [self._metrics_line(drawn) for drawn in self.curves]
        return " · ".join(parts)

    def _metrics_line(self, drawn: Curve) -> str:
        scores = drawn.scores
        if self.spec.ranking == "pr":
            return f"{drawn.name}: AP {scores['average_precision']:.3f}"
        return f"{drawn.name}: ROC-AUC {scores['roc_auc']:.3f}, BEDROC {scores['bedroc']:.3f}"

    def _draw(self, drawn: Curve, rgb: tuple[int, int, int]) -> None:
        item = pg.PlotDataItem(
            SCALE * drawn.x, SCALE * drawn.y, pen=pg.mkPen(rgb, width=2.0), name=drawn.name
        )
        item.setZValue(5)
        self.plot.addItem(item)
        self._items.append(item)

    def _gather(self) -> None:
        """Every curve's points as one set, with where each came from."""
        self.x = SCALE * np.concatenate([c.x for c in self.curves])
        self.y = SCALE * np.concatenate([c.y for c in self.curves])
        self._of_curve = np.concatenate(
            [np.full(len(c.x), code, dtype=np.int64) for code, c in enumerate(self.curves)]
        )
        self._at_point = np.concatenate([np.arange(len(c.x)) for c in self.curves])

    def _draw_chance(self, spec: PlotSpec, labels: np.ndarray) -> None:
        """What picking at random gives: the diagonal, or the share of actives for precision."""
        pen = pg.mkPen(ink().faint, width=1.2, style=Qt.PenStyle.DashLine)
        if spec.ranking == "pr":
            share = SCALE * float(labels.mean())
            line = pg.PlotDataItem([0.0, SCALE], [share, share], pen=pen)
        else:
            line = pg.PlotDataItem([0.0, SCALE], [0.0, SCALE], pen=pen)
        line.setZValue(-5)
        self.plot.addItem(line, ignoreBounds=True)
        self._items.append(line)

    def _show_legend(self, spec: PlotSpec) -> None:
        if not spec.legend or not self.curves:
            return
        items = []
        for code, drawn in enumerate(self.curves):
            scores = drawn.scores
            if spec.ranking == "pr":
                label = f"{drawn.name} · AP {scores['average_precision']:.3f}"
            elif spec.ranking == "enrichment":
                label = (
                    f"{drawn.name} · EF1% {scores['ef0.01']:.1f}, EF5% {scores['ef0.05']:.1f}, "
                    f"BEDROC {scores['bedroc']:.3f}"
                )
            else:
                label = f"{drawn.name} · AUC {scores['roc_auc']:.3f}"
            items.append((category_color(code, drawn.name, special=()), label))
        self.sections = [Categories(CURVES[spec.ranking], tuple(items))]
        self._legend = PlotLegend(self.sections)
        self._legend.attach(self.plot)

    def _name_axes(self, spec: PlotSpec) -> None:
        across, up = AXES[spec.ranking]
        self.plot.setLabel("bottom", f"{across} (%)")
        self.plot.setLabel("left", f"{up} (%)")

    # -- the selection --------------------------------------------------------------------------
    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        """Mark the steps that hold a selected compound, on every curve."""
        chosen = (
            np.fromiter(selected, dtype=np.int64) if isinstance(selected, frozenset) else selected
        )
        if not len(chosen) or not self.curves:
            self._overlay.setData(x=[], y=[])
            return
        xs: list[float] = []
        ys: list[float] = []
        for code, drawn in enumerate(self.curves):
            held = np.isin(drawn.oids, chosen)
            if not held.any():
                continue
            steps = np.searchsorted(drawn.upto[1:], np.flatnonzero(held), side="right")
            points = np.unique(np.clip(steps + 1, 1, len(drawn.x) - 1))
            mine = self._of_curve == code
            xs.extend(self.x[mine][points].tolist())
            ys.extend(self.y[mine][points].tolist())
        self._overlay.setData(x=np.array(xs), y=np.array(ys), size=self.marker + 3)

    def _rows_of(self, hit: np.ndarray) -> np.ndarray:
        """The compounds the points *hit* stand for, across the curves they belong to."""
        found: list[np.ndarray] = []
        for code, drawn in enumerate(self.curves):
            mine = hit & (self._of_curve == code)
            if mine.any():
                found.append(drawn.rows_at(self._at_point[mine]))
        if not found:
            return np.empty(0, dtype=np.int64)
        return np.unique(np.concatenate(found))

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        return self._rows_of(box_mask(self.x, self.y, x0, x1, y0, y1))

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        return self._rows_of(lasso_mask(self.x, self.y, polygon))

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        i = nearest(self.x, self.y, x, y, sx, sy, HOVER_RADIUS)
        if i is None:
            return np.empty(0, dtype=np.int64)
        hit = np.zeros(len(self.x), dtype=bool)
        hit[i] = True
        return self._rows_of(hit)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = nearest(self.x, self.y, x, y, sx, sy, HOVER_RADIUS)
        if i is None or not self.curves:
            return None
        drawn = self.curves[int(self._of_curve[i])]
        at = int(self._at_point[i])
        taken = int(drawn.upto[at]) if at < len(drawn.upto) else len(drawn.oids)
        found = int(drawn.labels[:taken].sum())
        across, up = AXES[self.spec.ranking]
        lines = [
            f"{across}: {self.x[i]:.0f}%",
            f"{up}: {self.y[i]:.0f}%",
            f"{taken:,} compounds taken, {found:,} of {drawn.actives:,} actives",
        ]
        return Hover(None, drawn.name, tuple(lines))
