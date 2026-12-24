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
"""The Dose-Response plot kind: compounds' points and fitted curves on a log concentration axis
(``docs/DOSE_PLAN.md``, E4).

It reads what Fit Curves writes (each row's "Points (µM)" and "Fixed" cells), so it works on any
document holding them, and refits each drawn compound (a millisecond each) to draw its curve.
A row whose Hill cell is blank (inactive, or no fit) shows its points only.
"""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg

from chemsuite.apps.table.doseresponse.batch import Settings, fit_curve
from chemsuite.apps.table.doseresponse.columns import NEEDS_POINTS, points_column, points_unit
from chemsuite.apps.table.doseresponse.points import Points, decode
from chemsuite.apps.table.doseresponse.report import FIXED, decode_fixed
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.geometry import box_mask, lasso_mask, nearest
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.style import category_color

from .legend import Categories, PlotLegend
from .renderers import DIMMED
from .scatter_item import ScatterItem
from .spec import DOSE, Hover, PlotSpec

#: the most compounds drawn at once, each in its own color
MAX_CURVES = 12
MARGIN = 0.3  # log units drawn beyond the tested concentrations
CURVE_STEPS = 160
POINT_SIZE = 8.0
HOVER_RADIUS = 10.0
LABEL = "ID"  # the compounds' names, as Fit Curves writes them
HILL = "Hill"


class DoseRenderer:
    """The selected compounds (up to :data:`MAX_CURVES`) or, with none selected, the table's
    current row (the first plotted compounds when there is none): points (hollow when left out
    of the fit) and curves, one color each."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.spec = PlotSpec(kind=DOSE)
        self.table: Table | None = None
        self.oids = np.empty(0, dtype=np.int64)
        self.column: str | None = None
        self.unit = "µM"
        #: the table's current row, drawn alone while nothing is selected (set by the panel)
        self.current: int | None = None
        self._items: list = []
        #: the rows of every pane when this draws one of a split plot: it then draws its own
        #: compounds whatever is selected, and the selection stands out
        self.whole: np.ndarray | None = None
        self._drawn: list[int] = []
        self._by_row: dict[int, list] = {}
        self._legend: PlotLegend | None = None
        self._px = np.empty(0)  # every drawn point, for hover and hit tests
        self._py = np.empty(0)
        self._poids = np.empty(0, dtype=np.int64)
        self._pindex = np.empty(0, dtype=np.int64)  # its index in the row's points
        self._points: dict[int, Points] = {}

    def clear(self) -> None:
        self._clear_drawing()
        self.plot.showGrid(x=True, y=True, alpha=0.15)

    def _clear_drawing(self) -> None:
        for item in self._items:
            self.plot.removeItem(item)
        self._items = []
        self._drawn, self._by_row = [], {}
        if self._legend is not None:
            self._legend.detach()
            self._legend = None
        self._px, self._py = np.empty(0), np.empty(0)
        self._poids = np.empty(0, dtype=np.int64)
        self._pindex = np.empty(0, dtype=np.int64)
        self._points = {}

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.table, self.spec, self.oids = table, spec, oids
        self.column = points_column(table.column_names)
        if self.column is None:
            return NEEDS_POINTS + "."
        self.unit = points_unit(self.column)
        self.plot.setLabel("bottom", f"Concentration ({self.unit})")
        self.plot.setLabel("left", "Response")
        shown = min(len(oids), MAX_CURVES)
        if self.whole is not None:
            return f"{shown:,} of {len(oids):,} compounds"
        return (
            f"{len(oids):,} compounds; the selected ones are drawn ({shown:,} at most "
            f"{MAX_CURVES}), or the current row when none is"
        )

    def _chosen(self, selected: frozenset[int] | np.ndarray) -> np.ndarray:
        picked = np.fromiter(selected, dtype=np.int64) if not isinstance(selected, np.ndarray) \
            else selected.astype(np.int64)  # fmt: skip
        if self.whole is not None:  # the selected ones first, when not all fit
            first = np.argsort(~np.isin(self.oids, picked), kind="stable")[:MAX_CURVES]
            return self.oids[np.sort(first)]
        if len(picked):
            return self.oids[np.isin(self.oids, picked)][:MAX_CURVES]
        if self.current is not None and np.isin(self.current, self.oids):
            return np.array([self.current], dtype=np.int64)
        return self.oids[:MAX_CURVES]

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        chosen = [int(o) for o in self._chosen(selected)]
        if self.whole is None or not self._drawn or chosen != self._drawn:
            self._draw_rows(chosen)
        if self.whole is not None:
            marked = {int(o) for o in selected}
            dim = any(int(o) in marked for o in self.whole) if marked else False
            for oid, items in self._by_row.items():
                for item in items:
                    item.setOpacity(DIMMED if dim and oid not in marked else 1.0)

    def _draw_rows(self, chosen: list[int]) -> None:
        self._clear_drawing()
        table, column = self.table, self.column
        if table is None or column is None or not len(self.oids):
            return
        self._drawn = chosen
        slots = table.slots_of(chosen)
        cells = table.column(column)
        fixed_cells = table.column(FIXED) if FIXED in table.column_names else None
        hills = table.column(HILL) if HILL in table.column_names else None
        labels = table.column(LABEL) if LABEL in table.column_names else None
        entries = []
        xs, ys, owners, indices = [], [], [], []
        for n, (oid, slot) in enumerate(zip(chosen, slots, strict=True)):
            try:
                points = decode(cells.display(int(slot)))
                fixed = decode_fixed(fixed_cells.display(int(slot))) if fixed_cells else {}
            except ValueError:
                continue
            if not len(points):
                continue
            rgb = category_color(n, str(n), special=())
            before = len(self._items)
            self._draw(points, fixed, rgb, hills is None or hills.display(int(slot)) != "")
            self._by_row[oid] = self._items[before:]
            name = labels.display(int(slot)) if labels is not None else f"Row {oid}"
            entries.append((rgb, name))
            self._points[oid] = points
            xs.append(np.log10(points.conc))
            ys.append(points.resp)
            owners.append(np.full(len(points), oid))
            indices.append(np.arange(len(points)))
        if xs:
            self._px, self._py = np.concatenate(xs), np.concatenate(ys)
            self._poids = np.concatenate(owners).astype(np.int64)
            self._pindex = np.concatenate(indices).astype(np.int64)
        # a pane of one compound is headed by its value already
        if entries and self.spec.legend and (self.whole is None or len(entries) > 1):
            self._legend = PlotLegend([Categories("Compound", tuple(entries))])
            self._legend.attach(self.plot)

    def _draw(self, points: Points, fixed: dict, rgb: tuple[int, int, int], fitted: bool) -> None:
        x = np.log10(points.conc)
        pen = pg.mkPen(rgb, width=1.5)
        filled, hollow = pg.mkBrush(*rgb, 230), pg.mkBrush(*ink().ground)
        brushes = [hollow if out else filled for out in points.excluded]
        dots = ScatterItem(x=x, y=points.resp, size=POINT_SIZE, pen=pen, brush=brushes)
        self.plot.addItem(dots)
        self._items.append(dots)
        if not fitted:
            return
        curve = fit_curve(points, Settings(), fixed)
        if not curve.fit.ok:
            return
        grid = np.linspace(float(x.min()) - MARGIN, float(x.max()) + MARGIN, CURVE_STEPS)
        line = pg.PlotDataItem(grid, curve.fit.predict(grid), pen=pg.mkPen(rgb, width=2))
        self.plot.addItem(line)
        self._items.append(line)

    # -- hit tests and hover ----------------------------------------------------------------------
    def _nearest(self, x: float, y: float, sx: float, sy: float) -> int | None:
        return nearest(self._px, self._py, x, y, sx, sy, HOVER_RADIUS)

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        return np.unique(self._poids[box_mask(self._px, self._py, x0, x1, y0, y1)])

    def hit_lasso(self, polygon: np.ndarray) -> np.ndarray:
        return np.unique(self._poids[lasso_mask(self._px, self._py, polygon)])

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        i = self._nearest(x, y, sx, sy)
        return self._poids[[i]] if i is not None else np.empty(0, dtype=np.int64)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._nearest(x, y, sx, sy)
        if i is None:
            return None
        oid, index = int(self._poids[i]), int(self._pindex[i])
        points = self._points[oid]
        conc, resp = float(points.conc[index]), float(points.resp[index])
        point = f"{conc:.4g} {self.unit}: {resp:.4g}"
        lines = [point + (" (left out of the fit)" if points.excluded[index] else "")]
        potency = next((n for n in table.column_names if n.endswith(f"({self.unit})")
                        and not n.startswith(("Points", "95% CI"))), None)  # fmt: skip
        value = table.cell(potency, oid) if potency is not None else ""
        if value:  # "IC50 (µM): > 30" for a qualified one
            qualifier = f"{potency.split(' (')[0]} qualifier"
            mark = table.cell(qualifier, oid) if qualifier in table.column_names else ""
            lines.append(f"{potency}: {mark} {value}".replace(":  ", ": "))
        title = table.cell(LABEL, oid) if LABEL in table.column_names else ""
        return Hover(oid, title, tuple(lines))
