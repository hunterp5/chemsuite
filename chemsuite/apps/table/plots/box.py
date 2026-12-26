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
"""The Box Plot kind: the spread of a number column in each group of a text column, as boxes or
violins, with a point per row in a jittered strip or a swarm.

The rows can be clicked, boxed, lassoed and hovered just like a scatter plot's (it reuses the
scatter hit tests and selection overlay). Without points, a click takes the group's rows.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QSizeF, QTimer

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.data import categories, log_values, numbers
from chemsuite.apps.table.plotdata.geometry import box_mask, jitter
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.stats import BoxStats, box_stats
from chemsuite.apps.table.plotdata.style import DEFAULT_COLOR
from chemsuite.apps.table.plotdata.swarm import swarm
from chemsuite.apps.table.plotdata.violin import Violin, violin

from .scatter import POINT_SIZE, ScatterRenderer, below_zero, brush
from .scatter_item import ScatterItem
from .spec import Hover, PlotSpec

#: what is drawn for each group, and its rows' points
SHAPES = {"box": "Box", "violin": "Violin", "both": "Violin with Box", "none": "None"}
POINTS = {"strip": "Strip", "swarm": "Swarm", "none": "None"}
#: pixels: a zoom can change the room the axis numbers take by this, which moves no point
ONE_TICK_LABEL = 12.0
QUIET_MS = 120  # after the last resize, a swarm is laid out again


class BoxRenderer(ScatterRenderer):
    BOX_HALF = 0.35
    INNER_HALF = 0.07  # a box inside a violin
    JITTER = 0.5
    SWARM_WIDTH = 0.8
    FIT_ROOM = 1.1  # the view that fits the data is about this much taller than the data
    MAX_GROUPS = 30

    def __init__(self, plot: pg.PlotItem) -> None:
        super().__init__(plot)
        self.codes = np.empty(0, dtype=np.int64)
        self.labels: list[str] = []
        self.stats: list[BoxStats | None] = []
        self.violins: list[Violin | None] = []
        self._shape_items: list = []
        self._range = (0.0, 1.0)  # the values the fitted view shows
        self._laid_for = QSizeF()  # the view's size when a swarm was laid out
        self._chosen: frozenset[int] | np.ndarray = frozenset()
        #: called when the points moved without being drawn anew (the cards beside them follow)
        self.moved: Callable[[], None] | None = None
        self._timer = QTimer(plot)
        self._timer.setSingleShot(True)
        self._timer.setInterval(QUIET_MS)
        self._timer.timeout.connect(self.lay_out_again)
        plot.getViewBox().sigResized.connect(self._resized)

    def clear(self) -> None:
        super().clear()
        self._timer.stop()
        for item in self._shape_items:
            self.plot.removeItem(item)
        self._shape_items = []
        self.plot.getAxis("bottom").setTicks(None)

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        self.clear()
        self.spec = PlotSpec(
            kind="box",
            x=spec.x,
            y=spec.y,
            log_y=spec.log_y,
            y_axis=spec.y_axis,
            box_shape=spec.box_shape,
            box_points=spec.box_points,
        )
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
        self._range = self._shown_range(table, spec)
        self.x = self._places()
        self.point_size = POINT_SIZE - 2
        self.sizes = np.full(len(self.oids), self.point_size)
        if spec.box_points != "none":
            points = ScatterItem(
                x=self.x,
                y=self.y,
                size=self.point_size,
                pen=ink().outline,
                brush=brush(DEFAULT_COLOR, 110),
                pxMode=True,
            )
            self.plot.addItem(points)
            self._layers = [points]
        self.plot.addItem(self._overlay)
        self._draw_shapes()
        self.plot.getAxis("bottom").setTicks(
            [[(i, label[:18]) for i, label in enumerate(self.labels)]]
        )
        self.plot.setLabel("bottom", spec.x or "")
        self.plot.setLabel("left", spec.y)
        groups = len(self.labels)
        status = f"{len(self.oids):,} values in {groups} group{'s' if groups != 1 else ''}"
        status += f" · {missing:,} blank or not a number" if missing else ""
        return status + "".join(" · " + part for part in below_zero(below))

    # -- the points -----------------------------------------------------------------------------
    def _shown_range(self, table: Table, spec: PlotSpec) -> tuple[float, float]:
        """The values the fitted view spans: those of every pane, unless each has its own."""
        values = self.y
        if self.whole is not None and not spec.free_y:
            values = numbers(table, spec.y, self.whole)
            values = log_values(values)[0] if spec.log_y else values
            values = values[np.isfinite(values)]
        if not len(values):
            return 0.0, 1.0
        data = (float(values.min()), float(values.max()))
        return spec.y_axis.span(data, spec.log_y) or data

    def _places(self) -> np.ndarray:
        """Where the points stand across the plot."""
        if self.spec.box_points != "swarm":
            return self.codes + jitter(self.oids, self.JITTER)
        size = self._laid_for = self.plot.getViewBox().size()
        low, high = self._range
        up = size.height() / (max(high - low, 1e-12) * self.FIT_ROOM)  # pixels per unit
        over = max(size.width() / max(len(self.labels), 1), 1.0)
        x = self.codes.astype(np.float64)
        diameter = POINT_SIZE - 1  # with its outline
        for code in range(len(self.labels)):
            mine = np.flatnonzero(self.codes == code)
            x[mine] += swarm(self.y[mine] * up, diameter, self.SWARM_WIDTH * over) / over
        return x

    def _resized(self, *_args) -> None:
        if self.spec.box_points != "swarm" or not self._layers:
            return
        now, then = self.plot.getViewBox().size(), self._laid_for
        away = max(abs(now.width() - then.width()), abs(now.height() - then.height()))
        if away > ONE_TICK_LABEL:
            self._timer.start()

    def lay_out_again(self) -> None:
        """Set a swarm's points for the plot's size now."""
        self._timer.stop()
        if not self._layers:
            return
        self.x = self._places()
        self._layers[0].setData(x=self.x, y=self.y)
        self.show_selection(self._chosen)
        if self.moved is not None:
            self.moved()

    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        self._chosen = selected
        super().show_selection(selected)

    # -- the shapes -----------------------------------------------------------------------------
    def _draw_shapes(self) -> None:
        groups = [self.y[self.codes == i] for i in range(len(self.labels))]
        self.stats = [box_stats(values) for values in groups]
        self.violins = [None] * len(groups)
        if self.labels and len(self.y):  # every group has its place, whatever is drawn in it
            ends = [-self.BOX_HALF, len(self.labels) - 1 + self.BOX_HALF]
            room = ScatterItem(x=ends, y=[self.y[0]] * 2, size=0, pen=None, brush=None)
            self.plot.addItem(room)
            self._shape_items.append(room)
        shape = self.spec.box_shape
        if shape in ("violin", "both"):
            self.violins = [violin(values) for values in groups]
            self._draw_violins()
        if shape in ("box", "both"):
            self._draw_boxes(self.BOX_HALF if shape == "box" else self.INNER_HALF)

    def _draw_violins(self) -> None:
        for i, found in enumerate(self.violins):
            if found is None:
                continue
            half = found.widths() * self.BOX_HALF
            xs = np.concatenate([i - half, (i + half)[::-1]])
            ys = np.concatenate([found.at, found.at[::-1]])
            item = pg.PlotCurveItem(
                np.append(xs, xs[0]),
                np.append(ys, ys[0]),
                pen=pg.mkPen(DEFAULT_COLOR, width=1.5),
                brush=brush(DEFAULT_COLOR, 45),
                fillLevel="enclosed",
                antialias=True,
            )
            item.setZValue(-5)  # under the points
            self.plot.addItem(item)
            self._shape_items.append(item)

    def _draw_boxes(self, half: float) -> None:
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
            self._shape_items.append(item)

    # -- hits -----------------------------------------------------------------------------------
    def _group_at(self, x: float, y: float) -> int | None:
        """The group whose box or violin is at a point of the plot."""
        group = int(round(x))
        if self.spec.box_shape == "none" or not 0 <= group < len(self.stats):
            return None
        away = abs(x - group) / self.BOX_HALF
        found, box = self.violins[group], self.stats[group]
        if found is not None:
            return group if found.holds(y, away) else None
        if box is None or self.spec.box_shape == "violin":
            return None
        return group if away <= 1 and box.low <= y <= box.high else None

    def _nearest(self, x: float, y: float, sx: float, sy: float) -> int | None:
        return None if self.spec.box_points == "none" else super()._nearest(x, y, sx, sy)

    def hit_point(self, x: float, y: float, sx: float, sy: float) -> np.ndarray:
        group = self._group_at(x, y) if self.spec.box_points == "none" else None
        return super().hit_point(x, y, sx, sy) if group is None else self.oids[self.codes == group]

    def hit_box(self, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
        if self.spec.box_points != "none":
            return super().hit_box(x0, y0, x1, y1)
        # no points to catch: the rows of the groups it touches, by their values
        half = self.BOX_HALF
        low, high = min(x0, x1) - half, max(x0, x1) + half
        return self._rows(box_mask(self.codes, self.y, low, high, y0, y1))

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._nearest(x, y, sx, sy)
        if i is not None:
            oid = int(self.oids[i])
            lines = [f"{self.spec.y}: {table.cell(self.spec.y, oid)}"]
            if self.spec.x:
                lines.append(f"{self.spec.x}: {self.labels[int(self.codes[i])]}")
            return Hover(oid, "", tuple(lines))
        group = self._group_at(x, y)
        if group is None:
            return None
        box = self.stats[group]
        return Hover(None, self.labels[group], (box.describe(log=self.spec.log_y),))
