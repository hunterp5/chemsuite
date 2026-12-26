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
"""The Observed vs Predicted plot kind: a model's predictions against the measured values, with
the y = x line, bands at ±0.5 and ±1, R², RMSE and MAE in the corner, and the points colored
by the applicability domain when the table has the model's "In Domain" column.

Observed is on X and predicted on Y. The kind reads the columns the QSAR tools write
(``apps/table/tools/qsar/columns.py``): "<target> Predicted" and "<target> In Domain" beside
"<target>".
"""

from __future__ import annotations

import math

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QColor, QPolygonF
from PySide6.QtWidgets import QGraphicsPolygonItem

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.data import xy
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.statistics.agreement import (
    BANDS,
    IN_DOMAIN,
    Difference,
    agreement,
    difference,
)

from .legend import Categories
from .scatter import ScatterRenderer
from .spec import PlotSpec

BAND_RGB = (90, 140, 200)
INSIDE_RGB = (31, 119, 180)
OUTSIDE_RGB = (240, 130, 30)
DOMAIN_LABELS = {"Yes": "In domain", "No": "Outside"}


def _number(value: float, digits: int = 2) -> str:
    return "–" if not math.isfinite(value) else f"{value:.{digits}f}"


class ObsPredRenderer(ScatterRenderer):
    """Predicted (Y) against observed (X) over the y = x line and its bands, or the same pair as
    residuals or a Bland-Altman plot (:data:`AGREEMENT_VIEWS`).

    The points are placed by the view: the colors, sizes, shapes and the selection are a
    scatter's throughout, so only the coordinates and what is drawn behind them change.
    """

    def __init__(self, plot: pg.PlotItem) -> None:
        super().__init__(plot)
        self.scores: dict[str, float] = {}
        #: the Bland-Altman summary, when that is drawn
        self.difference: Difference | None = None
        self._reference: list = []
        self._stats: pg.LabelItem | None = None

    def clear(self) -> None:
        super().clear()
        for item in self._reference:
            self.plot.removeItem(item)
        self._reference = []
        if self._stats is not None:
            scene = self._stats.scene()
            self._stats.setParentItem(None)
            if scene is not None:
                scene.removeItem(self._stats)
            self._stats = None

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        if not spec.x or not spec.y:
            self.clear()
            self.spec = spec
            return "Choose the observed (X) and predicted (Y) columns."
        summary = super().build(table, spec, oids)
        self._name_axes(spec)
        self._draw_reference(table, spec)
        self._draw_stats(spec)
        return " · ".join([summary, *self._summary(spec)])

    def _place_points(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> list[str]:
        """The pair of columns, placed as the view asks; the scores are taken of the pair
        itself, whichever way it is drawn."""
        parts = super()._place_points(table, spec, oids)
        observed, predicted = self.x.copy(), self.y.copy()
        self.scores = agreement(observed, predicted)
        self.difference = difference(observed, predicted)
        if spec.agreement == "residuals":
            self.x, self.y = predicted, predicted - observed
        elif spec.agreement == "bland":
            self.x, self.y = (observed + predicted) / 2, predicted - observed
        return parts

    def _name_axes(self, spec: PlotSpec) -> None:
        across = f"Observed {spec.x}" if spec.x_label == "" else spec.x_label
        up = spec.y
        if spec.agreement == "residuals":
            across, up = spec.y, f"{spec.y} − observed {spec.x}"
        elif spec.agreement == "bland":
            across, up = f"Mean of {spec.x} and {spec.y}", f"{spec.y} − {spec.x}"
        self.plot.setLabel("bottom", across)
        self.plot.setLabel("left", up)

    def _summary(self, spec: PlotSpec) -> list[str]:
        """What the status line says of the agreement, for the view drawn."""
        s = self.scores
        if spec.agreement == "bland" and self.difference is not None:
            gap = self.difference
            return [
                f"bias {_number(gap.bias)} ± {_number(gap.spread)} (SD)",
                f"95% of differences within {_number(gap.low)} to {_number(gap.high)}",
            ]
        parts = [f"R² {_number(s['r2'])}, RMSE {_number(s['rmse'])}, MAE {_number(s['mae'])}"]
        if spec.agreement == "residuals" and self.difference is not None:
            parts.append(f"bias {_number(self.difference.bias)}")
        parts.append(
            f"{_number(100 * s['within_0.5'], 0)}% within ±0.5, "
            f"{_number(100 * s['within_1.0'], 0)}% within ±1"
        )
        return parts

    def _draw_reference(self, table: Table, spec: PlotSpec) -> None:
        """The y = x line and its bands, or the zero line (residuals), or the bias and the
        limits of agreement (Bland-Altman)."""
        if spec.agreement != "predicted":
            self._draw_level_lines(spec)
            return
        values = np.concatenate([self.x, self.y])
        if self.whole is not None:  # as long in every pane of a split plot
            every = xy(table, spec.x, spec.y, self.whole)
            values = np.concatenate([every.x, every.y])
        values = values[np.isfinite(values)]
        if not len(values):
            return
        lo, hi = float(values.min()), float(values.max())
        pad = max(0.5, 0.05 * (hi - lo))
        lo, hi = lo - pad, hi + pad
        if spec.bands:
            for width, alpha in zip(BANDS, (35, 45), strict=True):
                corners = [(lo, lo - width), (hi, hi - width), (hi, hi + width), (lo, lo + width)]
                band = QGraphicsPolygonItem(QPolygonF([QPointF(x, y) for x, y in corners]))
                band.setBrush(QColor(*BAND_RGB, alpha))
                band.setPen(pg.mkPen(None))
                band.setZValue(-10)
                self._add_reference(band)
        line = pg.PlotDataItem([lo, hi], [lo, hi], pen=pg.mkPen(ink().strong, width=1.2))
        line.setZValue(-5)
        self._add_reference(line)

    def _draw_level_lines(self, spec: PlotSpec) -> None:
        """Flat lines across the plot: zero, and for Bland-Altman the bias and its limits."""
        across = self.x[np.isfinite(self.x)]
        if not len(across):
            return
        lo, hi = float(across.min()), float(across.max())
        pad = max(0.5, 0.05 * (hi - lo))
        lo, hi = lo - pad, hi + pad
        gap = self.difference
        if spec.agreement == "bland" and gap is not None:
            if spec.bands:
                band = QGraphicsPolygonItem(
                    QPolygonF(
                        [
                            QPointF(lo, gap.low),
                            QPointF(hi, gap.low),
                            QPointF(hi, gap.high),
                            QPointF(lo, gap.high),
                        ]
                    )
                )
                band.setBrush(QColor(*BAND_RGB, 35))
                band.setPen(pg.mkPen(None))
                band.setZValue(-10)
                self._add_reference(band)
            for level in (gap.bias, gap.low, gap.high):
                style = Qt.PenStyle.SolidLine if level == gap.bias else Qt.PenStyle.DashLine
                line = pg.PlotDataItem(
                    [lo, hi], [level, level], pen=pg.mkPen(ink().strong, width=1.2, style=style)
                )
                line.setZValue(-5)
                self._add_reference(line)
            return
        if spec.bands:  # the ±0.5 and ±1 bands about no error at all
            for width, alpha in zip(BANDS, (35, 45), strict=True):
                corners = [(lo, -width), (hi, -width), (hi, width), (lo, width)]
                band = QGraphicsPolygonItem(QPolygonF([QPointF(x, y) for x, y in corners]))
                band.setBrush(QColor(*BAND_RGB, alpha))
                band.setPen(pg.mkPen(None))
                band.setZValue(-10)
                self._add_reference(band)
        zero = pg.PlotDataItem([lo, hi], [0.0, 0.0], pen=pg.mkPen(ink().strong, width=1.2))
        zero.setZValue(-5)
        self._add_reference(zero)

    def _add_reference(self, item) -> None:
        self.plot.addItem(item)
        self._reference.append(item)

    def _draw_stats(self, spec: PlotSpec) -> None:
        s = self.scores
        lines = [
            f"n = {int(s['n']):,}",
            f"R² = {_number(s['r2'])}",
            f"RMSE = {_number(s['rmse'])}",
            f"MAE = {_number(s['mae'])}",
        ]
        if spec.agreement == "bland" and self.difference is not None:
            gap = self.difference
            lines = [
                f"n = {gap.n:,}",
                f"bias = {_number(gap.bias)}",
                f"limits {_number(gap.low)} to {_number(gap.high)}",
            ]
        self._stats = pg.LabelItem("<br>".join(lines), color=ink().strong, justify="left")
        self._stats.setParentItem(self.plot.getViewBox())
        self._stats.anchor(itemPos=(0, 0), parentPos=(0, 0), offset=(10, 10))

    def _groups(self, table: Table, spec: PlotSpec):
        """The In Domain column's Yes and No in fixed colors; any other column as a scatter."""
        groups = super()._groups(table, spec)
        if not (spec.color and spec.color.endswith(IN_DOMAIN) and self._color_labels):
            return groups
        recolored = []
        for (mask, _rgb, label), name in zip(groups, self._color_labels, strict=True):
            title = DOMAIN_LABELS.get(name)
            if title is None:
                recolored.append((mask, _rgb, label))
                continue
            rgb = INSIDE_RGB if name == "Yes" else OUTSIDE_RGB
            recolored.append((mask, rgb, title + label.removeprefix(name)))
        items = tuple((rgb, label) for _mask, rgb, label in recolored)
        self._legend_sections[-1] = Categories("Applicability domain", items)
        return recolored
