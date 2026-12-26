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
"""Least-squares curves drawn over a scatter plot: one overall, or one per category."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QPolygonF
from PySide6.QtWidgets import QGraphicsPolygonItem

from chemsuite.apps.table.plotdata.several_y import AS_IS, Placing
from chemsuite.apps.table.plotdata.stats import linear_fit
from chemsuite.apps.table.statistics.columns import fit_curve
from chemsuite.apps.table.statistics.fit_band import confidence_band

#: points along a curve (a straight line needs only its two ends)
CURVE_POINTS = 200
LINE_WIDTH = 2
BAND_FILL = 45  # a confidence band's alpha
NEUTRAL = (120, 120, 120)

#: (rows in the group, color, label or None for every point)
Group = tuple[np.ndarray, tuple[int, int, int], str | None]


def draw_fits(
    plot: pg.PlotItem,
    x: np.ndarray,
    y: np.ndarray,
    groups: Sequence[Group],
    model: str = "polynomial",
    degree: int = 1,
    placings: Sequence[Placing] | None = None,
    *,
    band: bool = False,
) -> tuple[list, list[str]]:
    """Fit *model* to each group's points and draw it across that group's x range.

    Returns the curves drawn (for the caller to remove) and one note per curve. A straight
    line (polynomial of degree 1) reports r as well as R². With *placings* (one per group) the
    groups are columns on two Y axes: each is fitted in its own units, given in full in its
    note, and drawn where its placing says; a group too small or too odd to fit
    draws nothing. With *band*, each curve lies on its 95% confidence band.
    """
    items: list = []
    notes: list[str] = []
    for i, (mask, rgb, label) in enumerate(groups):
        whole_note = label is None or placings is not None
        gx, gy = x[mask], y[mask]
        if model == "polynomial" and degree == 1:
            line = linear_fit(gx, gy)
            if line is None:
                continue
            xs = np.array([gx.min(), gx.max()])
            ys = line.slope * xs + line.intercept
            note = line.describe() if whole_note else None
            r2, n, coefficients = line.r2, line.n, ()
        else:
            fit = fit_curve(gx, gy, model, degree=degree)
            if not fit.ok:
                continue
            finite = gx[np.isfinite(gx)]
            xs = np.linspace(finite.min(), finite.max(), CURVE_POINTS)
            ys = fit.predict(xs)
            note = f"{fit.equation} · R² = {fit.r2:.3f} · n = {fit.n:,}" if whole_note else None
            r2, n, coefficients = fit.r2, fit.n, fit.coefficients
        if band:
            at = np.linspace(xs[0], xs[-1], CURVE_POINTS)
            edges = confidence_band(gx, gy, at, model, degree, coefficients)
            if edges is not None:
                placing = AS_IS if placings is None else placings[i]
                items.append(_draw_band(plot, at, *map(placing.place, edges), rgb))
        if placings is not None:
            ys, note = placings[i].place(ys), f"{label}: {note}"
        item = plot.plot(xs, ys, pen=pg.mkPen(rgb, width=LINE_WIDTH))
        item.setZValue(8)
        items.append(item)
        notes.append(note if note is not None else f"{label}: R² = {r2:.2f} (n = {n:,})")
    return items, notes


def _draw_band(
    plot: pg.PlotItem,
    x: np.ndarray,
    low: np.ndarray,
    high: np.ndarray,
    rgb: tuple[int, int, int],
) -> QGraphicsPolygonItem:
    """Shade between *low* and *high*, without widening the view to a band's far ends."""
    ok = np.isfinite(low) & np.isfinite(high)
    x, low, high = x[ok], low[ok], high[ok]
    around = zip(np.concatenate([x, x[::-1]]), np.concatenate([low, high[::-1]]), strict=True)
    item = QGraphicsPolygonItem(QPolygonF([QPointF(float(a), float(b)) for a, b in around]))
    item.setBrush(pg.mkBrush(*rgb, BAND_FILL))
    item.setPen(pg.mkPen(None))
    item.setAcceptedMouseButtons(Qt.MouseButton.NoButton)
    item.setZValue(-5)
    plot.addItem(item, ignoreBounds=True)
    return item
