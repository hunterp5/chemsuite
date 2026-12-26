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
"""The bars of a bar chart split by a second column, drawn in a pyqtgraph plot.

One item per series rather than one per segment, so a chart of many groups stays quick. Where
each segment stands is worked out Qt-free in ``plotdata/colored_bars.py``.
"""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg

from chemsuite.apps.table.plotdata.colored_bars import Segments
from chemsuite.apps.table.plotdata.ink import ink

from .scatter import HIGHLIGHT, brush


class ColoredBars:
    """The segments of a split bar chart in a pyqtgraph plot: one item per series, a highlight
    item for the selected rows, and error bars over the grouped means."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.segments: Segments | None = None
        self._items: list = []
        self._overlay: pg.BarGraphItem | None = None
        self._errors: pg.ErrorBarItem | None = None

    def clear(self) -> None:
        for item in (*self._items, self._overlay, self._errors):
            if item is not None:
                self.plot.removeItem(item)
        self._items = []
        self._overlay = self._errors = None
        self.segments = None

    def draw(
        self, segments: Segments, colors: list[tuple[int, int, int]], *, errors: bool = False
    ) -> None:
        """Draw *segments* in *colors*, one per series; *errors*: ± SD whiskers on each."""
        self.clear()
        self.segments = segments
        _groups, series = segments.shape
        for s in range(series):
            drawn = segments.count[:, s] > 0
            if not drawn.any():
                continue
            item = pg.BarGraphItem(
                x0=segments.x0[drawn, s],
                x1=segments.x1[drawn, s],
                y0=segments.bottom[drawn, s],
                y1=segments.top[drawn, s],
                brush=brush(colors[s], 190),
                pen=pg.mkPen(*ink().ground, 120),
            )
            self.plot.addItem(item)
            self._items.append(item)
        if errors:
            self._draw_errors(segments)

    def _draw_errors(self, segments: Segments) -> None:
        """± one standard deviation on each segment, where its rows give one."""
        spread = np.nan_to_num(segments.spread)
        drawn = (segments.count > 1) & (spread > 0)
        if not drawn.any():
            return
        middle = (segments.x0 + segments.x1) / 2
        self._errors = pg.ErrorBarItem(
            x=middle[drawn],
            y=segments.top[drawn],
            top=spread[drawn],
            bottom=spread[drawn],
            beam=0.25 * float(np.mean(segments.x1 - segments.x0)),
            pen=pg.mkPen(ink().strong, width=1.5),
        )
        self._errors.setZValue(12)
        self.plot.addItem(self._errors)

    def show_selected(self, cells: np.ndarray, dimmed: bool) -> None:
        """Mark the segments *cells* (a ``(groups, series)`` mask); *dimmed*: the rest step back."""
        if self._overlay is not None:
            self.plot.removeItem(self._overlay)
            self._overlay = None
        for item in self._items:
            item.setOpacity(0.55 if dimmed else 1.0)
        segments = self.segments
        if segments is None or not cells.any():
            return
        self._overlay = pg.BarGraphItem(
            x0=segments.x0[cells],
            x1=segments.x1[cells],
            y0=segments.bottom[cells],
            y1=segments.top[cells],
            brush=brush(HIGHLIGHT, 200),
            pen=None,
        )
        self._overlay.setZValue(10)
        self.plot.addItem(self._overlay)
