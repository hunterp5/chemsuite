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
"""Draws a plot's reference lines and bands, behind its points."""

from __future__ import annotations

import pyqtgraph as pg
from PySide6.QtCore import Qt

from chemsuite.apps.table.plotdata.references import COLORS, Reference

from .scatter import ScatterRenderer
from .spec import PlotSpec

BEHIND = -20
FILL = 45  # a band's alpha
ALONG = 0.98  # where a note ends, along its line
NO_LINE = pg.mkPen(None)


class ReferenceLines:
    """Those of one 2D plot, or of a pane. They never widen the view."""

    def __init__(self, plot: pg.PlotItem) -> None:
        self.plot = plot
        self.items: list[pg.GraphicsObject] = []

    def clear(self) -> None:
        for item in self.items:
            self.plot.removeItem(item)
        self.items = []

    def draw(self, spec: PlotSpec, renderer: object) -> None:
        self.clear()
        several = renderer.several if isinstance(renderer, ScatterRenderer) else None
        for reference in spec.references:
            place = reference.drawn(spec.log_x if reference.axis == "x" else spec.log_y)
            if place is None:
                continue
            low, high = place
            if reference.axis == "right":
                if several is None or several.left == len(several.names):
                    continue  # nothing is drawn on that axis
                low = several.placing.place(low)
                high = None if high is None else several.placing.place(high)
            across = spec.x_axis if reference.axis == "x" else spec.y_axis
            self._draw(reference, low, high, across.reverse)

    def _draw(self, reference: Reference, low: float, high: float | None, reverse: bool) -> None:
        upright = reference.axis == "x"
        rgb = COLORS[reference.color][1]
        line, at = pg.mkPen(rgb, width=1.5, style=Qt.PenStyle.DashLine), low
        if high is not None:
            band = pg.LinearRegionItem(
                (low, high),
                orientation="vertical" if upright else "horizontal",
                brush=pg.mkBrush(*rgb, FILL),
                pen=NO_LINE,
                movable=False,
            )
            self._add(band)
            # its note is written inside its upper (or right) edge on the screen
            line, at = NO_LINE, low if reverse else high
        if high is not None and not reference.note:
            return
        # beside an upright line, at its left, reading upward; above a level one, but inside a band
        end = (1, 1) if upright or high is None else (1, 0)
        options = {
            "position": ALONG,
            "color": rgb,
            "anchors": [end, end],
            "rotateAxis": (1, 0) if upright else None,
        }
        self._add(
            pg.InfiniteLine(
                pos=at,
                angle=90 if upright else 0,
                pen=line,
                movable=False,
                label=_plain(reference.note) or None,
                labelOpts=options,
            )
        )

    def _add(self, item: pg.GraphicsObject) -> None:
        item.setZValue(BEHIND)
        self.plot.addItem(item, ignoreBounds=True)
        self.items.append(item)


def _plain(note: str) -> str:
    """*note* as written: pyqtgraph would read braces as a format."""
    return note.replace("{", "{{").replace("}", "}}")
