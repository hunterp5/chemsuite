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
"""Puts the user's axis settings on a 2D plot: which way its axes run, how they write numbers, and
the part of the data they show."""

from __future__ import annotations

import pyqtgraph as pg

from chemsuite.apps.table.plotdata.axis_range import Span

from .log_axis import PlotAxis
from .scatter import ScatterRenderer
from .spec import PlotSpec


def dress_axes(plot: pg.PlotItem, spec: PlotSpec) -> None:
    """The direction of *plot*'s axes and how their numbers are written."""
    box = plot.getViewBox()
    box.invertX(spec.x_axis.reverse)
    box.invertY(spec.y_axis.reverse)
    looks = (("bottom", spec.x_axis), ("left", spec.y_axis), ("right", spec.right_axis))
    for side, look in looks:
        axis = plot.getAxis(side)
        if isinstance(axis, PlotAxis):
            axis.write_as(look.numbers)


def typed_spans(
    spec: PlotSpec, renderer: object, data: tuple[Span | None, Span | None]
) -> tuple[Span | None, Span | None]:
    """What the X and Y axes show by the user's settings, over *data* (the spans drawn); None for
    an axis that follows its data."""
    across = spec.x_axis.span(data[0], spec.log_x)
    several = renderer.several if isinstance(renderer, ScatterRenderer) else None
    if several is not None and several.view is not None:  # both Y axes read as typed
        return across, several.view
    return across, spec.y_axis.span(data[1], spec.log_y)


def fit_view(plot: pg.PlotItem, spec: PlotSpec, renderer: object) -> None:
    """Show the data, between the ends typed for an axis that has any."""
    box = plot.getViewBox()
    bounds = box.childrenBounds()
    data = tuple(None if b is None else (float(b[0]), float(b[1])) for b in bounds)
    across, up = typed_spans(spec, renderer, (data[0], data[1]))
    plot.enableAutoRange()  # an axis without typed ends goes on following the data
    if across is not None:
        box.setXRange(*across, padding=0)
    if up is not None:
        box.setYRange(*up, padding=0)
