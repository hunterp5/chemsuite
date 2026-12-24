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
"""A pyqtgraph plot's ground and axes in the colors of its widget's theme."""

from __future__ import annotations

from collections.abc import Callable, Iterable
from typing import Any

import pyqtgraph as pg
from PySide6.QtWidgets import QWidget

from chemsuite.apps.table.plotdata.ink import RGB, Ink, draw_on, follow, paper


def follow_theme(widget: QWidget) -> Ink:
    """The colors for *widget*'s theme, now the ones to draw with."""
    base = widget.palette().base().color()
    return follow((base.red(), base.green(), base.blue()))


def plot_ink(widget: QWidget, background: RGB | None) -> Ink:
    """The colors for a plot on *background* (None: *widget*'s theme), now the ones to draw
    with."""
    return follow_theme(widget) if background is None else draw_on(background)


def paint_axes(plot_widget: pg.PlotWidget, axes: Iterable[Any], ink: Ink) -> None:
    """Color the ground and *axes* (the plot's own, or a color bar's)."""
    plot_widget.setBackground(ink.ground)
    for axis in axes:
        axis.setPen(pg.mkPen(ink.text))
        axis.setTextPen(pg.mkPen(ink.text))


def saved_on_paper(widget: QWidget, redraw: Callable[[], object], save: Callable[[], None]) -> None:
    """*save* the figure on white: in a dark theme it is redrawn for that, and back after."""
    if not follow_theme(widget).dark:
        save()
        return
    try:
        with paper():
            redraw()
            save()
    finally:
        redraw()
