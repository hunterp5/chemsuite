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
"""Plots inside the Statistics tabs: the app's own plot, drawing the panel's rows."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import asdict

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QSplitter, QWidget

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.plots.panel import PlotPanel
from chemsuite.ui.shell.metrics import splitter as make_splitter

#: the plot's share of a tab's height when it first shows
PLOT_SHARE = 0.55


def embedded_plot(ctx: ToolContext, rows: Callable[[], np.ndarray], kind: str) -> PlotPanel:
    """A plot of *rows* with hover cards showing each row's structure. It lives inside a tab,
    so it is neither docked nor saved as a panel of its own."""

    def image(oid: int, size):
        column = ctx.default_structure_column()
        return ctx.structure_image(column, oid, size, fit=True) if column else None

    return PlotPanel(ctx.table, ctx.selection, image, kind=kind, rows=rows)


def show_spec(plot: PlotPanel, **values: object) -> None:
    """Draw *values* (PlotSpec fields), or redraw when they are already what it shows: the
    rows or their values may have changed."""
    shown = asdict(plot.spec())
    if any(shown[key] != value for key, value in values.items()):
        plot.set_spec(**values)
    else:
        plot.rebuild()


def split(results: QWidget, plot: QWidget) -> QSplitter:
    """*results* above *plot*, the divider between them dragged to share the height."""
    splitter = make_splitter(Qt.Orientation.Vertical)
    splitter.setChildrenCollapsible(False)
    splitter.addWidget(results)
    splitter.addWidget(plot)
    splitter.setStretchFactor(0, round(100 * (1 - PLOT_SHARE)))
    splitter.setStretchFactor(1, round(100 * PLOT_SHARE))
    return splitter
