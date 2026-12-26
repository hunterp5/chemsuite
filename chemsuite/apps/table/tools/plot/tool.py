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
"""Registration of the plot tools."""

from __future__ import annotations

from typing import TYPE_CHECKING

from chemsuite.apps.table.document.tool_api import Tool, ToolContext
from chemsuite.apps.table.doseresponse.columns import NEEDS_POINTS, points_column
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.data import number_columns
from chemsuite.ui.shell.jobs import QUICK, Job

if TYPE_CHECKING:
    from chemsuite.apps.table.plots.panel import PlotPanel

#: rows of structures whose cores are worth the worker processes
CORES_POOL_MIN_ROWS = 500


class _Docking:
    """Docks a plot that is still calculating once its data is found, so it never shows
    blank first. The plot is dropped if its calculation ends without drawing it: canceled,
    failed, or its result dropped because the document was closed meanwhile."""

    def __init__(self, ctx: ToolContext) -> None:
        self.ctx = ctx
        self.panel: PlotPanel | None = None  # set while the plot waits to be docked
        self.latest: Job | None = None

    def run(self, label, work, on_done) -> Job:
        # finding cores ahead: never holds up closing
        job = self.ctx.run(label, work, on_done, lane=QUICK, background=True)
        self.latest = job
        job.done.connect(lambda: self._ended(job))  # after its result has been drawn
        return job

    def hold(self, panel: PlotPanel) -> None:
        self.panel = panel
        panel.found.connect(self._found)

    def _found(self) -> None:
        panel = self.panel
        if panel is not None and not panel.waiting():
            self.panel = None
            self.ctx.add_panel(panel, panel.title())

    def _ended(self, job: Job) -> None:
        panel = self.panel
        if panel is not None and job is self.latest:  # an older request's end is unheard
            self.panel = None
            panel.close_panel()
            panel.deleteLater()


def _open(ctx: ToolContext, kind: str, state: dict | None = None):
    from chemsuite.apps.table.plots.panel import PlotPanel

    def image(oid: int, size):
        column = ctx.default_structure_column()
        return ctx.structure_image(column, oid, size, fit=True) if column else None

    docking = _Docking(ctx)
    run = docking.run

    panel = PlotPanel(
        ctx.table,
        ctx.selection,
        image,
        kind=kind,
        run=run,
        workers=lambda rows: ctx.workers_for(rows, CORES_POOL_MIN_ROWS),
        current=ctx.current_oid,
        watch_current=ctx.watch_current,
    )
    panel.tool_id = "scatter"  # any plot tool restores any plot kind
    if state:
        panel.set_state(state)
    if state is None and panel.waiting():  # a reopened document keeps its layout at once
        docking.hold(panel)
    else:
        ctx.add_panel(panel, panel.title())
    return panel


def _needs_points(table: Table) -> str:
    return NEEDS_POINTS if points_column(table.column_names) is None else ""


def _needs_number(table: Table) -> str:
    return "" if number_columns(table) else "Needs a number column"


def _needs_numbers(table: Table) -> str:
    return "" if len(number_columns(table)) >= 2 else "Needs at least two number columns"


def _restore(ctx: ToolContext, state: dict):
    return _open(ctx, str(state.get("kind", "scatter")), state)


def _restore_3d(ctx: ToolContext, state: dict):
    """Documents saved while 3D Scatter was a panel of its own."""
    return _open(ctx, "scatter3d", {"kind": "scatter3d", **state})


TOOLS = [
    Tool(
        id="scatter",
        title="Scatter",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "scatter"),
        restore=_restore,
        shortcut="Ctrl+Shift+P",
        tip="Plot one number column against another; select points to select rows.",
    ),
    Tool(
        id="line",
        title="Line",
        menu=("Plot",),
        separator_after=True,
        open=lambda ctx: _open(ctx, "line"),
        tip="Points joined in X order, one line per category (e.g. a time course per series).",
    ),
    Tool(
        id="bar",
        title="Bar Chart",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "bar"),
        tip="The mean, median, sum or count of a column per group, with error bars.",
    ),
    Tool(
        id="histogram",
        title="Histogram",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "histogram"),
        tip="Count rows per value range (numbers) or per value (text).",
    ),
    Tool(
        id="box",
        title="Box Plot",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "box"),
        tip="Compare the spread of a number column across groups (e.g. pIC50 by series).",
    ),
    Tool(
        id="waterfall",
        title="Waterfall",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "waterfall"),
        needs=_needs_number,
        tip="A bar per compound, ranked by a column: where the actives stop and the series "
        "fall away.",
    ),
    Tool(
        id="distribution",
        title="Distribution",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "distribution"),
        needs=_needs_number,
        tip="A column's cumulative curve, with no bins to choose, or its values against a "
        "Normal or Log-normal distribution (Q-Q).",
    ),
    Tool(
        id="density",
        title="Density",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "density"),
        tip="Where tens of thousands of points crowd together: a 2D histogram of X and Y.",
    ),
    Tool(
        id="matrix",
        title="Scatter Matrix",
        menu=("Plot",),
        separator_after=True,
        open=lambda ctx: _open(ctx, "matrix"),
        needs=_needs_numbers,
        tip="Several number columns against each other, with their histograms and correlations.",
    ),
    Tool(
        id="pie",
        title="Pie",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "pie"),
        tip="The share each value of a column takes, as slices of a pie or a donut.",
    ),
    Tool(
        id="radar",
        title="Radar",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "radar"),
        tip="Several properties at once on spokes: the selected compounds against the mean.",
    ),
    Tool(
        id="parallel",
        title="Parallel Coordinates",
        menu=("Plot",),
        separator_after=True,
        open=lambda ctx: _open(ctx, "parallel"),
        needs=_needs_numbers,
        tip="A line per compound across an axis per property; drag along the axes to select the "
        "compounds within every range.",
    ),
    Tool(
        id="dose",
        title="Dose-Response",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "dose"),
        needs=_needs_points,
        tip="The selected compounds' concentration–response points and fitted curves, from "
        "the table Fit Curves writes.",
    ),
    Tool(
        id="ranking",
        title="Ranking Curves",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "ranking"),
        needs=_needs_number,
        tip="How well a score ranks the actives first: ROC, precision-recall or enrichment, "
        "one curve per score column, with ROC-AUC, EF1% and BEDROC.",
    ),
    Tool(
        id="heatmap",
        title="Heatmap",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "heatmap"),
        needs=_needs_numbers,
        tip="Compounds × number columns (an assay panel, a selectivity profile) as colored "
        "cells, optionally clustered with the trees beside them.",
    ),
    Tool(
        id="obspred",
        title="Observed vs Predicted",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "obspred"),
        needs=_needs_numbers,
        tip="A model's predictions against the measured values, their residuals, or two "
        "columns as a Bland-Altman plot; with R², RMSE and the applicability domain.",
    ),
    Tool(
        id="scatter3d",
        title="3D Scatter",
        menu=("Plot",),
        open=lambda ctx: _open(ctx, "scatter3d"),
        restore=_restore_3d,
        tip="Three number columns in a cube you can turn, colored and sized by others.",
    ),
    Tool(
        id="landscape",
        title="3D Landscape",
        menu=("Plot",),
        separator_after=True,
        open=lambda ctx: _open(ctx, "landscape"),
        tip="An activity landscape: a surface of one column (pIC50) over two others, such as "
        "a chemical-space map. Peaks next to valleys are activity cliffs.",
    ),
    Tool(
        id="constellation",
        title="Constellation Plot",
        menu=("Plot", "Chemical Space"),
        open=lambda ctx: _open(ctx, "constellation"),
        needs_structures=True,
        tip="The cores analog series share, placed in chemical space: sized by their "
        "compounds, colored by activity (Naveja and Medina-Franco, 2019).",
    ),
    Tool(
        id="tmap",
        title="TMAP",
        menu=("Plot", "Chemical Space"),
        open=lambda ctx: _open(ctx, "tmap"),
        needs_structures=True,
        tip="A tree of nearest neighbors: every compound a point on the branches beside its "
        "closest relatives, for sets of up to hundreds of thousands (Probst and Reymond, 2020).",
    ),
    Tool(
        id="network",
        title="Chemical Space Network",
        menu=("Plot", "Chemical Space"),
        open=lambda ctx: _open(ctx, "network"),
        needs_structures=True,
        tip="Compounds joined to those they resemble (or form a matched pair with), clusters "
        "laid out by force: for hundreds to a few thousand compounds (Maggiora and Bajorath, "
        "2014).",
    ),
    Tool(
        id="gtm",
        title="GTM Landscape",
        menu=(),  # the Generative Topographic Map tool opens it; any plot restores it
        open=lambda ctx: _open(ctx, "gtm"),
        tip="A trained Generative Topographic Map: a column's landscape over the map, with "
        "each compound at its place on it.",
    ),
]
