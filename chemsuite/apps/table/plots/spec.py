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
"""What a plot draws (:class:`PlotSpec`) and what is under the mouse (:class:`Hover`)."""

from __future__ import annotations

from dataclasses import dataclass

from chemsuite.apps.table.plotdata.axis_range import PLAIN, AxisLook
from chemsuite.apps.table.plotdata.ink import RGB
from chemsuite.apps.table.plotdata.parallel import Brush
from chemsuite.apps.table.plotdata.references import Reference
from chemsuite.apps.table.plotdata.style import DEFAULT_MAP

Range = tuple[float | None, float | None]
DOSE = "dose"  # the Dose-Response kind (``dose.DoseRenderer``)
MATRIX = "matrix"  # the Scatter Matrix kind (``matrix.ScatterMatrix``)
MATRIX_COLUMNS = 8  # the most it draws
PIE = "pie"  # the Pie kind (``pie.PieRenderer``)
RANKING = "ranking"  # the Ranking Curves kind (``ranking.RankingRenderer``)
DISTRIBUTION = "distribution"  # the Distribution kind (``distribution.DistributionRenderer``)
WATERFALL = "waterfall"  # the Waterfall kind (``waterfall.WaterfallRenderer``)
PARALLEL = "parallel"  # the Parallel Coordinates kind (``parallel.ParallelRenderer``)
PARALLEL_COLUMNS = 20
HEATMAP = "heatmap"  # the Heatmap kind (``heatmap.HeatmapRenderer``)
OBSPRED = "obspred"  # Observed vs Predicted (``obspred.ObsPredRenderer``)
#: the kinds that draw a list of number columns, and have no X or Y column
COLUMN_KINDS = ("radar", HEATMAP, MATRIX, PARALLEL, RANKING)

#: the kinds whose X and Y axes can be drawn on a log scale (a histogram's X only for numbers)
LOG_AXES: dict[str, tuple[bool, bool]] = {
    "scatter": (True, True),
    "line": (True, True),
    "density": (True, True),
    "histogram": (True, False),
    "box": (False, True),
}

#: the kinds whose X and Y axes the user can set, and whether each holds numbers (a histogram's X
#: only for a number column); an axis of names can only be turned round
SET_AXES: dict[str, tuple[bool, bool]] = {
    "scatter": (True, True),
    "line": (True, True),
    "density": (True, True),
    "histogram": (True, True),
    "bar": (False, True),
    "box": (False, True),
    WATERFALL: (False, True),  # X is the rank, which the user does not set
    DISTRIBUTION: (True, True),
    DOSE: (True, True),
}

#: the kinds that can be split into a pane per value of a column (besides the MedChem kinds)
SPLIT_KINDS = (
    "scatter", "line", "histogram", "bar", "box", "density", "radar", WATERFALL, DISTRIBUTION,
    PIE, DOSE, OBSPRED,
)  # fmt: skip
#: the split kinds whose panes always share Y: no axes, or one y = x line
SHARED_Y = ("radar", PIE, OBSPRED)
MAX_PANES = 24
#: the kinds whose points can take a shape by a column (besides the MedChem kinds)
SHAPED = ("scatter", "line", OBSPRED)
#: the kinds that can sum up replicates with error bars
BARRED = ("scatter", "line")
#: and those that can draw several Y columns, on two axes
SEVERAL_Y = ("scatter", "line")
PANES = 12


@dataclass(frozen=True)
class PlotSpec:
    kind: str = "scatter"  # a key of controls.KINDS (a MedChem kind: a key of GUIDES)
    plot_title: str = ""  # drawn above the plot (and saved with an exported picture)
    x_label: str = ""  # axis titles ("": the column's name)
    y_label: str = ""
    right_label: str = ""  # the right Y axis's
    z_label: str = ""
    x: str | None = None
    y: str | None = None
    more_y: tuple[str, ...] = ()  # scatter, line: further columns on the left axis
    right_y: tuple[str, ...] = ()  # and on a second Y axis, at the right
    log_x: bool = False  # X drawn on a log10 scale (a key of LOG_AXES only)
    log_y: bool = False
    x_axis: AxisLook = PLAIN  # a SET_AXES kind: the range, direction and numbers chosen
    y_axis: AxisLook = PLAIN
    right_axis: AxisLook = PLAIN  # its direction is the left one's
    references: tuple[Reference, ...] = ()  # lines and bands marked on its axes
    color: str | None = None
    size: str | None = None
    shape: str | None = None  # a text column: a marker shape per value (a SHAPED kind)
    label_column: str | None = None  # a column naming the points (a SHAPED kind)
    labels_selected: bool = False  # only those of the selected rows
    error_bars: str | None = None  # scatter, line: a key of plotdata.replicates.ERROR_BARS
    error_column: str | None = None  # error bars "column": each row's own ± value
    replicates: str | None = None  # scatter error bars: rows sharing a value here (None: X)
    hole: int = 0  # pie: the hole in its middle, as a percentage of the radius (0: a pie)
    density_style: str = "cells"  # density: a key of plotdata.contours.STYLES
    bins: int | None = None  # None: automatic
    fit: bool = False  # scatter: least-squares curve(s)
    fit_model: str = "polynomial"  # scatter fit: a key of statistics.columns.CURVE_MODELS
    fit_degree: int = 1  # scatter fit, polynomial: 1 is a straight line
    fit_band: bool = False  # scatter fit: its 95% confidence band
    curve: str | None = None  # histogram: "normal" or "lognormal" density overlay
    aggregate: str = "mean"  # bar: a key of AGGREGATES
    errors: bool = False  # bar: standard deviation whiskers (with "mean")
    stack: str = "grouped"  # bar, split by Color: a key of plotdata.colored_bars.STACKS
    ranking: str = "roc"  # ranking curves: a key of plotdata.ranking.CURVES
    actives: str | None = None  # ranking curves: the column saying which compounds are active
    active_value: str = ""  # a text column's value that means active
    active_test: str = "at_least"  # a number column: a key of plotdata.ranking.TESTS
    active_cutoff: float = 0.0  # and the value it is tested against
    best_scores: str = "high"  # which end of a score is the good one (plotdata.ranking.BEST)
    view: str = "cumulative"  # distribution: a key of plotdata.distribution.VIEWS
    reference: str = "normal"  # distribution, Q-Q: a key of plotdata.distribution.REFERENCES
    order: str = "high"  # waterfall: a key of plotdata.waterfall.ORDERS
    baseline: float = 0.0  # waterfall: the value its bars stand on
    columns: tuple[str, ...] = ()  # radar, parallel: the axes; heatmap, matrix: the columns
    heat_cluster: str = "none"  # heatmap: a key of plotdata.heatmap.CLUSTERS
    heat_scaling: str = "none"  # heatmap: a key of plotdata.heatmap.SCALINGS
    heat_linkage: str = "average"  # heatmap: a key of plotdata.heatmap.LINKAGES
    row_labels: str | None = None  # heatmap: a text column naming the rows
    box_shape: str = "box"  # box: a key of box.SHAPES
    box_points: str = "strip"  # box: a key of box.POINTS
    correlation: str = "pearson"  # matrix: a key of statistics.columns.CORRELATION_METHODS
    brushes: tuple[Brush, ...] = ()  # parallel: the ranges brushed on its axes
    agreement: str = "predicted"  # obspred: a key of statistics.agreement.AGREEMENT_VIEWS
    bands: bool = True  # observed vs predicted: shade ±0.5 and ±1 about y = x
    z: str | None = None  # 3D: the third axis (the landscape's height)
    drop: bool = False  # 3D scatter: lines from each point down to the floor
    cmap: str = DEFAULT_MAP  # number colors: a key of COLOR_MAPS
    reverse: bool = False  # the color map runs high to low
    color_range: Range = (None, None)  # number colors span this (None: the data's own end)
    size_range: Range = (None, None)  # sizes span these values (None: the data's own end)
    point_sizes: tuple[float, float] = (4.0, 18.0)  # smallest and largest marker, in pixels
    background: RGB | None = None  # behind the plot (None: the theme's; white when saved)
    legend: bool = True  # 2D: what the colors and sizes mean, in the plot's corner
    structure: str | None = None  # constellation: the structure column
    summary: str = "mean"  # constellation: a key of SUMMARIES, over each core's compounds
    layout: str = "tsne"  # constellation: a key of MAPS
    min_compounds: int = 2  # constellation: cores shared by fewer are left out
    core_percent: int = 67  # constellation: a core keeps at least this % of the heavy atoms
    labels: bool = True  # constellation: name each analog series
    neighbors: int = 10  # TMAP: the nearest neighbors each compound is joined to
    fingerprint: str = "ecfp4"  # TMAP: a key of graph.FINGERPRINTS
    edges: str = "similarity"  # network: a key of graph.EDGES
    threshold: float = 0.65  # network: the Tanimoto similarity an edge needs
    network_neighbors: int = 3  # network, "nearest" edges: the neighbors each compound joins
    network_fingerprint: str = "morgan2"  # network: a listed key of fingerprints.KINDS
    edge_groups: str | None = None  # network: edges only within a value of this column
    edge_color: str = "plain"  # network: a key of graph.EDGE_COLORS
    singletons: bool = True  # network: draw compounds with no edge
    gtm_map: str | None = None  # GTM: the map's asset id (None: the newest)
    split: str | None = None  # a text column: a pane per value (a SPLIT_KINDS kind)
    split_panes: int = PANES  # the values that get a pane of their own
    free_y: bool = False  # split: each pane has a Y range of its own
    gtm_value: str | None = None  # GTM: the landscape's column (None: density)

    @property
    def ys(self) -> tuple[str, ...]:
        """Every Y column drawn, those of the left axis first."""
        return (*((self.y,) if self.y else ()), *self.more_y, *self.right_y)

    @property
    def several(self) -> bool:
        return bool(self.more_y or self.right_y)


@dataclass(frozen=True)
class Hover:
    """What is under the mouse: one row (``oid``) or a group of rows (a histogram bar)."""

    oid: int | None
    title: str
    lines: tuple[str, ...]
    smiles: str | None = None  # a structure to draw on the card (a constellation's core)
