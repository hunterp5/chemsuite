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
"""What each kind of plot offers in its settings: the kinds, the columns each control lists and
the rows of the form each kind shows (:class:`~.controls.PlotControls` holds the controls)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtWidgets import QComboBox, QWidget

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER, STRUCTURE, TEXT
from chemsuite.apps.table.plotdata.colored_bars import STACKABLE
from chemsuite.apps.table.plotdata.data import colorable_columns, number_columns

from .graph import GRAPH_KINDS, NETWORK, TMAP
from .gtm import DENSITY, GTM
from .ranking_controls import SCORES_TIP
from .references_dialog import can_reference
from .series_controls import can_shape
from .spec import (
    COLUMN_KINDS,
    DISTRIBUTION,
    DOSE,
    HEATMAP,
    LOG_AXES,
    MATRIX,
    MATRIX_COLUMNS,
    OBSPRED,
    PARALLEL,
    PARALLEL_COLUMNS,
    PIE,
    RANKING,
    SET_AXES,
    WATERFALL,
)

if TYPE_CHECKING:
    from .controls import PlotControls

NONE = "(none)"
KINDS = {
    "scatter": "Scatter",
    "line": "Line",
    "histogram": "Histogram",
    "bar": "Bar Chart",
    "box": "Box Plot",
    WATERFALL: "Waterfall",
    DISTRIBUTION: "Distribution",
    PIE: "Pie",
    RANKING: "Ranking Curves",
    "density": "Density",
    MATRIX: "Scatter Matrix",
    "radar": "Radar",
    PARALLEL: "Parallel Coordinates",
    DOSE: "Dose-Response",
    HEATMAP: "Heatmap",
    OBSPRED: "Observed vs Predicted",
    **{key: guide.title for key, guide in GUIDES.items()},
    "constellation": "Constellation",
    "tmap": "TMAP",
    "network": "Chemical Space Network",
    GTM: "GTM Landscape",
    "scatter3d": "3D Scatter",
    "landscape": "3D Landscape",
}
#: drawn by ``scene3d`` on the GPU, imported only when one is first shown
KINDS_3D = ("scatter3d", "landscape")
#: scatter plots with fixed axes and their regions or lines behind the points
MEDCHEM = tuple(GUIDES)
#: kinds plotting one number column against another
XY_KINDS = ("scatter", "line", "density", OBSPRED, *KINDS_3D)
CONSTELLATION = "constellation"
#: kinds coloring their points by a column
COLORED = ("scatter", *MEDCHEM, "line", "scatter3d", *GRAPH_KINDS, GTM, OBSPRED, MATRIX, PARALLEL)
#: kinds colored by a text column alone (their colors are groups, never a scale)
TEXT_COLORED = ("bar", WATERFALL, DISTRIBUTION)
#: kinds sizing their points by a column
SIZED = ("scatter", *MEDCHEM, "scatter3d", *GRAPH_KINDS, GTM, OBSPRED)
#: kinds drawn from a structure column
STRUCTURED = (CONSTELLATION, *GRAPH_KINDS)
#: kinds always colored along a color map (counts, heights)
MAPPED = ("density", "landscape", GTM, HEATMAP)
#: the most columns a new heatmap starts with
HEATMAP_COLUMNS = 12
#: and a new scatter matrix
MATRIX_START = 5
#: and new parallel coordinates
PARALLEL_START = 6
#: what the kinds with a list of columns do with them
COLUMN_TIPS = {
    "radar": "The number columns drawn as spokes (at least three)",
    PARALLEL: f"The number columns drawn as axes (2 to {PARALLEL_COLUMNS}), left to right in the "
    "order ticked",
    HEATMAP: "The number columns drawn, left to right in the order ticked",
    MATRIX: f"The number columns drawn against each other (2 to {MATRIX_COLUMNS}), in the order "
    "ticked",
    RANKING: SCORES_TIP,
}
#: the row names a new heatmap picks, if the table has one of them
ROW_LABELS = ("ID", "Name", "Compound")


def chosen(combo: QComboBox) -> str | None:
    """The column picked in *combo* (None: nothing, or "(none)")."""
    text = combo.currentText()
    return text if text and text != NONE else None


def log_axes(controls: PlotControls, kind: str) -> tuple[bool, bool]:
    """Whether *kind*'s X and Y can be logarithmic now (a histogram's X: numbers only; a Q-Q
    plot's axes are the distribution's, never logs)."""
    log_x, log_y = LOG_AXES.get(kind, (False, False))
    if kind == DISTRIBUTION and controls.view.currentData() != "cumulative":
        return False, False
    return log_x and (kind != "histogram" or _is_number(controls, controls.x)), log_y


def fill_columns(controls: PlotControls, *, initial: bool = False) -> None:
    """The column lists (after the kind or the table's columns changed), and the rows."""
    table = controls.table
    numbers = number_columns(table)
    kind = controls.kind.currentData()
    texts = [n for n in table.column_names if table.kind(n) == TEXT]
    groupable = [n for n in table.column_names if table.kind(n) in (NUMBER, TEXT)]
    x_choices = {
        "scatter": numbers,
        "line": numbers,
        "density": numbers,
        "histogram": groupable,
        "bar": texts or groupable,  # the grouping column
        "box": [NONE, *texts],  # the grouping column (optional)
        PIE: texts or groupable,  # the column it is divided by
        WATERFALL: [],
        DISTRIBUTION: [],
        RANKING: [],
        "radar": [],
        DOSE: [],
        MATRIX: [],
        PARALLEL: [],
        HEATMAP: [],
        OBSPRED: numbers,
        "scatter3d": numbers,
        "landscape": numbers,
        CONSTELLATION: [],
        TMAP: [],
        NETWORK: [],
        GTM: [],
        **dict.fromkeys(MEDCHEM, numbers),  # X is fixed; LipE's Y is the activity
    }[kind]
    lists = {
        controls.x: x_choices,
        controls.y: [NONE, *numbers] if kind in ("bar", PIE) else numbers,
        controls.z: numbers,
        controls.color: _color_choices(table, kind, numbers, texts),
        controls.structure: [n for n in table.column_names if table.kind(n) == STRUCTURE],
        controls.size: [NONE, *numbers],
        controls.edge_groups: [NONE, *groupable],
        controls.gtm_value: [DENSITY, *colorable_columns(table)],
        controls.row_labels: [NONE, *texts],
        controls.split.column: [NONE, *texts],
        controls.series.shape: [NONE, *texts],
        controls.series.label: [NONE, *groupable],
        controls.series.error_column: [NONE, *numbers],
        controls.ranks.actives: [NONE, *groupable],
    }
    controls.series.fill_replicates(texts)
    controls.series.drop_gone()
    for combo, names in lists.items():
        current = combo.currentText()
        combo.blockSignals(True)
        combo.clear()
        combo.addItems(names)
        if current in names:
            combo.setCurrentText(current)
        elif initial and combo is controls.y and len(names) > 1:
            combo.setCurrentIndex(1)
        elif combo is controls.z:  # a column not already on X or Y
            taken = {controls.x.currentText(), controls.y.currentText()}
            spare = [n for n in names if n not in taken]
            if spare:
                combo.setCurrentText(spare[0])
        elif combo is controls.row_labels:  # a new heatmap, or its column is gone
            combo.setCurrentText(next((n for n in ROW_LABELS if n in names), NONE))
        elif combo is controls.y and kind == "bar" and current not in names:
            combo.setCurrentIndex(min(1, len(names) - 1))  # a number column, not a count
        combo.blockSignals(False)
    controls.fill_active_values()
    controls.fill_maps()
    axes = [a for a in controls.axes_button.names if a in numbers]
    if kind == HEATMAP and (initial or not axes):
        axes = numbers[:HEATMAP_COLUMNS]
    elif kind == MATRIX and (initial or len(axes) < 2):
        axes = numbers[:MATRIX_START]
    elif kind == PARALLEL and (initial or len(axes) < 2):
        axes = numbers[:PARALLEL_START]
    elif initial or (kind == "radar" and len(axes) < 3):
        axes = axes if len(axes) >= 3 else numbers[:6]
    controls.axes_button.set_names(axes)
    show_rows(controls)


def show_rows(controls: PlotControls) -> None:
    kind = controls.kind.currentData()
    shown = {
        "scatter": (controls.x, controls.y, controls.color, controls.size, controls.fit_row),
        "line": (controls.x, controls.y, controls.color),
        "density": (controls.x, controls.y, controls.density_style, controls.bins),
        "histogram": (controls.x, controls.bins, controls.curve),
        "bar": _bar_rows(controls),
        "box": (
            controls.x,
            controls.y,
            controls.boxes.box_shape,
            controls.boxes.box_points,
        ),
        WATERFALL: (controls.y, controls.color, controls.order, controls.baseline),
        DISTRIBUTION: _distribution_rows(controls),
        RANKING: _ranking_rows(controls),
        PIE: (controls.x, controls.y, controls.hole),
        "radar": (controls.axes_button,),
        DOSE: (),
        MATRIX: (controls.axes_button, controls.correlation, controls.color),
        PARALLEL: (controls.axes_button, controls.color),
        HEATMAP: _heat_rows(controls),
        OBSPRED: (
            controls.agreement,
            controls.x,
            controls.y,
            controls.color,
            controls.size,
            controls.bands,
        ),
        "scatter3d": (
            controls.x,
            controls.y,
            controls.z,
            controls.color,
            controls.size,
            controls.drop,
        ),
        "landscape": (controls.x, controls.y, controls.z, controls.bins),
        CONSTELLATION: (
            controls.structure,
            controls.color,
            controls.layout,
            controls.min_compounds,
            controls.core_percent,
            controls.series_labels,
            controls.size_range,
            controls.point_sizes,
        ),
        TMAP: (
            controls.structure,
            controls.neighbors,
            controls.fingerprint,
            controls.color,
            controls.size,
        ),
        NETWORK: controls.graph.network_rows(controls.structure, controls.color, controls.size),
        GTM: (controls.gtm_map, controls.gtm_value, controls.color, controls.size),
        **{key: _medchem_rows(controls, key) for key in MEDCHEM},
    }[kind]
    log_x, log_y = log_axes(controls, kind)
    if log_x and controls.log_x.isChecked():  # log bins: a Normal curve would be log-normal
        shown = tuple(widget for widget in shown if widget is not controls.curve)
    shown += (controls.log_row,) if log_x or log_y else ()
    shown += (controls.axes_look,) if kind in SET_AXES else ()
    controls.log_x.setVisible(log_x)
    controls.log_y.setVisible(log_y)
    several = controls.series.several(kind)
    if several:  # each Y column has its own color
        shown = tuple(widget for widget in shown if widget is not controls.color)
    controls.axes_look.offer(
        kind,
        x_numbers=kind != "histogram" or _is_number(controls, controls.x),
        right=several and bool(controls.series.right_y.names),
        logs=(controls.log_x.isChecked() or kind == DOSE, controls.log_y.isChecked()),
    )
    offered = controls.axes_look.offered
    marked = can_reference(kind, offered.numbers)
    controls.references.offer(marked, offered.logs)
    shown += (controls.references,) if marked else ()
    numbered = _is_number(controls, controls.color) and kind in (*COLORED, CONSTELLATION)
    numbered = numbered and not several
    sized = _is_number(controls, controls.size) and kind in SIZED
    shown += (controls.colors,) if numbered or kind in MAPPED else ()
    shown += (controls.color_range,) if numbered or kind == HEATMAP else ()
    shown += (controls.size_range, controls.point_sizes) if sized else ()
    shown += (controls.core_summary,) if numbered and kind == CONSTELLATION else ()
    if kind not in (*COLUMN_KINDS, *GRAPH_KINDS, GTM, *MEDCHEM):  # none, or fixed
        shown += (controls.x_label, controls.y_label)
    shown += (controls.right_label,) if several and controls.series.right_y.names else ()
    shown += (controls.z_label,) if kind in KINDS_3D else ()
    if kind == CONSTELLATION or (kind not in KINDS_3D and _has_legend(controls, kind)):
        shown += (controls.legend,)
    shown += controls.series.rows(kind)
    shown += controls.split.rows(kind, chosen(controls.split.column) is not None)
    for widget in controls.labels:
        controls.form.setRowVisible(widget, widget in shown)
    boxes = (
        controls.fit_row,
        controls.errors,
        controls.drop,
        controls.bands,
        controls.series_labels,
    )
    boxes += (controls.singletons, controls.split.free_y)
    for widget in (*boxes, controls.legend):
        controls.form.setRowVisible(widget, widget in shown)
    grouping = kind in ("box", "bar", PIE)
    controls.labels[controls.x].setText("Group by:" if grouping else "X:")
    y_title = "pActivity:" if kind in MEDCHEM else "Y:"
    values = kind in ("box", "bar", WATERFALL, DISTRIBUTION, PIE)
    controls.labels[controls.y].setText("Values:" if values else y_title)
    controls.labels[controls.z].setText("Height:" if kind == "landscape" else "Z:")
    picked = {"radar": "Axes:", RANKING: "Scores:"}.get(kind, "Columns:")
    controls.labels[controls.axes_button].setText(picked)
    controls.axes_button.setToolTip(COLUMN_TIPS.get(kind, COLUMN_TIPS["radar"]))
    controls.labels[controls.bins].setText("Grid:" if kind == "landscape" else "Bins:")
    controls.labels[controls.size_range].setText(
        "Compounds:" if kind == CONSTELLATION else "Size range:"
    )
    controls.bins.setToolTip(
        "Grid cells along each side (Auto picks from the number of points)"
        if kind == "landscape"
        else "Number of bins (Auto picks a width from the data)"
    )


def _color_choices(table: Table, kind: str, numbers: list[str], texts: list[str]) -> list[str]:
    """What may color *kind*'s points: a number column, a text column, or text alone."""
    if kind == CONSTELLATION:
        return [NONE, *numbers]
    if kind in TEXT_COLORED:
        return [NONE, *texts]
    return [NONE, *colorable_columns(table)]


def _bar_rows(controls: PlotControls) -> tuple[QWidget, ...]:
    """A bar chart's rows: Bars only once its bars are split and the summary may be stacked."""
    rows: tuple[QWidget, ...] = (controls.x, controls.y, controls.aggregate, controls.color)
    split = chosen(controls.color) is not None
    if split and controls.aggregate.currentData() in STACKABLE:
        rows += (controls.stack,)
    stacked = split and controls.stack.currentData() != "grouped"
    stacked = stacked and controls.aggregate.currentData() in STACKABLE
    return rows if stacked else (*rows, controls.errors)


def _ranking_rows(controls: PlotControls) -> tuple[QWidget, ...]:
    """A text column says which compounds are active by its value, a number column by a cutoff."""
    ranks = controls.ranks
    rows: tuple[QWidget, ...] = (ranks.ranking, controls.axes_button, ranks.actives)
    column = chosen(ranks.actives)
    if column and column in controls.table and controls.table.kind(column) == NUMBER:
        rows += (ranks.cutoff_row,)
    elif column:
        rows += (ranks.active_value,)
    return (*rows, ranks.best_scores)


def _distribution_rows(controls: PlotControls) -> tuple[QWidget, ...]:
    """Q-Q asks which distribution it is drawn against; a cumulative curve does not."""
    rows: tuple[QWidget, ...] = (controls.y, controls.view, controls.color)
    return (*rows, controls.reference) if controls.view.currentData() == "qq" else rows


def _heat_rows(controls: PlotControls) -> tuple[QWidget, ...]:
    clustered = controls.heat_cluster.currentData() != "none"
    rows: tuple[QWidget, ...] = (controls.axes_button, controls.heat_cluster)
    rows += (controls.heat_linkage,) if clustered else ()
    return rows + (controls.heat_scaling, controls.row_labels)


def _medchem_rows(controls: PlotControls, kind: str) -> tuple[QWidget, ...]:
    """A MedChem plot's axes are fixed; LipE's Y is the activity, which the user picks."""
    picked = (controls.y,) if not GUIDES[kind].y_column else ()
    return (*picked, controls.color, controls.size, controls.fit_row)


def _has_legend(controls: PlotControls, kind: str) -> bool:
    """Whether a 2D plot of *kind* is colored or sized by a column, so draws a legend."""
    colored = kind in (*COLORED, *TEXT_COLORED) and controls.color.currentText() in controls.table
    colored = colored or controls.series.several(kind)
    sized = kind in SIZED and _is_number(controls, controls.size)
    shaped = can_shape(kind) and chosen(controls.series.shape) is not None
    return colored or sized or shaped or kind in (DOSE, HEATMAP)


def _is_number(controls: PlotControls, combo: QComboBox) -> bool:
    name = combo.currentText()
    return name in controls.table and controls.table.kind(name) == NUMBER
