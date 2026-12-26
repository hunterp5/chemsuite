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
"""The settings of the Constellation, Heatmap and GTM Landscape kinds, made for
:class:`~.controls.PlotControls`."""

from __future__ import annotations

from dataclasses import dataclass

from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QSpinBox

from chemsuite.apps.table.plotdata.colored_bars import STACKS
from chemsuite.apps.table.plotdata.contours import STYLES
from chemsuite.apps.table.plotdata.distribution import REFERENCES, VIEWS
from chemsuite.apps.table.plotdata.heatmap import CLUSTERS, LINKAGES, SCALINGS
from chemsuite.apps.table.plotdata.waterfall import ORDERS
from chemsuite.apps.table.sar.constellation import MAPS, SUMMARIES
from chemsuite.apps.table.statistics.agreement import AGREEMENT_VIEWS
from chemsuite.apps.table.statistics.columns import CORRELATION_METHODS
from chemsuite.ui.widgets.flow_layout import compact

from .box import POINTS, SHAPES
from .heatmap import MAX_ROW_LABELS


@dataclass(frozen=True)
class ConstellationControls:
    structure: QComboBox
    core_summary: QComboBox
    layout: QComboBox
    min_compounds: QSpinBox
    core_percent: QSpinBox
    series_labels: QCheckBox


def make_constellation_controls() -> ConstellationControls:
    structure = QComboBox()
    structure.setToolTip("The structures whose cores are found")
    core_summary = QComboBox()
    for key, title in SUMMARIES.items():
        core_summary.addItem(title, key)
    core_summary.setToolTip(
        "How each core sums up its compounds' Color values (Mean of a 0/1 column: the "
        "share of actives)"
    )
    layout = QComboBox()
    for key, title in MAPS.items():
        layout.addItem(title, key)
    layout.setToolTip(
        "How the cores are placed, by their Morgan fingerprints (under five cores: PCA)"
    )
    min_compounds = QSpinBox()
    min_compounds.setRange(2, 10_000)
    min_compounds.setToolTip("Cores shared by fewer compounds are left out")
    core_percent = QSpinBox()
    core_percent.setRange(10, 100)
    core_percent.setValue(67)
    core_percent.setSuffix(" %")
    core_percent.setToolTip(
        "The share of a compound's heavy atoms a core must keep (two thirds in the paper)"
    )
    series_labels = QCheckBox("Series labels")
    series_labels.setChecked(True)
    series_labels.setToolTip("Number each analog series beside its largest core")
    compact(structure, core_summary, layout, chars=16)
    return ConstellationControls(
        structure, core_summary, layout, min_compounds, core_percent, series_labels
    )


@dataclass(frozen=True)
class HeatControls:
    heat_cluster: QComboBox
    heat_linkage: QComboBox
    heat_scaling: QComboBox
    row_labels: QComboBox


def make_heat_controls() -> HeatControls:
    heat_cluster, heat_linkage = QComboBox(), QComboBox()
    heat_scaling, row_labels = QComboBox(), QComboBox()
    for combo, choices in (
        (heat_cluster, CLUSTERS),
        (heat_linkage, LINKAGES),
        (heat_scaling, SCALINGS),
    ):
        for key, title in choices.items():
            combo.addItem(title, key)
    heat_cluster.setToolTip(
        "Order the rows, the columns or both by hierarchical clustering (Euclidean "
        "distance), with the tree drawn beside them; blank cells take the column's mean "
        "for clustering only"
    )
    heat_linkage.setToolTip(
        "How the distance between two clusters is measured: Average (UPGMA), Complete "
        "(farthest members) or Ward (least growth in variance)"
    )
    heat_scaling.setToolTip(
        "Put each column on its own scale before it is colored: None keeps the values "
        "(columns in the same units, such as pIC50s); Z-score, Min-max or Robust compare "
        "columns in different units"
    )
    row_labels.setToolTip(f"The column naming the rows (up to {MAX_ROW_LABELS} rows)")
    return HeatControls(heat_cluster, heat_linkage, heat_scaling, row_labels)


@dataclass(frozen=True)
class BoxControls:
    box_shape: QComboBox
    box_points: QComboBox


def make_box_controls() -> BoxControls:
    box_shape, box_points = QComboBox(), QComboBox()
    for combo, choices in ((box_shape, SHAPES), (box_points, POINTS)):
        for key, title in choices.items():
            combo.addItem(title, key)
    box_shape.setToolTip(
        "Box: the median and quartiles, with whiskers to the furthest values within 1.5 times the "
        "box's height. Violin: how the values are spread, widest where most of them are (groups of "
        "five values or more)"
    )
    box_points.setToolTip(
        "A point for each row. Swarm sets them side by side where they would overlap; Strip "
        "scatters them. With None, click a box or violin to select its rows"
    )
    return BoxControls(box_shape, box_points)


def make_bar_stack() -> QComboBox:
    """How a bar chart's bars stand when a column splits them."""
    combo = QComboBox()
    for key, title in STACKS.items():
        combo.addItem(title, key)
    combo.setToolTip(
        "How the bars of a group stand when a column splits them: side by side, stacked, or "
        "stacked to the same height so the shares compare (Count and Sum only)"
    )
    return combo


@dataclass(frozen=True)
class WaterfallControls:
    order: QComboBox
    baseline: QDoubleSpinBox


def make_waterfall_controls() -> WaterfallControls:
    order = QComboBox()
    for key, title in ORDERS.items():
        order.addItem(title, key)
    order.setToolTip("Which end the bars start at; rows of equal value keep the table's order")
    baseline = QDoubleSpinBox()
    baseline.setRange(-1e9, 1e9)
    baseline.setDecimals(3)
    baseline.setToolTip("The value the bars stand on, for differences about a reference")
    compact(order, chars=16)
    return WaterfallControls(order, baseline)


@dataclass(frozen=True)
class DistributionControls:
    view: QComboBox
    reference: QComboBox


def make_distribution_controls() -> DistributionControls:
    view, reference = QComboBox(), QComboBox()
    for combo, choices in ((view, VIEWS), (reference, REFERENCES)):
        for key, title in choices.items():
            combo.addItem(title, key)
    view.setToolTip(
        "Cumulative: the share of compounds at or below each value, with no bins to choose. "
        "Q-Q: each value against the one the distribution would give at its place, so a straight "
        "line means the column follows it"
    )
    reference.setToolTip(
        "The distribution the values are compared against; the line runs through both quartiles"
    )
    compact(view, reference, chars=16)
    return DistributionControls(view, reference)


def make_density_style() -> QComboBox:
    """What a Density plot draws: its cells, a smooth surface, contours, or both."""
    combo = QComboBox()
    for key, title in STYLES.items():
        combo.addItem(title, key)
    combo.setToolTip(
        "Cells: each grid cell shaded by how many points are in it. Smooth: the counts spread by "
        "a Gaussian. Contours: lines enclosing 10, 25, 50, 75 and 90% of the compounds, the "
        "tightest drawn strongest"
    )
    compact(combo, chars=16)
    return combo


def make_agreement() -> QComboBox:
    """What an Observed vs Predicted plot draws: the predictions, their residuals, or the
    difference against the mean of the two (Bland-Altman)."""
    combo = QComboBox()
    for key, title in AGREEMENT_VIEWS.items():
        combo.addItem(title, key)
    combo.setToolTip(
        "Predicted: the predictions against the measured values, over y = x. Residuals: the error "
        "against the prediction, which shows where a model is biased. Bland-Altman: the difference "
        "against the mean of the two, with the bias and the limits 95% of differences fall in, "
        "which also compares two assays"
    )
    compact(combo, chars=16)
    return combo


def make_correlation() -> QComboBox:
    combo = QComboBox()
    for key, title in CORRELATION_METHODS.items():
        combo.addItem(title, key)
    combo.setToolTip(
        "The correlation written above the diagonal. Pearson: how close to a straight line; "
        "Spearman: how steadily one rises with the other"
    )
    return combo


@dataclass(frozen=True)
class GtmControls:
    gtm_map: QComboBox
    gtm_value: QComboBox


def make_gtm_controls() -> GtmControls:
    gtm_map = QComboBox()
    gtm_map.setToolTip("The trained map to draw (Generative Topographic Map)")
    gtm_value = QComboBox()
    gtm_value.setToolTip(
        "What colors the map: where compounds sit (Density), the responsibility-weighted "
        "mean of a number column, or the dominant value of a text column"
    )
    compact(gtm_map, gtm_value, chars=16)
    return GtmControls(gtm_map, gtm_value)
