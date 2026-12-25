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
"""A plot's settings: the controls in its options popup, and the :class:`PlotSpec` they make.

:class:`PlotControls` fills the popup's form, shows only the rows the current kind and columns
use, and says when anything changed; the panel draws.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from PySide6.QtCore import QObject, QSize, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QSpinBox,
    QWidget,
)

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER, STRUCTURE, TEXT
from chemsuite.apps.table.plotdata.data import colorable_columns, number_columns
from chemsuite.apps.table.plotdata.heatmap import CLUSTERS, LINKAGES, SCALINGS
from chemsuite.apps.table.plotdata.stats import AGGREGATES, CURVES
from chemsuite.apps.table.plotdata.style import COLOR_MAPS, DEFAULT_MAP
from chemsuite.apps.table.sar.constellation import MAPS, SUMMARIES
from chemsuite.apps.table.statistics.agreement import default_columns
from chemsuite.ui.widgets.flow_layout import compact

from .background import BackgroundPicker
from .columns_picker import ColumnsPicker
from .fit_controls import FitControls
from .graph import GRAPH_KINDS, NETWORK, TMAP
from .graph_controls import make_graph_controls
from .gtm import DENSITY, GTM, gtm_maps
from .heatmap import MAX_ROW_LABELS
from .scale_controls import RangeEdit, gradient_icon, side_by_side
from .series_controls import can_shape, make_series_controls
from .spec import BARRED, DOSE, HEATMAP, LOG_AXES, OBSPRED, SHARED_Y, PlotSpec
from .split_controls import can_split, make_split_controls

NONE = "(none)"
KINDS = {
    "scatter": "Scatter",
    "line": "Line",
    "histogram": "Histogram",
    "bar": "Bar Chart",
    "box": "Box Plot",
    "density": "Density",
    "radar": "Radar",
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
COLORED = ("scatter", *MEDCHEM, "line", "scatter3d", *GRAPH_KINDS, GTM, OBSPRED)
#: kinds sizing their points by a column
SIZED = ("scatter", *MEDCHEM, "scatter3d", *GRAPH_KINDS, GTM, OBSPRED)
#: kinds drawn from a structure column
STRUCTURED = (CONSTELLATION, *GRAPH_KINDS)
#: kinds always colored along a color map (counts, heights)
MAPPED = ("density", "landscape", GTM, HEATMAP)
#: the most columns a new heatmap starts with
HEATMAP_COLUMNS = 12
#: the row names a new heatmap picks, if the table has one of them
ROW_LABELS = ("ID", "Name", "Compound")
POINT_SIZES = (4, 18)
#: every setting saved with the document, besides the camera, the pane's title and cards
STATE_KEYS = (
    "kind",
    "plot_title",
    "x_label",
    "y_label",
    "z_label",
    "right_label",
    "x",
    "y",
    "more_y",
    "right_y",
    "log_x",
    "log_y",
    "color",
    "size",
    "bins",
    "fit",
    "fit_model",
    "fit_degree",
    "curve",
    "aggregate",
    "errors",
    "columns",
    "z",
    "drop",
    "cmap",
    "reverse",
    "color_range",
    "size_range",
    "point_sizes",
    "background",
    "legend",
    "structure",
    "summary",
    "layout",
    "min_compounds",
    "core_percent",
    "labels",
    "neighbours",
    "fingerprint",
    "edges",
    "threshold",
    "edge_color",
    "singletons",
    "network_neighbors",
    "network_fingerprint",
    "edge_groups",
    "gtm_map",
    "gtm_value",
    "heat_cluster",
    "heat_scaling",
    "heat_linkage",
    "row_labels",
    "bands",
    "shape",
    "error_bars",
    "error_column",
    "replicates",
    "split",
    "split_panes",
    "free_y",
)


def chosen(combo: QComboBox) -> str | None:
    """The column picked in *combo* (None: nothing, or "(none)")."""
    text = combo.currentText()
    return text if text and text != NONE else None


class PlotControls(QObject):
    """The plot's controls, in the rows of *form*; :attr:`changed` when one changes."""

    changed = Signal()

    def __init__(
        self, table: Table, form: QFormLayout, kind: str, parent: QWidget | None = None
    ) -> None:
        super().__init__(parent)
        self.table = table
        self.form = form
        self.kind = QComboBox()
        for key, title in KINDS.items():
            if key in (MEDCHEM[0], KINDS_3D[0]):
                self.kind.insertSeparator(self.kind.count())
            self.kind.addItem(title, key)
        self.kind.setCurrentIndex(max(0, self.kind.findData(kind)))  # unknown kind: scatter
        self._make_titles()
        self.x = QComboBox()
        self.y = QComboBox()
        self.z = QComboBox()
        self.color = QComboBox()
        self.size = QComboBox()
        self.bins = QSpinBox()
        self.bins.setRange(0, 200)
        self.bins.setSpecialValueText("Auto")
        self.fits = FitControls(self)
        self.fit, self.fit_row = self.fits.fit, self.fits.row
        self.fit_model, self.fit_degree = self.fits.model, self.fits.degree
        self.series = make_series_controls(lambda: number_columns(self.table), self.y)
        self.curve = QComboBox()
        self.curve.addItem("None", None)
        for key, title in CURVES.items():
            self.curve.addItem(title, key)
        self.aggregate = QComboBox()
        for key, title in AGGREGATES.items():
            self.aggregate.addItem(title, key)
        self.aggregate.setToolTip("How each bar sums up its rows' values")
        self.errors = QCheckBox("Error bars")
        self.errors.setToolTip("± one standard deviation (with Mean)")
        self.drop = QCheckBox("Drop lines")
        self.drop.setToolTip("A line from each point down to the floor, so heights read easily")
        self.bands = QCheckBox("Bands")
        self.bands.setChecked(True)
        self.bands.setToolTip("Shade ±0.5 and ±1 about y = x (log units, for a pActivity)")
        self.log_x = QCheckBox("X axis")
        self.log_y = QCheckBox("Y axis")
        for box in (self.log_x, self.log_y):
            box.setToolTip("Draw this axis on a log scale (rows at or below zero are left out)")
        self.log_row = side_by_side(self.log_x, self.log_y)
        #: Radar's spokes (and, later, a heatmap's columns)
        self.axes_button = ColumnsPicker(lambda: number_columns(self.table))
        self.axes_button.setToolTip("The number columns drawn as spokes (at least three)")
        self.axes_button.changed.connect(self.changed)
        self._make_scale_controls()
        self._make_constellation_controls()
        self._make_graph_controls()
        self._make_gtm_controls()
        self._make_heat_controls()
        self.split = make_split_controls()
        compact(
            self.x,
            self.y,
            self.z,
            self.color,
            self.size,
            self.curve,
            self.aggregate,
            chars=16,
        )
        form.addRow("Plot:", self.kind)
        form.addRow("Title:", self.plot_title)
        self.labels: dict[QWidget, QLabel] = {}
        for title, widget in (
            ("Structure", self.structure),
            ("X", self.x),
            ("Y", self.y),
            ("More Y", self.series.more_y),
            ("Right Y", self.series.right_y),
            ("Z", self.z),
            ("Log scale", self.log_row),
            ("Color", self.color),
            ("Size", self.size),
            ("Shape", self.series.shape),
            ("Error bars", self.series.error_bars),
            ("± column", self.series.error_column),
            ("Replicates", self.series.replicates),
            ("Bins", self.bins),
            ("Curve", self.curve),
            ("Summary", self.aggregate),
            ("Axes", self.axes_button),
            ("Cluster", self.heat_cluster),
            ("Linkage", self.heat_linkage),
            ("Scaling", self.heat_scaling),
            ("Row labels", self.row_labels),
            ("Summary", self.core_summary),
            ("Map", self.layout),
            ("Min compounds", self.min_compounds),
            ("Core size", self.core_percent),
            ("Neighbors", self.neighbors),
            ("Fingerprint", self.fingerprint),
            ("Edges", self.edges),
            ("Neighbors", self.network_neighbors),
            ("Threshold", self.threshold),
            ("Fingerprint", self.network_fingerprint),
            ("Separate by", self.edge_groups),
            ("Edge color", self.edge_color),
            ("Map", self.gtm_map),
            ("Landscape", self.gtm_value),
            ("Colors", self.colors),
            ("Color range", self.color_range),
            ("Size range", self.size_range),
            ("Point size", self.point_sizes),
            ("Split by", self.split.column),
            ("Panes", self.split.panes),
            ("X title", self.x_label),
            ("Y title", self.y_label),
            ("Right Y title", self.right_label),
            ("Z title", self.z_label),
        ):
            label = QLabel(title + ":")
            self.labels[widget] = label
            form.addRow(label, widget)
        form.addRow("Background:", self.background)
        form.addRow("", self.split.free_y)
        form.addRow("", self.fit_row)
        form.addRow("", self.errors)
        form.addRow("", self.drop)
        form.addRow("", self.bands)
        form.addRow("", self.series_labels)
        form.addRow("", self.singletons)
        form.addRow("", self.legend)
        self.fill_columns(initial=True)
        self._fill_obspred()
        self.kind.currentIndexChanged.connect(self._kind_changed)
        for combo in (self.y, self.z, self.curve, self.aggregate, self.cmap):
            combo.currentIndexChanged.connect(self.changed)
        # a histogram's X decides whether it can be logarithmic; log X hides its Curve
        self.x.currentIndexChanged.connect(self._column_changed)
        self.log_x.toggled.connect(self._column_changed)
        self.log_y.toggled.connect(self.changed)
        for combo in (
            self.structure, self.core_summary, self.layout, self.edge_color, self.fingerprint,
            self.network_fingerprint, self.edge_groups,
        ):  # fmt: skip
            combo.currentIndexChanged.connect(self.changed)
        self.edges.currentIndexChanged.connect(self._column_changed)  # Threshold shows or hides
        for spin in (self.neighbors, self.threshold, self.network_neighbors):
            spin.valueChanged.connect(self.changed)
        self.singletons.toggled.connect(self.changed)
        for combo in (self.gtm_map, self.gtm_value, self.heat_linkage, self.heat_scaling):
            combo.currentIndexChanged.connect(self.changed)
        self.row_labels.currentIndexChanged.connect(self.changed)
        self.heat_cluster.currentIndexChanged.connect(self._column_changed)  # Linkage shows
        for combo in (self.color, self.size, *self.series.combos):
            combo.currentIndexChanged.connect(self._column_changed)
        for spin in (self.bins, self.small, self.large, self.min_compounds, self.core_percent):
            spin.valueChanged.connect(self.changed)
        for box in (
            self.errors,
            self.drop,
            self.bands,
            self.reverse,
            self.series_labels,
            self.legend,
        ):
            box.toggled.connect(self.changed)
        self.split.column.currentIndexChanged.connect(self._column_changed)  # its rows show
        self.split.panes.valueChanged.connect(self.changed)
        self.split.free_y.toggled.connect(self.changed)
        self.fits.changed.connect(self.changed)
        self.series.more_y.changed.connect(self._column_changed)  # Color hides
        self.series.right_y.changed.connect(self._column_changed)
        for edit in (self.color_range, self.size_range, self.background):
            edit.changed.connect(self.changed)

    def _make_titles(self) -> None:
        """The plot's title and its axis titles, typed by the user."""
        self.plot_title = QLineEdit()
        self.plot_title.setToolTip("A title drawn above the plot, saved with an exported picture")
        self.x_label, self.y_label, self.z_label = QLineEdit(), QLineEdit(), QLineEdit()
        for axis, line in (("X", self.x_label), ("Y", self.y_label), ("Z", self.z_label)):
            line.setPlaceholderText("Auto")
            line.setToolTip(f"The {axis} axis title; empty: the column's name")
        #: the typed texts, by their state keys
        self.texts = {"plot_title": self.plot_title, "x_label": self.x_label}
        self.texts["y_label"], self.texts["z_label"] = self.y_label, self.z_label
        self.right_label = QLineEdit()
        self.right_label.setPlaceholderText("Auto")
        self.right_label.setToolTip("The right Y axis title; empty: its columns' names")
        self.texts["right_label"] = self.right_label
        self._last_texts = dict.fromkeys(self.texts, "")
        for line in self.texts.values():
            line.editingFinished.connect(self._text_finished)

    def _make_heat_controls(self) -> None:
        self.heat_cluster, self.heat_linkage = QComboBox(), QComboBox()
        self.heat_scaling, self.row_labels = QComboBox(), QComboBox()
        for combo, choices in (
            (self.heat_cluster, CLUSTERS),
            (self.heat_linkage, LINKAGES),
            (self.heat_scaling, SCALINGS),
        ):
            for key, title in choices.items():
                combo.addItem(title, key)
        self.heat_cluster.setToolTip(
            "Order the rows, the columns or both by hierarchical clustering (Euclidean "
            "distance), with the tree drawn beside them; blank cells take the column's mean "
            "for clustering only"
        )
        self.heat_linkage.setToolTip(
            "How the distance between two clusters is measured: Average (UPGMA), Complete "
            "(farthest members) or Ward (least growth in variance)"
        )
        self.heat_scaling.setToolTip(
            "Put each column on its own scale before it is colored: None keeps the values "
            "(columns in the same units, such as pIC50s); Z-score, Min-max or Robust compare "
            "columns in different units"
        )
        self.row_labels.setToolTip(f"The column naming the rows (up to {MAX_ROW_LABELS} rows)")

    def _make_scale_controls(self) -> None:
        self.cmap = QComboBox()
        for key, (title, _anchors) in COLOR_MAPS.items():
            self.cmap.addItem(gradient_icon(key), title, key)
        self.cmap.setIconSize(QSize(48, 12))
        self.cmap.setCurrentIndex(self.cmap.findData(DEFAULT_MAP))
        self.cmap.setToolTip("The colors number values run through, low to high")
        self.reverse = QCheckBox("Reverse")
        self.reverse.setToolTip("Run the colors high to low")
        self.colors = side_by_side(self.cmap, self.reverse)
        self.color_range = RangeEdit("colors")
        self.size_range = RangeEdit("point sizes")
        self.small, self.large = QSpinBox(), QSpinBox()
        for spin, end in ((self.small, "Smallest"), (self.large, "Largest")):
            spin.setRange(1, 60)
            spin.setSuffix(" px")
            spin.setToolTip(f"{end} point, for the low (high) end of the size range")
        self.small.setValue(POINT_SIZES[0])
        self.large.setValue(POINT_SIZES[1])
        self.point_sizes = side_by_side(self.small, QLabel("to"), self.large)
        self.background = BackgroundPicker()
        self.legend = QCheckBox("Legend")
        self.legend.setChecked(True)
        self.legend.setToolTip("Show what the colors and point sizes mean, in the plot's corner")

    def _make_constellation_controls(self) -> None:
        self.structure = QComboBox()
        self.structure.setToolTip("The structures whose cores are found")
        self.core_summary = QComboBox()
        for key, title in SUMMARIES.items():
            self.core_summary.addItem(title, key)
        self.core_summary.setToolTip(
            "How each core sums up its compounds' Color values (Mean of a 0/1 column: the "
            "share of actives)"
        )
        self.layout = QComboBox()
        for key, title in MAPS.items():
            self.layout.addItem(title, key)
        self.layout.setToolTip(
            "How the cores are placed, by their Morgan fingerprints (under five cores: PCA)"
        )
        self.min_compounds = QSpinBox()
        self.min_compounds.setRange(2, 10_000)
        self.min_compounds.setToolTip("Cores shared by fewer compounds are left out")
        self.core_percent = QSpinBox()
        self.core_percent.setRange(10, 100)
        self.core_percent.setValue(67)
        self.core_percent.setSuffix(" %")
        self.core_percent.setToolTip(
            "The share of a compound's heavy atoms a core must keep (two thirds in the paper)"
        )
        self.series_labels = QCheckBox("Series labels")
        self.series_labels.setChecked(True)
        self.series_labels.setToolTip("Number each analog series beside its largest core")
        compact(self.structure, self.core_summary, self.layout, chars=16)

    def _make_gtm_controls(self) -> None:
        self.gtm_map = QComboBox()
        self.gtm_map.setToolTip("The trained map to draw (Generative Topographic Map)")
        self.gtm_value = QComboBox()
        self.gtm_value.setToolTip(
            "What colors the map: where compounds sit (Density), the responsibility-weighted "
            "mean of a number column, or the dominant value of a text column"
        )
        compact(self.gtm_map, self.gtm_value, chars=16)

    def _fill_maps(self) -> None:
        """The document's maps, the newest chosen when the current one is gone."""
        combo = self.gtm_map
        current = combo.currentData()
        combo.blockSignals(True)
        combo.clear()
        for asset_id, title in gtm_maps(self.table):
            combo.addItem(title, asset_id)
        at = combo.findData(current)
        combo.setCurrentIndex(at if at >= 0 else combo.count() - 1)
        combo.blockSignals(False)

    def _make_graph_controls(self) -> None:
        graph = self.graph = make_graph_controls()
        self.neighbors, self.fingerprint = graph.neighbors, graph.fingerprint
        self.edges = graph.edges
        self.threshold, self.edge_color = graph.threshold, graph.edge_color
        self.singletons, self.edge_groups = graph.singletons, graph.edge_groups
        self.network_neighbors = graph.network_neighbors
        self.network_fingerprint = graph.network_fingerprint

    @property
    def controls(self) -> tuple[QObject, ...]:
        """Everything that says when it changed (blocked while settings are put back)."""
        return (
            self.kind,
            *self.texts.values(),
            self.x,
            self.y,
            self.log_x,
            self.log_y,
            self.z,
            self.color,
            self.size,
            self.bins,
            self.fit,
            self.fit_model,
            self.fit_degree,
            self.curve,
            self.aggregate,
            self.errors,
            self.drop,
            self.cmap,
            self.reverse,
            self.color_range,
            self.size_range,
            self.small,
            self.large,
            self.background,
            self.legend,
            self.structure,
            self.core_summary,
            self.layout,
            self.min_compounds,
            self.core_percent,
            self.series_labels,
            self.neighbors,
            self.fingerprint,
            self.edges,
            self.threshold,
            self.edge_color,
            self.singletons,
            self.network_neighbors,
            self.network_fingerprint,
            self.edge_groups,
            self.gtm_map,
            self.gtm_value,
            self.heat_cluster,
            self.heat_linkage,
            self.heat_scaling,
            self.row_labels,
            self.axes_button,
            self.bands,
            *self.series.combos,
            self.series.more_y,
            self.series.right_y,
            self.split.column,
            self.split.panes,
            self.split.free_y,
        )

    # -- the spec -------------------------------------------------------------------------------
    def spec(self) -> PlotSpec:
        kind = self.kind.currentData()
        guide = GUIDES.get(kind)
        x, y = chosen(self.x), chosen(self.y)
        if guide is not None:  # fixed axes, named after their columns
            x, y = guide.x_column, guide.y_column or y
        log_x, log_y = self._log_axes(kind)
        log_x = (log_x and self.log_x.isChecked()) or kind == DOSE  # concentrations: always log
        log_y = log_y and self.log_y.isChecked()
        several = self.series.several(kind)
        more = [n for n in self.series.more_y.names if n != y] if several else []
        right = [n for n in self.series.right_y.names if n != y] if several else []
        colored = kind in (*COLORED, CONSTELLATION) and not (more or right)
        errors = self.series.error_bars.currentData() if kind in BARRED else None
        grouped = kind == "scatter" and errors not in (None, "column")
        replicates = self.series.replicates.currentData() if grouped else None
        return PlotSpec(
            kind=kind,
            plot_title=self.plot_title.text().strip(),
            x_label="" if guide else self.x_label.text().strip(),
            y_label="" if guide else self.y_label.text().strip(),
            z_label=self.z_label.text().strip(),
            right_label=self.right_label.text().strip(),
            x=x if kind not in ("radar", DOSE, HEATMAP, *STRUCTURED) else None,
            y=y if kind in (*XY_KINDS, *MEDCHEM, "box", "bar") else None,
            more_y=tuple(more),
            right_y=tuple(right),
            log_x=log_x,
            log_y=log_y,
            color=chosen(self.color) if colored else None,
            size=chosen(self.size) if kind in SIZED else None,
            bins=self.bins.value() or None
            if kind in ("histogram", "density", "landscape")
            else None,
            fit=self.fit.isChecked() and kind in ("scatter", *MEDCHEM),
            fit_model=self.fit_model.currentData(),
            fit_degree=self.fit_degree.value(),
            curve=self.curve.currentData() if kind == "histogram" and not log_x else None,
            aggregate=self.aggregate.currentData() if kind == "bar" else "mean",
            errors=self.errors.isChecked() and kind == "bar",
            columns=tuple(self.axes_button.names) if kind in ("radar", HEATMAP) else (),
            z=chosen(self.z) if kind in KINDS_3D else None,
            drop=self.drop.isChecked() and kind == "scatter3d",
            cmap=self.cmap.currentData(),
            reverse=self.reverse.isChecked(),
            color_range=self.color_range.value(),
            size_range=self.size_range.value(),
            point_sizes=self._point_sizes(),
            background=self.background.value(),
            legend=self.legend.isChecked(),
            structure=chosen(self.structure),
            summary=self.core_summary.currentData(),
            layout=self.layout.currentData(),
            min_compounds=self.min_compounds.value(),
            core_percent=self.core_percent.value(),
            labels=self.series_labels.isChecked(),
            neighbors=self.neighbors.value(),
            fingerprint=self.fingerprint.currentData(),
            edges=self.edges.currentData(),
            threshold=round(self.threshold.value(), 2),
            edge_color=self.edge_color.currentData(),
            singletons=self.singletons.isChecked(),
            network_neighbors=self.network_neighbors.value(),
            network_fingerprint=self.network_fingerprint.currentData(),
            edge_groups=chosen(self.edge_groups),
            gtm_map=self.gtm_map.currentData(),
            gtm_value=None if chosen(self.gtm_value) in (None, DENSITY) else chosen(self.gtm_value),
            heat_cluster=self.heat_cluster.currentData(),
            heat_scaling=self.heat_scaling.currentData(),
            heat_linkage=self.heat_linkage.currentData(),
            row_labels=chosen(self.row_labels),
            bands=self.bands.isChecked(),
            shape=chosen(self.series.shape) if can_shape(kind) else None,
            error_bars=errors,
            error_column=chosen(self.series.error_column) if errors == "column" else None,
            replicates=replicates,
            split=chosen(self.split.column) if can_split(kind) else None,
            split_panes=self.split.panes.value(),
            free_y=self.split.free_y.isChecked() and kind not in SHARED_Y,
        )

    def _log_axes(self, kind: str) -> tuple[bool, bool]:
        """Whether *kind*'s X and Y can be logarithmic now (a histogram's X: numbers only)."""
        log_x, log_y = LOG_AXES.get(kind, (False, False))
        return log_x and (kind != "histogram" or self._is_number(self.x)), log_y

    def _set_gtm_value(self, value: object) -> None:
        """A column's landscape, or (None, or a column that is gone) the density."""
        found = isinstance(value, str) and self.gtm_value.findText(value) >= 0
        self.gtm_value.setCurrentText(value if found else DENSITY)

    def _point_sizes(self) -> tuple[float, float]:
        small, large = self.small.value(), self.large.value()
        return float(min(small, large)), float(max(small, large))

    def state(self) -> dict:
        """The settings, JSON-friendly (a hidden control keeps its value)."""
        spec = self.spec()
        return {
            "kind": spec.kind,
            "plot_title": spec.plot_title,
            "x_label": spec.x_label,
            "y_label": spec.y_label,
            "z_label": spec.z_label,
            "right_label": spec.right_label,
            "x": spec.x,
            "y": spec.y,
            "more_y": list(self.series.more_y.names),
            "right_y": list(self.series.right_y.names),
            "log_x": self.log_x.isChecked(),
            "log_y": self.log_y.isChecked(),
            "color": chosen(self.color) if spec.several else spec.color,
            "size": spec.size,
            "bins": spec.bins,
            "fit": spec.fit,
            "fit_model": spec.fit_model,
            "fit_degree": spec.fit_degree,
            "curve": spec.curve,
            "aggregate": self.aggregate.currentData(),
            "errors": self.errors.isChecked(),
            "columns": list(self.axes_button.names),
            "z": spec.z,
            "drop": self.drop.isChecked(),
            "cmap": spec.cmap,
            "reverse": spec.reverse,
            "color_range": list(spec.color_range),
            "size_range": list(spec.size_range),
            "point_sizes": [self.small.value(), self.large.value()],
            "background": list(spec.background) if spec.background else None,
            "legend": spec.legend,
            "structure": spec.structure,
            "summary": spec.summary,
            "layout": spec.layout,
            "min_compounds": spec.min_compounds,
            "core_percent": spec.core_percent,
            "labels": spec.labels,
            "neighbours": spec.neighbors,
            "fingerprint": spec.fingerprint,
            "edges": spec.edges,
            "threshold": spec.threshold,
            "edge_color": spec.edge_color,
            "singletons": spec.singletons,
            "network_neighbors": spec.network_neighbors,
            "network_fingerprint": spec.network_fingerprint,
            "edge_groups": spec.edge_groups,
            "gtm_map": spec.gtm_map,
            "gtm_value": spec.gtm_value,
            "heat_cluster": spec.heat_cluster,
            "heat_scaling": spec.heat_scaling,
            "heat_linkage": spec.heat_linkage,
            "row_labels": spec.row_labels,
            "bands": self.bands.isChecked(),
            "shape": chosen(self.series.shape),
            "error_bars": self.series.error_bars.currentData(),
            "error_column": chosen(self.series.error_column),
            "replicates": self.series.replicates.currentData(),
            "split": chosen(self.split.column),
            "split_panes": spec.split_panes,
            "free_y": self.split.free_y.isChecked(),
        }

    def set_values(self, values: Mapping[str, object]) -> None:
        """Set controls by their :data:`STATE_KEYS` names, telling no one."""
        for control in self.controls:
            control.blockSignals(True)
        try:
            if "kind" in values:
                self.kind.setCurrentIndex(max(0, self.kind.findData(values["kind"])))
                self.fill_columns()
            combos = {"x": self.x, "y": self.y, "z": self.z, "color": self.color}
            combos["size"], combos["structure"] = self.size, self.structure
            combos["edge_groups"], combos["row_labels"] = self.edge_groups, self.row_labels
            combos["split"], combos["shape"] = self.split.column, self.series.shape
            combos["error_column"] = self.series.error_column
            pick = {"curve": self.curve, "aggregate": self.aggregate}
            pick["fit_model"], pick["error_bars"] = self.fit_model, self.series.error_bars
            pick["replicates"] = self.series.replicates
            pick["summary"], pick["layout"] = self.core_summary, self.layout
            pick["edges"], pick["edge_color"] = self.edges, self.edge_color
            pick["fingerprint"], pick["gtm_map"] = self.fingerprint, self.gtm_map
            pick["network_fingerprint"] = self.network_fingerprint
            pick["heat_cluster"], pick["heat_linkage"] = self.heat_cluster, self.heat_linkage
            pick["heat_scaling"] = self.heat_scaling
            checks = {"fit": self.fit, "errors": self.errors, "drop": self.drop}
            checks["log_x"], checks["log_y"] = self.log_x, self.log_y
            checks["reverse"], checks["labels"] = self.reverse, self.series_labels
            checks["singletons"], checks["legend"] = self.singletons, self.legend
            checks["bands"], checks["free_y"] = self.bands, self.split.free_y
            spins = {"min_compounds": self.min_compounds, "core_percent": self.core_percent}
            spins["neighbours"], spins["fit_degree"] = self.neighbors, self.fit_degree
            spins["network_neighbors"] = self.network_neighbors
            spins["split_panes"] = self.split.panes
            setters = {
                "bins": lambda v: self.bins.setValue(v if isinstance(v, int) else 0),
                "columns": self.axes_button.set_names,
                "more_y": self.series.more_y.set_names,
                "right_y": self.series.right_y.set_names,
                "cmap": lambda v: self.cmap.setCurrentIndex(
                    self.cmap.findData(v if v in COLOR_MAPS else DEFAULT_MAP)
                ),
                "color_range": self.color_range.set_value,
                "size_range": self.size_range.set_value,
                "point_sizes": self._set_point_sizes,
                "background": self.background.set_value,
                "threshold": self.graph.set_threshold,
                "gtm_value": self._set_gtm_value,
            }
            for key in self.texts:
                setters[key] = lambda v, key=key: self._set_text(key, v)
            for key, value in values.items():
                if key in combos:
                    combo = combos[key]
                    if value is None or (isinstance(value, str) and combo.findText(value) >= 0):
                        combo.setCurrentText(value or NONE)
                elif key in pick:
                    pick[key].setCurrentIndex(max(0, pick[key].findData(value)))
                elif key in checks:
                    checks[key].setChecked(bool(value))
                elif key in spins:
                    if isinstance(value, int) and not isinstance(value, bool):
                        spins[key].setValue(value)
                elif key in setters:
                    setters[key](value)
        finally:
            for control in self.controls:
                control.blockSignals(False)
        self.fits.enable()
        self._show_rows()

    def _set_text(self, key: str, value: object) -> None:
        self.texts[key].setText(value.strip() if isinstance(value, str) else "")
        self._last_texts[key] = self.texts[key].text()

    def _text_finished(self) -> None:
        """Redraw once a typed title is done (Enter or leaving the field), if it changed."""
        texts = {key: line.text().strip() for key, line in self.texts.items()}
        if texts != self._last_texts:
            self._last_texts = texts
            self.changed.emit()

    def _set_point_sizes(self, value: object) -> None:
        ends = value if isinstance(value, Sequence) and len(value) == 2 else POINT_SIZES
        for spin, end, default in zip((self.small, self.large), ends, POINT_SIZES, strict=True):
            spin.setValue(int(end) if isinstance(end, int | float) else default)

    # -- the rows each kind uses ----------------------------------------------------------------
    def fill_columns(self, *, initial: bool = False) -> None:
        """The column lists (after the kind or the table's columns changed), and the rows."""
        table = self.table
        numbers = number_columns(table)
        kind = self.kind.currentData()
        texts = [n for n in table.column_names if table.kind(n) == TEXT]
        groupable = [n for n in table.column_names if table.kind(n) in (NUMBER, TEXT)]
        x_choices = {
            "scatter": numbers,
            "line": numbers,
            "density": numbers,
            "histogram": groupable,
            "bar": texts or groupable,  # the grouping column
            "box": [NONE, *texts],  # the grouping column (optional)
            "radar": [],
            DOSE: [],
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
            self.x: x_choices,
            self.y: [NONE, *numbers] if kind == "bar" else numbers,
            self.z: numbers,
            self.color: [NONE, *(numbers if kind == CONSTELLATION else colorable_columns(table))],
            self.structure: [n for n in table.column_names if table.kind(n) == STRUCTURE],
            self.size: [NONE, *numbers],
            self.edge_groups: [NONE, *groupable],
            self.gtm_value: [DENSITY, *colorable_columns(table)],
            self.row_labels: [NONE, *texts],
            self.split.column: [NONE, *texts],
            self.series.shape: [NONE, *texts],
            self.series.error_column: [NONE, *numbers],
        }
        self.series.fill_replicates(texts)
        self.series.drop_gone()
        for combo, names in lists.items():
            current = combo.currentText()
            combo.blockSignals(True)
            combo.clear()
            combo.addItems(names)
            if current in names:
                combo.setCurrentText(current)
            elif initial and combo is self.y and len(names) > 1:
                combo.setCurrentIndex(1)
            elif combo is self.z:  # a column not already on X or Y
                taken = {self.x.currentText(), self.y.currentText()}
                spare = [n for n in names if n not in taken]
                if spare:
                    combo.setCurrentText(spare[0])
            elif combo is self.row_labels:  # a new heatmap, or its column is gone
                combo.setCurrentText(next((n for n in ROW_LABELS if n in names), NONE))
            elif combo is self.y and kind == "bar" and current not in names:
                combo.setCurrentIndex(min(1, len(names) - 1))  # a number column, not a count
            combo.blockSignals(False)
        self._fill_maps()
        axes = [a for a in self.axes_button.names if a in numbers]
        if kind == HEATMAP and (initial or not axes):
            axes = numbers[:HEATMAP_COLUMNS]
        elif initial or (kind == "radar" and len(axes) < 3):
            axes = axes if len(axes) >= 3 else numbers[:6]
        self.axes_button.set_names(axes)
        self._show_rows()

    def _show_rows(self) -> None:
        kind = self.kind.currentData()
        shown = {
            "scatter": (self.x, self.y, self.color, self.size, self.fit_row),
            "line": (self.x, self.y, self.color),
            "density": (self.x, self.y, self.bins),
            "histogram": (self.x, self.bins, self.curve),
            "bar": (self.x, self.y, self.aggregate, self.errors),
            "box": (self.x, self.y),
            "radar": (self.axes_button,),
            DOSE: (),
            HEATMAP: self._heat_rows(),
            OBSPRED: (self.x, self.y, self.color, self.size, self.bands),
            "scatter3d": (self.x, self.y, self.z, self.color, self.size, self.drop),
            "landscape": (self.x, self.y, self.z, self.bins),
            CONSTELLATION: (
                self.structure,
                self.color,
                self.layout,
                self.min_compounds,
                self.core_percent,
                self.series_labels,
                self.size_range,
                self.point_sizes,
            ),
            TMAP: (self.structure, self.neighbors, self.fingerprint, self.color, self.size),
            NETWORK: self.graph.network_rows(self.structure, self.color, self.size),
            GTM: (self.gtm_map, self.gtm_value, self.color, self.size),
            **{key: self._medchem_rows(key) for key in MEDCHEM},
        }[kind]
        log_x, log_y = self._log_axes(kind)
        if log_x and self.log_x.isChecked():  # log bins: a Normal curve would be log-normal
            shown = tuple(widget for widget in shown if widget is not self.curve)
        shown += (self.log_row,) if log_x or log_y else ()
        self.log_x.setVisible(log_x)
        self.log_y.setVisible(log_y)
        several = self.series.several(kind)
        if several:  # each Y column has its own color
            shown = tuple(widget for widget in shown if widget is not self.color)
        numbered = self._is_number(self.color) and kind in (*COLORED, CONSTELLATION)
        numbered = numbered and not several
        sized = self._is_number(self.size) and kind in SIZED
        shown += (self.colors,) if numbered or kind in MAPPED else ()
        shown += (self.color_range,) if numbered or kind == HEATMAP else ()
        shown += (self.size_range, self.point_sizes) if sized else ()
        shown += (self.core_summary,) if numbered and kind == CONSTELLATION else ()
        if kind not in ("radar", HEATMAP, *GRAPH_KINDS, GTM, *MEDCHEM):  # none, or fixed
            shown += (self.x_label, self.y_label)
        shown += (self.right_label,) if several and self.series.right_y.names else ()
        shown += (self.z_label,) if kind in KINDS_3D else ()
        if kind == CONSTELLATION or (kind not in KINDS_3D and self._has_legend(kind)):
            shown += (self.legend,)
        shown += self.series.rows(kind)
        shown += self.split.rows(kind, chosen(self.split.column) is not None)
        for widget in self.labels:
            self.form.setRowVisible(widget, widget in shown)
        boxes = (self.fit_row, self.errors, self.drop, self.bands, self.series_labels)
        boxes += (self.singletons, self.split.free_y)
        for widget in (*boxes, self.legend):
            self.form.setRowVisible(widget, widget in shown)
        self.labels[self.x].setText("Group by:" if kind in ("box", "bar") else "X:")
        y_title = "pActivity:" if kind in MEDCHEM else "Y:"
        self.labels[self.y].setText("Values:" if kind in ("box", "bar") else y_title)
        self.labels[self.z].setText("Height:" if kind == "landscape" else "Z:")
        self.labels[self.axes_button].setText("Columns:" if kind == HEATMAP else "Axes:")
        self.axes_button.setToolTip(
            "The number columns drawn, left to right in the order ticked"
            if kind == HEATMAP
            else "The number columns drawn as spokes (at least three)"
        )
        self.labels[self.bins].setText("Grid:" if kind == "landscape" else "Bins:")
        self.labels[self.size_range].setText(
            "Compounds:" if kind == CONSTELLATION else "Size range:"
        )
        self.bins.setToolTip(
            "Grid cells along each side (Auto picks from the number of points)"
            if kind == "landscape"
            else "Number of bins (Auto picks a width from the data)"
        )

    def _heat_rows(self) -> tuple[QWidget, ...]:
        clustered = self.heat_cluster.currentData() != "none"
        rows: tuple[QWidget, ...] = (self.axes_button, self.heat_cluster)
        rows += (self.heat_linkage,) if clustered else ()
        return rows + (self.heat_scaling, self.row_labels)

    def _medchem_rows(self, kind: str) -> tuple[QWidget, ...]:
        """A MedChem plot's axes are fixed; LipE's Y is the activity, which the user picks."""
        picked = (self.y,) if not GUIDES[kind].y_column else ()
        return (*picked, self.color, self.size, self.fit_row)

    def _has_legend(self, kind: str) -> bool:
        """Whether a 2D plot of *kind* is colored or sized by a column, so draws a legend."""
        colored = kind in COLORED and self.color.currentText() in self.table
        colored = colored or self.series.several(kind)
        sized = kind in SIZED and self._is_number(self.size)
        shaped = can_shape(kind) and chosen(self.series.shape) is not None
        return colored or sized or shaped or kind in (DOSE, HEATMAP)

    def _is_number(self, combo: QComboBox) -> bool:
        name = combo.currentText()
        return name in self.table and self.table.kind(name) == NUMBER

    def _kind_changed(self) -> None:
        self.fill_columns()
        self._fill_obspred()
        self.changed.emit()

    def _fill_obspred(self) -> None:
        """A new Observed vs Predicted plot picks a model's columns (observed on X)."""
        if self.kind.currentData() != OBSPRED:
            return
        observed, predicted, domain = default_columns(self.table)
        for combo, name in ((self.x, observed), (self.y, predicted), (self.color, domain)):
            if name is not None:
                combo.blockSignals(True)
                combo.setCurrentText(name)
                combo.blockSignals(False)
        self._show_rows()

    def _column_changed(self) -> None:
        self._show_rows()  # a number column brings its scale rows
        self.changed.emit()
