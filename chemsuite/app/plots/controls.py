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

from PySide6.QtCore import QObject, QSize, Qt, Signal
from PySide6.QtGui import QColor, QIcon, QLinearGradient, QPainter, QPixmap
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMenu,
    QPushButton,
    QSpinBox,
    QWidget,
)

from chemsuite.analysis.fingerprints import KINDS as FINGERPRINT_KINDS
from chemsuite.analysis.medchem_space import GUIDES
from chemsuite.analysis.statistics import CURVE_MODELS
from chemsuite.core.table import Table
from chemsuite.core.table.columns import NUMBER, STRUCTURE, TEXT
from chemsuite.plotting.data import colorable_columns, number_columns
from chemsuite.plotting.stats import AGGREGATES, CURVES
from chemsuite.plotting.style import COLOR_MAPS, DEFAULT_MAP, parse_range
from chemsuite.sar.constellation import MAPS, SUMMARIES

from ..widgets.flow_layout import compact
from .graph import (
    EDGE_COLORS,
    EDGES,
    FINGERPRINTS,
    GRAPH_KINDS,
    NETWORK,
    SIMILARITY_EDGES,
    TMAP,
)
from .gtm import DENSITY, GTM, gtm_maps
from .spec import DOSE, LOG_AXES, PlotSpec, Range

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
XY_KINDS = ("scatter", "line", "density", *KINDS_3D)
CONSTELLATION = "constellation"
#: kinds colouring their points by a column
COLORED = ("scatter", *MEDCHEM, "line", "scatter3d", *GRAPH_KINDS, GTM)
#: kinds sizing their points by a column
SIZED = ("scatter", *MEDCHEM, "scatter3d", *GRAPH_KINDS, GTM)
#: kinds drawn from a structure column
STRUCTURED = (CONSTELLATION, *GRAPH_KINDS)
#: kinds always coloured along a colour map (counts, heights)
MAPPED = ("density", "landscape", GTM)
POINT_SIZES = (4, 18)
#: every setting saved with the document, besides the camera, the pane's title and cards
STATE_KEYS = (
    "kind",
    "plot_title",
    "x_label",
    "y_label",
    "z_label",
    "x",
    "y",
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
)


def gradient_icon(key: str, width: int = 48, height: int = 12) -> QIcon:
    """A swatch of colour map *key*, for its entry in the Colors list."""
    pixmap = QPixmap(width, height)
    gradient = QLinearGradient(0, 0, width, 0)
    anchors = COLOR_MAPS[key][1]
    for i, rgb in enumerate(anchors):
        gradient.setColorAt(i / max(len(anchors) - 1, 1), QColor(*rgb))
    painter = QPainter(pixmap)
    painter.fillRect(pixmap.rect(), gradient)
    painter.end()
    return QIcon(pixmap)


class RangeEdit(QWidget):
    """Two ends of a value range, each a number or empty (Auto: the data's own end)."""

    changed = Signal()

    def __init__(self, tip: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        self.low, self.high = QLineEdit(), QLineEdit()
        for edit, end in ((self.low, "Lowest"), (self.high, "Highest")):
            edit.setPlaceholderText("Auto")
            edit.setToolTip(f"{end} value of the range ({tip}); empty: the data's own")
            edit.setMaximumWidth(80)
            edit.editingFinished.connect(self._finished)
        row.addWidget(self.low)
        row.addWidget(QLabel("to"))
        row.addWidget(self.high)
        row.addStretch(1)
        self._last = self.value()

    def value(self) -> Range:
        return parse_range(self.low.text()), parse_range(self.high.text())

    def set_value(self, value: object) -> None:
        ends = value if isinstance(value, Sequence) and len(value) == 2 else (None, None)
        for edit, end in zip((self.low, self.high), ends, strict=True):
            number = end if isinstance(end, int | float) and not isinstance(end, bool) else None
            edit.setText("" if number is None else f"{number:g}")
        self._last = self.value()

    def _finished(self) -> None:
        for edit in (self.low, self.high):  # what is not a number goes back to Auto
            if parse_range(edit.text()) is None:
                edit.clear()
        if self.value() != self._last:
            self._last = self.value()
            self.changed.emit()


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
        self._make_fit()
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
        self.log_x = QCheckBox("X axis")
        self.log_y = QCheckBox("Y axis")
        for box in (self.log_x, self.log_y):
            box.setToolTip("Draw this axis on a log scale (rows at or below zero are left out)")
        self.log_row = _row(self.log_x, self.log_y)
        self.axes: list[str] = []  # radar spokes
        self.axes_button = QPushButton("None")
        self.axes_button.setToolTip("The number columns drawn as spokes (at least three)")
        self.axes_menu = QMenu(self.axes_button)
        self.axes_menu.aboutToShow.connect(self._fill_axes_menu)
        self.axes_button.setMenu(self.axes_menu)
        self.axes_button.setStyleSheet("text-align: left; padding: 3px 8px;")
        self._make_scale_controls()
        self._make_constellation_controls()
        self._make_graph_controls()
        self._make_gtm_controls()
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
            ("Z", self.z),
            ("Log scale", self.log_row),
            ("Color", self.color),
            ("Size", self.size),
            ("Bins", self.bins),
            ("Curve", self.curve),
            ("Summary", self.aggregate),
            ("Axes", self.axes_button),
            ("Summary", self.core_summary),
            ("Map", self.layout),
            ("Min compounds", self.min_compounds),
            ("Core size", self.core_percent),
            ("Neighbours", self.neighbours),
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
            ("X title", self.x_label),
            ("Y title", self.y_label),
            ("Z title", self.z_label),
        ):
            label = QLabel(title + ":")
            self.labels[widget] = label
            form.addRow(label, widget)
        form.addRow("", self.fit_row)
        form.addRow("", self.errors)
        form.addRow("", self.drop)
        form.addRow("", self.series_labels)
        form.addRow("", self.singletons)
        form.addRow("", self.legend)
        self.fill_columns(initial=True)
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
        for spin in (self.neighbours, self.threshold, self.network_neighbors):
            spin.valueChanged.connect(self.changed)
        self.singletons.toggled.connect(self.changed)
        for combo in (self.gtm_map, self.gtm_value):
            combo.currentIndexChanged.connect(self.changed)
        for combo in (self.color, self.size):
            combo.currentIndexChanged.connect(self._column_changed)
        for spin in (self.bins, self.small, self.large, self.min_compounds, self.core_percent):
            spin.valueChanged.connect(self.changed)
        for box in (
            self.fit,
            self.errors,
            self.drop,
            self.reverse,
            self.series_labels,
            self.legend,
        ):
            box.toggled.connect(self.changed)
        self._connect_fit()
        for edit in (self.color_range, self.size_range):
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
        self._last_texts = dict.fromkeys(self.texts, "")
        for line in self.texts.values():
            line.editingFinished.connect(self._text_finished)

    def _make_scale_controls(self) -> None:
        self.cmap = QComboBox()
        for key, (title, _anchors) in COLOR_MAPS.items():
            self.cmap.addItem(gradient_icon(key), title, key)
        self.cmap.setIconSize(QSize(48, 12))
        self.cmap.setCurrentIndex(self.cmap.findData(DEFAULT_MAP))
        self.cmap.setToolTip("The colours number values run through, low to high")
        self.reverse = QCheckBox("Reverse")
        self.reverse.setToolTip("Run the colours high to low")
        self.colors = _row(self.cmap, self.reverse)
        self.color_range = RangeEdit("colours")
        self.size_range = RangeEdit("point sizes")
        self.small, self.large = QSpinBox(), QSpinBox()
        for spin, end in ((self.small, "Smallest"), (self.large, "Largest")):
            spin.setRange(1, 60)
            spin.setSuffix(" px")
            spin.setToolTip(f"{end} point, for the low (high) end of the size range")
        self.small.setValue(POINT_SIZES[0])
        self.large.setValue(POINT_SIZES[1])
        self.point_sizes = _row(self.small, QLabel("to"), self.large)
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
        self.neighbours = QSpinBox()
        self.neighbours.setRange(2, 50)
        self.neighbours.setValue(10)
        self.neighbours.setToolTip(
            "Each compound is first joined to this many of its most similar compounds; the tree "
            "keeps the closest links (more: fewer separate trees, slower)"
        )
        self.fingerprint = QComboBox()
        for key, title in FINGERPRINTS.items():
            self.fingerprint.addItem(title, key)
        self.fingerprint.setToolTip(
            "What makes compounds neighbors: ECFP4 (Morgan, radius 2) by Tanimoto, or MHFP6, "
            "the MinHash fingerprint TMAP was designed with (Probst and Reymond, 2018), by the "
            "share of its values two compounds agree on"
        )
        self.edges = QComboBox()
        for key, title in EDGES.items():
            self.edges.addItem(title, key)
        self.edges.setToolTip(
            "Join compounds alike by Tanimoto (Morgan, radius 2), or those forming a matched "
            "molecular pair"
        )
        self.threshold = QDoubleSpinBox()
        self.threshold.setRange(0.3, 1.0)
        self.threshold.setSingleStep(0.05)
        self.threshold.setDecimals(2)
        self.threshold.setValue(0.65)
        self.threshold.setToolTip("The Tanimoto similarity two compounds need to be joined")
        self.edge_color = QComboBox()
        for key, title in EDGE_COLORS.items():
            self.edge_color.addItem(title, key)
        self.edge_color.setToolTip(
            "Color edges by the pair's similarity, by the difference in their Color values, or "
            "by SALI = |difference| / (1 − similarity): a large value between alike compounds "
            "is an activity cliff"
        )
        self.singletons = QCheckBox("Singletons")
        self.singletons.setChecked(True)
        self.singletons.setToolTip("Draw compounds with no edge, in rows after the clusters")
        self.network_neighbors = QSpinBox()
        self.network_neighbors.setRange(1, 10)
        self.network_neighbors.setValue(3)
        self.network_neighbors.setToolTip(
            "Each compound is joined to this many of its most similar compounds that reach the "
            "Threshold; more similar pairs are drawn closer (DataWarrior's activity-cliff map)"
        )
        self.network_fingerprint = QComboBox()
        for key, kind in FINGERPRINT_KINDS.items():
            if kind.listed:
                self.network_fingerprint.addItem(kind.title, key)
        self.network_fingerprint.setToolTip("The fingerprint compared, by Tanimoto")
        self.edge_groups = QComboBox()
        self.edge_groups.setToolTip(
            "Join only compounds with the same value in this column (an assay, a target): "
            "activities from different groups are not compared"
        )
        compact(
            self.edges,
            self.edge_color,
            self.fingerprint,
            self.network_fingerprint,
            self.edge_groups,
            chars=16,
        )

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
            self.legend,
            self.structure,
            self.core_summary,
            self.layout,
            self.min_compounds,
            self.core_percent,
            self.series_labels,
            self.neighbours,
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
        )

    # -- the spec -------------------------------------------------------------------------------
    def spec(self) -> PlotSpec:
        def name(combo: QComboBox) -> str | None:
            text = combo.currentText()
            return text if text and text != NONE else None

        kind = self.kind.currentData()
        guide = GUIDES.get(kind)
        x, y = name(self.x), name(self.y)
        if guide is not None:  # fixed axes, named after their columns
            x, y = guide.x_column, guide.y_column or y
        log_x, log_y = self._log_axes(kind)
        log_x = (log_x and self.log_x.isChecked()) or kind == DOSE  # concentrations: always log
        log_y = log_y and self.log_y.isChecked()
        return PlotSpec(
            kind=kind,
            plot_title=self.plot_title.text().strip(),
            x_label="" if guide else self.x_label.text().strip(),
            y_label="" if guide else self.y_label.text().strip(),
            z_label=self.z_label.text().strip(),
            x=x if kind not in ("radar", DOSE, *STRUCTURED) else None,
            y=y if kind in (*XY_KINDS, *MEDCHEM, "box", "bar") else None,
            log_x=log_x,
            log_y=log_y,
            color=name(self.color) if kind in (*COLORED, CONSTELLATION) else None,
            size=name(self.size) if kind in SIZED else None,
            bins=self.bins.value() or None
            if kind in ("histogram", "density", "landscape")
            else None,
            fit=self.fit.isChecked() and kind in ("scatter", *MEDCHEM),
            fit_model=self.fit_model.currentData(),
            fit_degree=self.fit_degree.value(),
            curve=self.curve.currentData() if kind == "histogram" and not log_x else None,
            aggregate=self.aggregate.currentData() if kind == "bar" else "mean",
            errors=self.errors.isChecked() and kind == "bar",
            columns=tuple(self.axes) if kind == "radar" else (),
            z=name(self.z) if kind in KINDS_3D else None,
            drop=self.drop.isChecked() and kind == "scatter3d",
            cmap=self.cmap.currentData(),
            reverse=self.reverse.isChecked(),
            color_range=self.color_range.value(),
            size_range=self.size_range.value(),
            point_sizes=self._point_sizes(),
            legend=self.legend.isChecked(),
            structure=name(self.structure),
            summary=self.core_summary.currentData(),
            layout=self.layout.currentData(),
            min_compounds=self.min_compounds.value(),
            core_percent=self.core_percent.value(),
            labels=self.series_labels.isChecked(),
            neighbours=self.neighbours.value(),
            fingerprint=self.fingerprint.currentData(),
            edges=self.edges.currentData(),
            threshold=round(self.threshold.value(), 2),
            edge_color=self.edge_color.currentData(),
            singletons=self.singletons.isChecked(),
            network_neighbors=self.network_neighbors.value(),
            network_fingerprint=self.network_fingerprint.currentData(),
            edge_groups=name(self.edge_groups),
            gtm_map=self.gtm_map.currentData(),
            gtm_value=None if name(self.gtm_value) in (None, DENSITY) else name(self.gtm_value),
        )

    def _log_axes(self, kind: str) -> tuple[bool, bool]:
        """Whether *kind*'s X and Y can be logarithmic now (a histogram's X: numbers only)."""
        log_x, log_y = LOG_AXES.get(kind, (False, False))
        return log_x and (kind != "histogram" or self._is_number(self.x)), log_y

    def _network_rows(self) -> tuple[QWidget, ...]:
        edges = self.edges.currentData()
        rows: tuple[QWidget, ...] = (self.structure, self.edges)
        rows += (self.network_neighbors,) if edges == "nearest" else ()
        if edges in SIMILARITY_EDGES:
            rows += (self.threshold, self.network_fingerprint)
        return rows + (self.edge_groups, self.edge_color, self.singletons, self.color, self.size)

    def _set_threshold(self, value: object) -> None:
        number = isinstance(value, int | float) and not isinstance(value, bool)
        self.threshold.setValue(float(value) if number else 0.65)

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
            "x": spec.x,
            "y": spec.y,
            "log_x": self.log_x.isChecked(),
            "log_y": self.log_y.isChecked(),
            "color": spec.color,
            "size": spec.size,
            "bins": spec.bins,
            "fit": spec.fit,
            "fit_model": spec.fit_model,
            "fit_degree": spec.fit_degree,
            "curve": spec.curve,
            "aggregate": self.aggregate.currentData(),
            "errors": self.errors.isChecked(),
            "columns": list(self.axes),
            "z": spec.z,
            "drop": self.drop.isChecked(),
            "cmap": spec.cmap,
            "reverse": spec.reverse,
            "color_range": list(spec.color_range),
            "size_range": list(spec.size_range),
            "point_sizes": [self.small.value(), self.large.value()],
            "legend": spec.legend,
            "structure": spec.structure,
            "summary": spec.summary,
            "layout": spec.layout,
            "min_compounds": spec.min_compounds,
            "core_percent": spec.core_percent,
            "labels": spec.labels,
            "neighbours": spec.neighbours,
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
            combos["edge_groups"] = self.edge_groups
            pick = {"curve": self.curve, "aggregate": self.aggregate}
            pick["fit_model"] = self.fit_model
            pick["summary"], pick["layout"] = self.core_summary, self.layout
            pick["edges"], pick["edge_color"] = self.edges, self.edge_color
            pick["fingerprint"], pick["gtm_map"] = self.fingerprint, self.gtm_map
            pick["network_fingerprint"] = self.network_fingerprint
            checks = {"fit": self.fit, "errors": self.errors, "drop": self.drop}
            checks["log_x"], checks["log_y"] = self.log_x, self.log_y
            checks["reverse"], checks["labels"] = self.reverse, self.series_labels
            checks["singletons"], checks["legend"] = self.singletons, self.legend
            spins = {"min_compounds": self.min_compounds, "core_percent": self.core_percent}
            spins["neighbours"], spins["fit_degree"] = self.neighbours, self.fit_degree
            spins["network_neighbors"] = self.network_neighbors
            setters = {
                "bins": lambda v: self.bins.setValue(v if isinstance(v, int) else 0),
                "columns": self.set_axes,
                "cmap": lambda v: self.cmap.setCurrentIndex(
                    self.cmap.findData(v if v in COLOR_MAPS else DEFAULT_MAP)
                ),
                "color_range": self.color_range.set_value,
                "size_range": self.size_range.set_value,
                "point_sizes": self._set_point_sizes,
                "threshold": self._set_threshold,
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
        self._enable_fit()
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
        }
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
            elif combo is self.y and kind == "bar" and current not in names:
                combo.setCurrentIndex(min(1, len(names) - 1))  # a number column, not a count
            combo.blockSignals(False)
        self._fill_maps()
        self.axes = [a for a in self.axes if a in numbers]
        if initial or (kind == "radar" and len(self.axes) < 3):
            self.axes = self.axes if len(self.axes) >= 3 else numbers[:6]
        self._show_axes()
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
            TMAP: (self.structure, self.neighbours, self.fingerprint, self.color, self.size),
            NETWORK: self._network_rows(),
            GTM: (self.gtm_map, self.gtm_value, self.color, self.size),
            **{key: self._medchem_rows(key) for key in MEDCHEM},
        }[kind]
        log_x, log_y = self._log_axes(kind)
        if log_x and self.log_x.isChecked():  # log bins: a Normal curve would be log-normal
            shown = tuple(widget for widget in shown if widget is not self.curve)
        shown += (self.log_row,) if log_x or log_y else ()
        self.log_x.setVisible(log_x)
        self.log_y.setVisible(log_y)
        numbered = self._is_number(self.color) and kind in (*COLORED, CONSTELLATION)
        sized = self._is_number(self.size) and kind in SIZED
        shown += (self.colors,) if numbered or kind in MAPPED else ()
        shown += (self.color_range,) if numbered else ()
        shown += (self.size_range, self.point_sizes) if sized else ()
        shown += (self.core_summary,) if numbered and kind == CONSTELLATION else ()
        if kind not in ("radar", *GRAPH_KINDS, GTM, *MEDCHEM):  # no axes, or fixed ones
            shown += (self.x_label, self.y_label)
        shown += (self.z_label,) if kind in KINDS_3D else ()
        if kind == CONSTELLATION or (kind not in KINDS_3D and self._has_legend(kind)):
            shown += (self.legend,)
        for widget in self.labels:
            self.form.setRowVisible(widget, widget in shown)
        boxes = (self.fit_row, self.errors, self.drop, self.series_labels, self.singletons)
        for widget in (*boxes, self.legend):
            self.form.setRowVisible(widget, widget in shown)
        self.labels[self.x].setText("Group by:" if kind in ("box", "bar") else "X:")
        y_title = "pActivity:" if kind in MEDCHEM else "Y:"
        self.labels[self.y].setText("Values:" if kind in ("box", "bar") else y_title)
        self.labels[self.z].setText("Height:" if kind == "landscape" else "Z:")
        self.labels[self.bins].setText("Grid:" if kind == "landscape" else "Bins:")
        self.labels[self.size_range].setText(
            "Compounds:" if kind == CONSTELLATION else "Size range:"
        )
        self.bins.setToolTip(
            "Grid cells along each side (Auto picks from the number of points)"
            if kind == "landscape"
            else "Number of bins (Auto picks a width from the data)"
        )

    def _medchem_rows(self, kind: str) -> tuple[QWidget, ...]:
        """A MedChem plot's axes are fixed; LipE's Y is the activity, which the user picks."""
        picked = (self.y,) if not GUIDES[kind].y_column else ()
        return (*picked, self.color, self.size, self.fit_row)

    def _has_legend(self, kind: str) -> bool:
        """Whether a 2D plot of *kind* is colored or sized by a column, so draws a legend."""
        colored = kind in COLORED and kind != "line" and self.color.currentText() in self.table
        return colored or (kind in SIZED and self._is_number(self.size)) or kind == DOSE

    def _is_number(self, combo: QComboBox) -> bool:
        name = combo.currentText()
        return name in self.table and self.table.kind(name) == NUMBER

    def _make_fit(self) -> None:
        """Scatter fits: Fit, the curve model, and the polynomial's degree, in one row."""
        self.fit = QCheckBox("Fit")
        self.fit.setToolTip("Least-squares curve; one per category when colored by text")
        self.fit_model = QComboBox()
        for key, title in CURVE_MODELS.items():
            self.fit_model.addItem(title.split("  ")[0], key)  # "Power", not its equation
            self.fit_model.setItemData(
                self.fit_model.count() - 1, title, Qt.ItemDataRole.ToolTipRole
            )
        self.fit_degree = QSpinBox()
        self.fit_degree.setRange(1, 6)
        self.fit_degree.setPrefix("Degree ")
        self.fit_degree.setToolTip("1 is a straight line")
        self.fit_row = _row(self.fit, self.fit_model, self.fit_degree)

    def _connect_fit(self) -> None:
        self.fit.toggled.connect(self._enable_fit)
        self.fit_model.currentIndexChanged.connect(self._enable_fit)
        self.fit_model.currentIndexChanged.connect(self.changed)
        self.fit_degree.valueChanged.connect(self.changed)
        self._enable_fit()

    def _enable_fit(self) -> None:
        """The model needs Fit ticked; the degree, a polynomial too."""
        self.fit_model.setEnabled(self.fit.isChecked())
        self.fit_degree.setEnabled(
            self.fit.isChecked() and self.fit_model.currentData() == "polynomial"
        )

    def _kind_changed(self) -> None:
        self.fill_columns()
        self.changed.emit()

    def _column_changed(self) -> None:
        self._show_rows()  # a number column brings its scale rows
        self.changed.emit()

    # -- radar spokes ---------------------------------------------------------------------------
    def _fill_axes_menu(self) -> None:
        menu = self.axes_menu
        menu.clear()
        for name in number_columns(self.table):
            action = menu.addAction(name)
            action.setCheckable(True)
            action.setChecked(name in self.axes)
            action.toggled.connect(lambda on, n=name: self._toggle_axis(n, on))

    def _toggle_axis(self, name: str, on: bool) -> None:
        axes = [a for a in self.axes if a != name]
        if on:
            axes.append(name)
        self.set_axes(axes)
        self.changed.emit()

    def set_axes(self, names: object) -> None:
        numbers = set(number_columns(self.table))
        listed = names if isinstance(names, Sequence) and not isinstance(names, str) else ()
        self.axes = [n for n in listed if isinstance(n, str) and n in numbers]
        self._show_axes()

    def _show_axes(self) -> None:
        text = ", ".join(self.axes) if self.axes else "None"
        metrics = self.axes_button.fontMetrics()
        self.axes_button.setText(metrics.elidedText(text, Qt.TextElideMode.ElideRight, 180))


def _row(*widgets: QWidget) -> QWidget:
    """Widgets side by side in one form row."""
    box = QWidget()
    row = QHBoxLayout(box)
    row.setContentsMargins(0, 0, 0, 0)
    row.setSpacing(8)
    for widget in widgets:
        row.addWidget(widget)
    row.addStretch(1)
    return box
