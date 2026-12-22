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
"""The network and TMAP plots' settings, made for :class:`~.controls.PlotControls`."""

from __future__ import annotations

from dataclasses import dataclass

from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QSpinBox, QWidget

from chemsuite.apps.table.analysis.fingerprints import KINDS as FINGERPRINT_KINDS
from chemsuite.ui.widgets.flow_layout import compact

from .graph import EDGE_COLORS, EDGES, FINGERPRINTS, SIMILARITY_EDGES

THRESHOLD = 0.65  # the Tanimoto similarity a network edge needs, by default


@dataclass(frozen=True)
class GraphControls:
    neighbours: QSpinBox  # TMAP
    fingerprint: QComboBox  # TMAP
    edges: QComboBox
    threshold: QDoubleSpinBox
    edge_color: QComboBox
    singletons: QCheckBox
    network_neighbors: QSpinBox
    network_fingerprint: QComboBox
    edge_groups: QComboBox

    def network_rows(self, structure: QWidget, color: QWidget, size: QWidget) -> tuple:
        """The form rows a network plot shows, by its kind of edge."""
        edges = self.edges.currentData()
        rows: tuple[QWidget, ...] = (structure, self.edges)
        rows += (self.network_neighbors,) if edges == "nearest" else ()
        if edges in SIMILARITY_EDGES:
            rows += (self.threshold, self.network_fingerprint)
        return rows + (self.edge_groups, self.edge_color, self.singletons, color, size)

    def set_threshold(self, value: object) -> None:
        number = isinstance(value, int | float) and not isinstance(value, bool)
        self.threshold.setValue(float(value) if number else THRESHOLD)


def make_graph_controls() -> GraphControls:
    neighbours = QSpinBox()
    neighbours.setRange(2, 50)
    neighbours.setValue(10)
    neighbours.setToolTip(
        "Each compound is first joined to this many of its most similar compounds; the tree "
        "keeps the closest links (more: fewer separate trees, slower)"
    )
    fingerprint = QComboBox()
    for key, title in FINGERPRINTS.items():
        fingerprint.addItem(title, key)
    fingerprint.setToolTip(
        "What makes compounds neighbors: ECFP4 (Morgan, radius 2) by Tanimoto, or MHFP6, "
        "the MinHash fingerprint TMAP was designed with (Probst and Reymond, 2018), by the "
        "share of its values two compounds agree on"
    )
    edges = QComboBox()
    for key, title in EDGES.items():
        edges.addItem(title, key)
    edges.setToolTip(
        "Join compounds alike by Tanimoto (Morgan, radius 2), or those forming a matched "
        "molecular pair"
    )
    threshold = QDoubleSpinBox()
    threshold.setRange(0.3, 1.0)
    threshold.setSingleStep(0.05)
    threshold.setDecimals(2)
    threshold.setValue(THRESHOLD)
    threshold.setToolTip("The Tanimoto similarity two compounds need to be joined")
    edge_color = QComboBox()
    for key, title in EDGE_COLORS.items():
        edge_color.addItem(title, key)
    edge_color.setToolTip(
        "Color edges by the pair's similarity, by the difference in their Color values, or "
        "by SALI = |difference| / (1 − similarity): a large value between alike compounds "
        "is an activity cliff"
    )
    singletons = QCheckBox("Singletons")
    singletons.setChecked(True)
    singletons.setToolTip("Draw compounds with no edge, in rows after the clusters")
    network_neighbors = QSpinBox()
    network_neighbors.setRange(1, 10)
    network_neighbors.setValue(3)
    network_neighbors.setToolTip(
        "Each compound is joined to this many of its most similar compounds that reach the "
        "Threshold; more similar pairs are drawn closer (DataWarrior's activity-cliff map)"
    )
    network_fingerprint = QComboBox()
    for key, kind in FINGERPRINT_KINDS.items():
        if kind.listed:
            network_fingerprint.addItem(kind.title, key)
    network_fingerprint.setToolTip("The fingerprint compared, by Tanimoto")
    edge_groups = QComboBox()
    edge_groups.setToolTip(
        "Join only compounds with the same value in this column (an assay, a target): "
        "activities from different groups are not compared"
    )
    compact(edges, edge_color, fingerprint, network_fingerprint, edge_groups, chars=16)
    return GraphControls(
        neighbours,
        fingerprint,
        edges,
        threshold,
        edge_color,
        singletons,
        network_neighbors,
        network_fingerprint,
        edge_groups,
    )
