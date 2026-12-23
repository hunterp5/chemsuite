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
"""Cluster: by fingerprints (Butina, sphere exclusion, Jarvis-Patrick, DBSCAN, HDBSCAN,
hierarchical, k-means), by number columns (k-means, hierarchical, DBSCAN, HDBSCAN), or by
scaffold."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QLineEdit, QSpinBox

from chemsuite.apps.table.chemspace import cluster_methods as cm
from chemsuite.apps.table.chemspace import clustering as cl
from chemsuite.apps.table.chemspace.scaffold_clusters import (
    POOL_MIN_ROWS,
    find_scaffolds,
    scaffold_clusters,
)
from chemsuite.apps.table.descriptors.scaffold import SCAFFOLDS
from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import NumberColumn, StructureColumn
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import RowsChoice, ToolDialog

from ..shared.feature_task import features_task
from ..shared.features import FeatureChooser, fingerprint_task

CLUSTER_COLUMN = "Cluster"
#: every column a clustering can write, after its name; one run's columns share one " (n)"
SUFFIXES = ("", " Size", " Center", " Similarity to Center", " Scaffold")
#: methods on fingerprint bits, and on a feature matrix (number columns or counts)
FINGERPRINT_METHODS = (
    "butina", "sphere_exclusion", "jarvis_patrick", "dbscan", "hdbscan", "hierarchical", "kmeans",
)  # fmt: skip
MATRIX_METHODS = ("kmeans", "hierarchical", "dbscan", "hdbscan")
METHOD_HELP = {
    "butina": "Any number of clusters: the compound with the most neighbors at the cutoff "
    "founds a cluster with them, and so on (Butina 1999).",
    "sphere_exclusion": "Any number of clusters: in table order, each compound not yet "
    "within the cutoff of a center becomes one; every compound then joins its most similar "
    "center (Taylor 1995). Memory stays flat on large sets.",
    "jarvis_patrick": "Two compounds join when each is among the other's nearest neighbors "
    "and they share enough of them (Jarvis and Patrick 1973).",
    "dbscan": "Dense groups: a compound with enough neighbors within reach founds or extends "
    "a cluster; the rest are clusters of one (Ester et al. 1996).",
    "hdbscan": "Dense groups of any density, with no radius to choose; the rest are clusters "
    "of one (Campello et al. 2013).",
    "kmeans": "A fixed number of clusters of similar size.",
    "hierarchical": "A fixed number of clusters, merged step by step; choose how distances "
    "between groups are measured.",
}
SCAFFOLD_HELP = (
    "Murcko: rings, linkers and atoms double-bonded to them. Generic Murcko: the same with "
    "every atom carbon and every bond single. Strict Murcko: rings and linkers only (Bemis and "
    "Murcko 1996). Strict Generic: its carbon skeleton. Compounds without a ring share one "
    "cluster."
)


def _spin(low: int, high: int, value: int) -> QSpinBox:
    box = QSpinBox()
    box.setRange(low, high)
    box.setValue(value)
    return box


class ClusterDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Cluster", guide="cluster")
        self.ctx = ctx

        inputs = self.section("Input")
        method = self.section("Method")
        more = self.section("More Options", collapsed=True)
        self.features = FeatureChooser(
            ctx, section=inputs, more=more, extra=("scaffolds", "Scaffolds")
        )
        self.rows = inputs.row("Rows", RowsChoice(ctx))
        self._more = more

        self.method = QComboBox()
        method.row("Method", self.method)
        self.scaffold = QComboBox()
        for key, title in SCAFFOLDS.items():
            self.scaffold.addItem(title, key)
        method.row("Scaffold", self.scaffold, help=SCAFFOLD_HELP)
        self.cutoff = QDoubleSpinBox()
        self.cutoff.setRange(0.05, 1.0)
        self.cutoff.setSingleStep(0.05)
        self.cutoff.setValue(0.6)
        method.row(
            "Cutoff",
            self.cutoff,
            help="Compounds at least this similar are neighbors. Higher gives smaller, "
            "tighter clusters.",
        )
        self.radius = QDoubleSpinBox()
        self.radius.setRange(0.01, 1000.0)
        self.radius.setSingleStep(0.1)
        self.radius.setValue(0.5)
        method.row(
            "Radius",
            self.radius,
            help="Rows within this Euclidean distance (in scaled units) are neighbors.",
        )
        self.min_neighbors = _spin(2, 10_000, 5)
        method.row(
            "Min. neighbors",
            self.min_neighbors,
            help="Neighbors (the compound itself included) a compound needs to found or "
            "extend a cluster.",
        )
        self.neighbors = _spin(2, 100, 16)
        method.row(
            "Neighbors",
            self.neighbors,
            help="Length of each compound's nearest-neighbor list, the compound itself "
            "included (16, as in Daylight's jarpat).",
        )
        self.shared = _spin(1, 100, 10)
        method.row(
            "Shared neighbors",
            self.shared,
            help="Compounds two lists must have in common for their compounds to join, the "
            "two compounds themselves included (10, as in Daylight's jarpat).",
        )
        self.min_size = _spin(2, 10_000, 5)
        method.row("Min. cluster size", self.min_size, help="The smallest group that counts "
                   "as a cluster; smaller groups become clusters of one.")  # fmt: skip
        self.k = _spin(2, 10_000, 10)
        method.row("Clusters", self.k)
        self.linkage = QComboBox()
        for key, title in cl.LINKAGES.items():
            self.linkage.addItem(title, key)
        method.row("Linkage", self.linkage)
        self._method_section = method

        output = self.section("Output")
        self.output = QLineEdit(CLUSTER_COLUMN)
        output.row("Column name", self.output)
        self._output_section = output

        self.recordable(
            **self.features.recorded(),
            rows=self.rows,
            method=self.method,
            scaffold=self.scaffold,
            cutoff=self.cutoff,
            distance=self.radius,
            min_neighbors=self.min_neighbors,
            neighbors=self.neighbors,
            shared_neighbors=self.shared,
            min_cluster_size=self.min_size,
            clusters=self.k,
            linkage=self.linkage,
            output=self.output,
        )
        for signal in (
            self.method.currentIndexChanged,
            self.scaffold.currentIndexChanged,
            self.linkage.currentIndexChanged,
            self.cutoff.valueChanged,
            self.neighbors.valueChanged,
            self.shared.valueChanged,
            self.k.valueChanged,
            self.rows.changed,
            self.features.changed,
            self.output.textChanged,
        ):
            signal.connect(lambda *_: self._update())
        self._update()

    # -- the mode ------------------------------------------------------------------------------
    def mode(self) -> str:
        """The mode: "scaffolds", "bits" (fingerprint bits) or "matrix" (columns or counts)."""
        if self.features.extra_chosen():
            return "scaffolds"
        return "bits" if self.features.bits() else "matrix"

    def _fill_methods(self, keys: tuple[str, ...]) -> None:
        current = self.method.currentData()
        if [self.method.itemData(i) for i in range(self.method.count())] == list(keys):
            return
        self.method.blockSignals(True)
        self.method.clear()
        for key in keys:
            self.method.addItem(cl.METHODS[key], key)
        self.method.setCurrentIndex(max(0, self.method.findData(current)))
        self.method.blockSignals(False)

    def _rows(self) -> int:
        return len(self.rows.oids())

    def problem(self) -> str:
        problem = self.features.problem()
        if problem:
            return problem
        rows = self._rows()
        if not rows:
            return "There are no rows to cluster."
        mode, method = self.mode(), self.method.currentData()
        if mode == "scaffolds":
            return ""
        dense = method == "hierarchical" or (method == "hdbscan" and mode == "bits")
        if dense and rows > cl.MAX_HIERARCHICAL:
            return (
                f"{cl.METHODS[method].split(' (')[0]} clustering handles up to "
                f"{cl.MAX_HIERARCHICAL:,} rows (here {rows:,}) on these features. Use "
                "another method, or fewer rows."
            )
        if method == "hierarchical" and mode == "bits" and self.linkage.currentData() == "ward":
            return "Ward linkage needs number columns or counts: choose average or complete."
        if method == "jarvis_patrick" and self.shared.value() > self.neighbors.value():
            return "Shared neighbors cannot be more than neighbors."
        return ""

    def verb(self) -> str:
        return f"Cluster {self._rows():,} Rows"

    def _update(self) -> None:
        mode = self.mode()
        if mode != "scaffolds":
            self._fill_methods(FINGERPRINT_METHODS if mode == "bits" else MATRIX_METHODS)
        method = self.method.currentData() if mode != "scaffolds" else None
        section = self._method_section
        shown = {
            self.method: mode != "scaffolds",
            self.scaffold: mode == "scaffolds",
            self.cutoff: method in ("butina", "sphere_exclusion")
            or (method == "dbscan" and mode == "bits"),
            self.radius: method == "dbscan" and mode == "matrix",
            self.min_neighbors: method == "dbscan",
            self.neighbors: method == "jarvis_patrick",
            self.shared: method == "jarvis_patrick",
            self.min_size: method == "hdbscan",
            self.k: method in ("kmeans", "hierarchical"),
            self.linkage: method == "hierarchical",
        }
        for field, visible in shown.items():
            section.set_row_visible(field, visible)
        self._more.setVisible(mode != "scaffolds")  # nothing to set for scaffolds
        if method is not None:
            section.set_help(self.method, METHOD_HELP[method])
        self.refresh()

    # -- running -------------------------------------------------------------------------------
    def run(self):
        return self.cluster()

    def cluster(self):
        mode = self.mode()
        if mode == "scaffolds":
            return self._cluster_scaffolds()
        if mode == "bits":
            return self._cluster_bits()
        return self._cluster_matrix()

    def _name(self) -> str:
        return self.output.text().strip() or CLUSTER_COLUMN

    def _cluster_scaffolds(self):
        ctx, oids, name = self.ctx, self.rows.oids(), self._name()
        kind = self.scaffold.currentData()
        cells = ctx.structure_inputs(self.features.structure.currentText(), oids)
        executor = ctx.workers_for(len(cells), POOL_MIN_ROWS)

        def work(job):
            found = find_scaffolds(
                cells, kind, executor=executor, progress=job.report, cancel=job.cancel_token
            )
            return found, scaffold_clusters(found)

        def done(result) -> None:
            found, clusters = result
            scaffolds = StructureColumn.from_texts([s or "" for s in found.smiles])
            self.finish(oids, clusters, name, extra={"Scaffold": scaffolds})

        return ctx.run("Clustering rows…", work, done)

    def _cluster_bits(self):
        ctx, oids, name = self.ctx, self.rows.oids(), self._name()
        method, metric = self.method.currentData(), self.features.metric.currentData()
        settings = {
            "cutoff": self.cutoff.value(),
            "k": self.k.value(),
            "linkage": self.linkage.currentData(),
            "min_samples": self.min_neighbors.value(),
            "neighbors": self.neighbors.value(),
            "shared": self.shared.value(),
            "min_size": self.min_size.value(),
        }
        compute, keep = fingerprint_task(
            ctx, self.features.structure.currentText(), self.features.fingerprint_key(), oids
        )

        def work(job):
            fps = compute(job)
            clusters = _by_fingerprints(fps, method, metric, settings, job)
            return fps, clusters, cl.similarity_to_centers(fps, clusters, metric)

        def done(result) -> None:
            fps, clusters, similarity = result
            keep(fps)
            column = NumberColumn.from_floats(similarity, 3)
            self.finish(oids, clusters, name, extra={"Similarity to Center": column})

        return ctx.run("Clustering rows…", work, done)

    def _cluster_matrix(self):
        ctx, oids, name = self.ctx, self.rows.oids(), self._name()
        method, k, linkage = self.method.currentData(), self.k.value(), self.linkage.currentData()
        eps, min_samples = self.radius.value(), self.min_neighbors.value()
        min_size = self.min_size.value()
        build, keep_built = features_task(ctx, self.features, oids)

        def work(job):
            features = build(job)
            x, rows, n = features.matrix, features.rows, features.n
            if method == "kmeans":
                return cl.kmeans_matrix(x, rows, n, k)
            if method == "hierarchical":
                return cl.hierarchical_matrix(x, rows, n, k, linkage)
            if method == "dbscan":
                return cm.dbscan_matrix(x, rows, n, eps, min_samples)
            return cm.hdbscan_matrix(x, rows, n, min_size)

        def done(clusters) -> None:
            keep_built()
            self.finish(oids, clusters, name)

        return ctx.run("Clustering rows…", work, done)

    def finish(
        self,
        oids: np.ndarray,
        clusters: cl.Clusters,
        name: str,
        extra: dict[str, object] | None = None,
    ) -> dict[str, str]:
        ctx = self.ctx
        member = clusters.labels >= 0
        number = np.where(member, clusters.labels + 1, np.nan)
        size = np.where(member, clusters.sizes(), np.nan)
        center = ["yes" if c else "" for c in clusters.centers.tolist()]
        tag = _free_tag(name, set(ctx.table.column_names))
        results = {
            f"{name}{tag}": (oids, NumberColumn.from_floats(number, 0)),
            f"{name} Size{tag}": (oids, NumberColumn.from_floats(size, 0)),
            f"{name} Center{tag}": (oids, center),
        }
        for suffix, values in (extra or {}).items():
            results[f"{name} {suffix}{tag}"] = (oids, values)
        names = ctx.apply_results(results, label="Cluster")
        left_out = int((~member).sum())
        message = (
            f"Found {plural(clusters.count, 'cluster')} in “{names[f'{name}{tag}']}”, "
            f"{plural(clusters.singletons, 'singleton')}; cluster 1 is the largest"
        )
        if left_out:
            message += f"; {plural(left_out, 'row')} without a structure or value"
        ctx.show_message(message)
        return names


def _free_tag(name: str, taken: set[str]) -> str:
    """The first of "", " (2)", " (3)"… under which none of a clustering's columns is taken,
    so the columns of one run carry the same number whatever an earlier run wrote."""
    tag, n = "", 2
    while any(f"{name}{suffix}{tag}" in taken for suffix in SUFFIXES):
        tag, n = f" ({n})", n + 1
    return tag


def _by_fingerprints(fps, method: str, metric: str, settings: dict, job) -> cl.Clusters:
    """Cluster *fps* by *method*, with the dialog's *settings*, inside the running *job*."""
    options = {"progress": job.report, "cancel": job.cancel_token}
    cutoff = settings["cutoff"]
    if method == "butina":
        return cl.butina(fps, cutoff, metric, **options)
    if method == "sphere_exclusion":
        return cm.sphere_exclusion(fps, cutoff, metric, **options)
    if method == "jarvis_patrick":
        return cm.jarvis_patrick(fps, settings["neighbors"], settings["shared"], metric, **options)
    if method == "dbscan":
        return cm.dbscan_fingerprints(fps, cutoff, settings["min_samples"], metric, **options)
    if method == "hdbscan":
        return cm.hdbscan_fingerprints(fps, settings["min_size"], metric, cancel=job.cancel_token)
    if method == "kmeans":
        return cl.kmeans_fingerprints(fps, settings["k"], **options)
    return cl.hierarchical_fingerprints(
        fps, settings["k"], settings["linkage"], metric, cancel=job.cancel_token
    )
