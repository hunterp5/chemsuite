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

"""TMAP and Chemical Space Network plots: compounds as points joined by edges.

:class:`GraphFinder` builds the tree or network in the background
(``chemsuite.apps.table.chemspace.graphs`` does the work); :class:`GraphRenderer` draws it. A point
is a row, so coloring, sizing, selecting, hovering and point cards work as on a scatter plot.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import pyqtgraph as pg

from chemsuite.apps.table.chemspace.graphs.csn import (
    Network,
    nearest_edges,
    neighbor_strength,
    network,
    similarity_edges,
)
from chemsuite.apps.table.chemspace.graphs.mhfp import MinHashes, compute_mhfp
from chemsuite.apps.table.chemspace.graphs.tmap import Tree, tmap
from chemsuite.apps.table.descriptors.fingerprints import (
    DEFAULT_KIND,
    KINDS,
    TooManyPairs,
    fingerprint_task,
)
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER, contents_hash, flat_inputs
from chemsuite.apps.table.plotdata.data import numbers
from chemsuite.apps.table.plotdata.style import scale_bins, scale_colors
from chemsuite.apps.table.sar.mmp import mmp_edges
from chemsuite.apps.table.sar.sali import EPSILON, within_groups

from .finder import Finder, Outcome
from .renderers import ScatterRenderer
from .spec import Hover, PlotSpec

TMAP = "tmap"
NETWORK = "network"
GRAPH_KINDS = (TMAP, NETWORK)
#: what makes compounds a TMAP's neighbors (:attr:`PlotSpec.fingerprint`; saved names)
FINGERPRINTS = {"ecfp4": "ECFP4", "mhfp6": "MHFP6"}
#: how a network's edges join compounds (:attr:`PlotSpec.edges`)
EDGES = {"similarity": "Similarity", "nearest": "Nearest Neighbors", "mmp": "Matched Pairs"}
#: edges found by fingerprint similarity (a threshold and a fingerprint apply)
SIMILARITY_EDGES = ("similarity", "nearest")
#: how edges are colored (:attr:`PlotSpec.edge_color`)
EDGE_COLORS = {
    "plain": "Plain",
    "similarity": "Similarity",
    "difference": "Activity Difference",
    "sali": "SALI",
}
EDGE = (150, 150, 150, 150)
EDGE_STEPS = 8


@dataclass(frozen=True)
class Drawn:
    """A tree or network over some rows (its indices run over :attr:`oids`)."""

    oids: np.ndarray
    graph: Tree | Network


class GraphFinder(Finder):
    """Finds the TMAP or network of the rows a plot shows."""

    waiting = "Finding neighbors…"

    def __init__(self, *args, **kwargs) -> None:
        super().__init__(*args, **kwargs)
        self._cells: list = []
        self._cells_hash = 0
        #: the last MHFP6 values and the cells' hash they were made from: a Neighbors change
        #: reuses them (encoding is most of an MHFP6 TMAP's time)
        self._mhfp: tuple[int, MinHashes] | None = None

    def job_title(self, spec: PlotSpec) -> str:
        return "Calculating TMAP…" if spec.kind == TMAP else "Calculating Chemical Space Network…"

    def key(self, spec: PlotSpec, oids: np.ndarray) -> tuple | None:
        column = spec.structure
        table = self.table
        if not column or column not in table:
            self.message = "Choose a structure column."
            return None
        if len(oids) < 3:
            self.message = "⚠ Fewer than three structures."
            return None
        structures, slots = table.column(column), table.slots_of(oids)
        self._cells = flat_inputs(structures, slots)
        if spec.kind == TMAP:
            settings: tuple = (spec.neighbors, spec.fingerprint)
        else:
            settings = (
                spec.edges,
                round(spec.threshold, 3),
                spec.singletons,
                spec.network_neighbors,
                network_fingerprint(spec),
                spec.edge_groups,
                self._groups_hash(spec, oids),
            )
        self._cells_hash = contents_hash(structures, slots)  # not changed by drawing them
        return (spec.kind, column, *settings, oids.tobytes(), self._cells_hash)

    def _groups_hash(self, spec: PlotSpec, oids: np.ndarray) -> int:
        """The edge groups' values, so editing them redraws the network."""
        groups = edge_groups(self.table, spec, oids)
        return 0 if groups is None else hash(tuple(groups.tolist()))

    def work(self, spec: PlotSpec, oids: np.ndarray) -> Callable[[object], Outcome]:
        oids = oids.copy()
        n = len(oids)
        executor = self.executor(n)
        groups = edge_groups(self.table, spec, oids) if spec.kind == NETWORK else None
        if spec.kind == NETWORK and spec.edges == "mmp":
            cells = self._cells
            valid = np.array([c is not None and c != "" for c in cells], dtype=bool)

            def pairs(handle=None) -> Outcome:
                a, b = mmp_edges(cells, executor=executor, **_job_args(handle))
                same = within_groups(a, b, groups)
                a, b = a[same], b[same]
                net = network(
                    n, a, b, valid=valid, singletons=spec.singletons, cancel=_cancel(handle)
                )
                return Drawn(oids, net), "", None

            return pairs
        if spec.kind == TMAP and spec.fingerprint == "mhfp6":
            cells, cells_hash = self._cells, self._cells_hash

            def hashed(handle=None) -> Outcome:
                job = _job_args(handle)
                kept = self._mhfp
                if kept is not None and kept[0] == cells_hash:
                    values = kept[1]
                else:
                    values = compute_mhfp(cells, executor=executor, cancel=job.get("cancel"))
                    self._mhfp = (cells_hash, values)
                return Drawn(oids, tmap(values, spec.neighbors, **job)), "", None

            return hashed
        key = network_fingerprint(spec) if spec.kind == NETWORK else DEFAULT_KIND
        compute, remember = fingerprint_task(
            self.table, spec.structure or "", key, oids, lambda: executor
        )

        def job(handle=None) -> Outcome:
            fps = compute(handle)
            if spec.kind == TMAP:
                tree = tmap(fps, spec.neighbors, **_job_args(handle))
                return Drawn(oids, tree), "", lambda: remember(fps)
            strength = None
            if spec.edges == "nearest":
                a, b, s = nearest_edges(
                    fps, spec.network_neighbors, spec.threshold, **_job_args(handle)
                )
            else:
                try:
                    a, b, s = similarity_edges(fps, spec.threshold, **_job_args(handle))
                except TooManyPairs as many:
                    problem = (
                        f"Over {many.count:,} pairs at {spec.threshold:.2f}: raise the threshold."
                    )
                    return None, problem, lambda: remember(fps)
            same = within_groups(a, b, groups)
            a, b, s = a[same], b[same], s[same]
            if spec.edges == "nearest":  # near-twins pulled closest, as DataWarrior's map
                strength = neighbor_strength(s, spec.threshold)
            net = network(
                n,
                a,
                b,
                s,
                valid=fps.valid,
                singletons=spec.singletons,
                strength=strength,
                cancel=_cancel(handle),
            )
            return Drawn(oids, net), "", lambda: remember(fps)

        return job


def network_fingerprint(spec: PlotSpec) -> str:
    """The fingerprint a network's similarity edges use (the default for an unknown key)."""
    kind = KINDS.get(spec.network_fingerprint)
    return kind.key if kind is not None and kind.listed else DEFAULT_KIND


def edge_groups(table: Table, spec: PlotSpec, oids: np.ndarray) -> np.ndarray | None:
    """Each row's value of the column edges must stay within (None: no such column)."""
    name = spec.edge_groups
    if not name or name not in table:
        return None
    return np.asarray(table.column(name).displays(table.slots_of(oids)), dtype=object)


def edge_sali(activity: np.ndarray, graph: Network) -> np.ndarray:
    """SALI = |Δactivity| / (1 − similarity) per edge (NaN without both activities or a
    similarity), as in :func:`chemsuite.apps.table.sar.sali.sali_pairs`."""
    delta = np.abs(activity[graph.a] - activity[graph.b])
    return delta / np.maximum(1.0 - graph.similarity, EPSILON)


def _cancel(handle):
    return handle.cancel_token if handle is not None else None


def _job_args(handle) -> dict:
    if handle is None:
        return {}
    return {"progress": handle.report, "cancel": handle.cancel_token}


class GraphRenderer(ScatterRenderer):
    """Draws a :class:`Drawn` tree or network (``data``, set by the panel before :meth:`build`)."""

    def __init__(self, plot: pg.PlotItem) -> None:
        super().__init__(plot)
        self.data: Drawn | None = None
        self.waiting = GraphFinder.waiting
        self.degree = np.empty(0, dtype=np.int64)
        self._edges: list[pg.PlotDataItem] = []

    def clear(self) -> None:
        super().clear()
        for item in self._edges:
            self.plot.removeItem(item)
        self._edges = []
        for side in ("bottom", "left"):
            self.plot.showAxis(side)

    def build(self, table: Table, spec: PlotSpec, oids: np.ndarray) -> str:
        """Draw; returns a status line."""
        self.clear()
        self.spec = spec
        for side in ("bottom", "left"):
            self.plot.hideAxis(side)  # the positions mean nothing on their own
        data = self.data
        if data is None:
            self.oids = np.empty(0, dtype=np.int64)
            self.x = self.y = self.sizes = np.empty(0)
            return self.waiting
        graph = data.graph
        placed = graph.placed
        self.oids = data.oids[placed]
        self.x, self.y = graph.coords[placed, 0], graph.coords[placed, 1]
        self.degree = graph.degree()[placed]
        self._draw_edges(table, spec, data)
        self._draw_points(table, spec)
        return self._status(spec, data)

    def _draw_edges(self, table: Table, spec: PlotSpec, data: Drawn) -> None:
        graph = data.graph
        if not len(graph.a):
            return
        coords = graph.coords
        how = spec.edge_color if spec.kind == NETWORK else "plain"
        if how == "similarity" and np.isfinite(graph.similarity).any():
            values = graph.similarity
        elif how == "difference" and spec.color and table.kind(spec.color) == NUMBER:
            activity = numbers(table, spec.color, data.oids)
            values = np.abs(activity[graph.a] - activity[graph.b])
        elif (
            how == "sali"
            and spec.color
            and table.kind(spec.color) == NUMBER
            and np.isfinite(graph.similarity).any()
        ):
            values = edge_sali(numbers(table, spec.color, data.oids), graph)
        else:
            self._add_edges(coords, graph.a, graph.b, EDGE)
            return
        bins, _lo, _hi = scale_bins(values, EDGE_STEPS)
        colors = scale_colors(EDGE_STEPS, spec.cmap, spec.reverse)
        self._add_edges(coords, graph.a[bins < 0], graph.b[bins < 0], EDGE)
        for step in range(EDGE_STEPS):
            hit = bins == step
            if hit.any():
                self._add_edges(coords, graph.a[hit], graph.b[hit], (*colors[step], 220))

    def _add_edges(self, coords: np.ndarray, a: np.ndarray, b: np.ndarray, rgba) -> None:
        if not len(a):
            return
        x = np.column_stack([coords[a, 0], coords[b, 0]]).ravel()
        y = np.column_stack([coords[a, 1], coords[b, 1]]).ravel()
        item = pg.PlotDataItem(
            x, y, connect="pairs", pen=pg.mkPen(rgba, width=1), skipFiniteCheck=True
        )
        item.setZValue(-1)
        self.plot.addItem(item)
        self._edges.append(item)

    def _status(self, spec: PlotSpec, data: Drawn) -> str:
        graph = data.graph
        parts = graph.component[graph.component >= 0]
        sizes = np.bincount(parts) if len(parts) else np.empty(0, dtype=np.int64)
        shown = int(graph.placed.sum())
        status = [f"{shown:,} compounds"]
        if spec.kind == TMAP:
            status.append(f"{len(sizes):,} tree{'s' if len(sizes) != 1 else ''}")
        else:
            status.append(f"{len(graph.a):,} edges")
            status.append(f"{int((sizes > 1).sum()):,} clusters")
            status.append(f"{int((sizes == 1).sum()):,} singletons")
        missing = len(data.oids) - shown
        if missing and (spec.kind == TMAP or spec.singletons):
            status.append(f"{missing:,} without a structure")
        return " · ".join(status)

    def hover(self, table: Table, x: float, y: float, sx: float, sy: float) -> Hover | None:
        i = self._nearest(x, y, sx, sy)
        if i is None:
            return None
        oid = int(self.oids[i])
        spec = self.spec
        lines = [
            f"{extra}: {table.cell(extra, oid)}"
            for extra in (spec.color, spec.size)
            if extra and extra in table
        ]
        word = "Neighbors" if spec.kind == NETWORK else "Branches"
        lines.append(f"{word}: {int(self.degree[i])}")
        return Hover(oid, "", tuple(lines))
