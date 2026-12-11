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
"""A heatmap's matrix: compounds × number columns, scaled per column and optionally ordered by
hierarchical clustering, with the dendrograms to draw beside it.

Qt-free. Blanks stay blank in the colors; clustering alone fills them with the column's mean.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass

import numpy as np

#: how each column is put on a scale before it is colored: key -> title
SCALINGS = {
    "none": "None",
    "zscore": "Z-score",
    "minmax": "Min-max (0 to 1)",
    "robust": "Robust (median and IQR)",
}
#: what is reordered by clustering: key -> title
CLUSTERS = {"none": "None", "rows": "Rows", "columns": "Columns", "both": "Rows and columns"}
#: scipy linkage methods offered (Euclidean distance): key -> title
LINKAGES = {"average": "Average", "complete": "Complete", "ward": "Ward"}
#: more rows than this keep the table's order (the distance matrix grows with their square)
MAX_CLUSTERED_ROWS = 5000


@dataclass(frozen=True)
class Tree:
    """A dendrogram: each merge is a ⊓ of four points, ``segments[k] = (xs, heights)``, the
    leaves at 0, 1, 2, … in drawing order and the heights scaled so the root is at 1."""

    segments: np.ndarray  # (merges, 2, 4)


@dataclass(frozen=True)
class HeatMatrix:
    oids: np.ndarray  # a row per compound, in drawing order (top first)
    columns: tuple[str, ...]  # in drawing order (left first)
    raw: np.ndarray  # rows × columns, the cells' values (NaN: blank)
    shown: np.ndarray  # the same, scaled per column: what is colored
    left_out: int = 0  # rows with no value in any chosen column
    filled: int = 0  # blank cells given the column mean for clustering
    row_tree: Tree | None = None
    column_tree: Tree | None = None
    too_many_rows: bool = False  # rows were not clustered (over MAX_CLUSTERED_ROWS)


def scale(raw: np.ndarray, scaling: str) -> np.ndarray:
    """Each column of *raw* on the scale *scaling* (a key of :data:`SCALINGS`), blanks kept.
    A column with no spread becomes 0 (z-score, robust) or 0.5 (min-max)."""
    if scaling not in SCALINGS:
        raise ValueError(f"unknown scaling {scaling!r}")
    x = np.array(raw, dtype=np.float64)
    if scaling == "none" or not x.size:
        return x
    with np.errstate(invalid="ignore", divide="ignore"), _quiet():
        if scaling == "zscore":
            centre, spread = np.nanmean(x, axis=0), np.nanstd(x, axis=0)
            flat = 0.0
        elif scaling == "minmax":
            centre = np.nanmin(x, axis=0)
            spread = np.nanmax(x, axis=0) - centre
            flat = 0.5
        else:
            q1, centre, q3 = np.nanpercentile(x, [25, 50, 75], axis=0)
            spread = np.where(q3 - q1 > 0, q3 - q1, np.nanstd(x, axis=0))  # mostly-tied columns
            flat = 0.0
        out = (x - centre) / np.where(spread > 0, spread, 1.0)
        out[:, ~(spread > 0)] = flat
    out[np.isnan(x)] = np.nan
    return out


@contextmanager
def _quiet() -> Iterator[None]:
    """No RuntimeWarning from an all-blank column's nanmean, nanmin or nanpercentile."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        yield


def filled(x: np.ndarray) -> tuple[np.ndarray, int]:
    """*x* with each blank given its column's mean (0 for an all-blank column), and how many."""
    blank = np.isnan(x)
    if not blank.any():
        return x, 0
    with _quiet():
        means = np.nan_to_num(np.nanmean(x, axis=0))
    return np.where(blank, means[None, :], x), int(blank.sum())


def tree(x: np.ndarray, linkage: str) -> tuple[np.ndarray, Tree]:
    """The leaf order of *x*'s rows by hierarchical clustering, and its dendrogram."""
    from scipy.cluster.hierarchy import dendrogram
    from scipy.cluster.hierarchy import linkage as build

    if linkage not in LINKAGES:
        raise ValueError(f"unknown linkage {linkage!r}")
    z = build(x, method=linkage, metric="euclidean")
    drawn = dendrogram(z, no_plot=True)
    xs = (np.asarray(drawn["icoord"], dtype=np.float64) - 5.0) / 10.0  # leaves at 5, 15, …
    heights = np.asarray(drawn["dcoord"], dtype=np.float64)
    top = float(heights.max()) if heights.size else 0.0
    heights = heights / top if top > 0 else heights
    return np.asarray(drawn["leaves"], dtype=np.int64), Tree(np.stack([xs, heights], axis=1))


def heat_matrix(
    oids: np.ndarray,
    names: Sequence[str],
    columns: Sequence[np.ndarray],
    *,
    scaling: str = "none",
    cluster: str = "none",
    linkage: str = "average",
) -> HeatMatrix:
    """The matrix of *columns* (float64 per row of *oids*, NaN blank), rows with no value left
    out, scaled, and reordered as *cluster* (a key of :data:`CLUSTERS`) asks."""
    if cluster not in CLUSTERS:
        raise ValueError(f"unknown clustering {cluster!r}")
    oids = np.asarray(oids, dtype=np.int64)
    if not len(names):
        return HeatMatrix(oids[:0], (), np.empty((0, 0)), np.empty((0, 0)))
    raw = np.column_stack([np.asarray(c, dtype=np.float64) for c in columns])
    kept = ~np.isnan(raw).all(axis=1)
    left_out = int((~kept).sum())
    raw, oids = raw[kept], oids[kept]
    shown = scale(raw, scaling)
    names = tuple(names)
    row_tree = column_tree = None
    blanks, too_many = 0, False
    if cluster != "none" and len(oids):
        x, blanks = filled(shown)
        if cluster in ("rows", "both"):
            too_many = len(oids) > MAX_CLUSTERED_ROWS
            if len(oids) >= 2 and not too_many:
                order, row_tree = tree(x, linkage)
                raw, shown, oids, x = raw[order], shown[order], oids[order], x[order]
        if cluster in ("columns", "both") and len(names) >= 2:
            order, column_tree = tree(x.T, linkage)
            raw, shown = raw[:, order], shown[:, order]
            names = tuple(names[i] for i in order)
    return HeatMatrix(oids, names, raw, shown, left_out, blanks, row_tree, column_tree, too_many)


def correlation_order(r: np.ndarray) -> np.ndarray:
    """The variables of the correlation matrix *r* ordered so the strongly correlated ones
    (either sign) sit together: average linkage on 1 − |r|, a blank r counting as none."""
    from scipy.cluster.hierarchy import leaves_list
    from scipy.cluster.hierarchy import linkage as build
    from scipy.spatial.distance import squareform

    k = len(r)
    if k < 3:
        return np.arange(k, dtype=np.int64)
    distance = 1.0 - np.abs(np.nan_to_num(np.asarray(r, dtype=np.float64)))
    distance = np.clip((distance + distance.T) / 2, 0.0, 1.0)
    np.fill_diagonal(distance, 0.0)
    return leaves_list(build(squareform(distance, checks=False), "average")).astype(np.int64)

