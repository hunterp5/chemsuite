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
"""Clustering compounds by fingerprint (Tanimoto), or by a feature matrix (Euclidean): number
columns or count fingerprints.

Clusters are numbered by size: cluster 1 is the largest. Each has one representative (its
"center"): Butina's centroid, the member nearest a k-means center, or a hierarchical
cluster's medoid. Rows that cannot be clustered (no structure, a missing number) get none.
Sphere exclusion, Jarvis-Patrick, DBSCAN and HDBSCAN are in :mod:`.cluster_methods`.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np

from chemsuite.core.jobs import CancelToken, check

from ..descriptors.fingerprints import Fingerprints, from_counts, neighbors

METHODS = {
    "butina": "Butina (similarity cutoff)",
    "sphere_exclusion": "Sphere exclusion (similarity cutoff)",
    "jarvis_patrick": "Jarvis-Patrick (shared neighbors)",
    "dbscan": "DBSCAN (density)",
    "hdbscan": "HDBSCAN (density, no radius)",
    "kmeans": "K-means (number of clusters)",
    "hierarchical": "Hierarchical (number of clusters)",
}
LINKAGES = {"average": "Average", "complete": "Complete", "single": "Single", "ward": "Ward"}
MAX_HIERARCHICAL = 8000  # the full distance matrix grows with the square of the rows
Progress = Callable[[int, int], None]


@dataclass(frozen=True)
class Clusters:
    labels: np.ndarray  # 0 = largest cluster, -1 = not clustered
    centers: np.ndarray  # bool: the representative of its cluster

    @property
    def count(self) -> int:
        return int(self.labels.max()) + 1 if (self.labels >= 0).any() else 0

    def sizes(self) -> np.ndarray:
        """Cluster size per row (0 where not clustered)."""
        per_cluster = np.bincount(self.labels[self.labels >= 0], minlength=self.count)
        return np.where(self.labels >= 0, per_cluster[np.maximum(self.labels, 0)], 0)

    @property
    def singletons(self) -> int:
        return int(np.sum(np.bincount(self.labels[self.labels >= 0]) == 1))


def singletons_for_noise(labels: np.ndarray, valid: np.ndarray) -> np.ndarray:
    """*labels* with each *valid* row labeled -1 (noise) given a cluster of its own."""
    labels = np.asarray(labels, dtype=np.int64).copy()
    noise = np.flatnonzero(valid & (labels < 0))
    start = int(labels.max()) + 1 if len(labels) else 0
    labels[noise] = np.arange(start, start + len(noise))
    return labels


def similarity_to_centers(fps: Fingerprints, clusters: Clusters, metric: str) -> np.ndarray:
    """Each row's similarity to its cluster's center (NaN without a cluster)."""
    member = clusters.labels >= 0
    center_of = np.full(clusters.count, -1, dtype=np.int64)
    flagged = np.flatnonzero(clusters.centers)
    center_of[clusters.labels[flagged]] = flagged
    rows = np.flatnonzero(member)
    partner = center_of[clusters.labels[rows]]
    common = np.bitwise_count(fps.words[rows] & fps.words[partner]).sum(axis=1, dtype=np.int32)
    out = np.full(len(fps), np.nan)
    out[rows] = from_counts(common, fps.counts[rows], fps.counts[partner], metric)
    return out


def finish(labels: np.ndarray, centers: Sequence[int]) -> Clusters:
    """Renumber clusters largest first (ties: first row first) and flag the centers."""
    labels = np.asarray(labels, dtype=np.int64)
    out = np.full(len(labels), -1, dtype=np.int64)
    member = labels >= 0
    if member.any():
        ids, first, counts = np.unique(labels[member], return_index=True, return_counts=True)
        order = np.lexsort((first, -counts))
        rank = np.empty(len(ids), dtype=np.int64)
        rank[order] = np.arange(len(ids))
        out[member] = rank[np.searchsorted(ids, labels[member])]
    flags = np.zeros(len(labels), dtype=np.bool_)
    flags[np.asarray(list(centers), dtype=np.int64)] = True
    return Clusters(out, flags & member)


# -- fingerprints ------------------------------------------------------------------------------
def butina(
    fps: Fingerprints,
    cutoff: float = 0.6,
    metric: str = "tanimoto",
    *,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> Clusters:
    """Taylor-Butina: the compound with the most neighbors (similarity ≥ *cutoff*) founds a
    cluster with its unclustered neighbors; repeat. Remaining compounds are singletons."""
    indptr, indices = neighbors(fps, cutoff, metric, progress=progress, cancel=cancel)
    n = len(fps)
    counts = np.diff(indptr)
    labels = np.full(n, -1, dtype=np.int64)
    centers: list[int] = []
    order = np.lexsort((np.arange(n), -counts))  # most neighbors first, then row order
    for i in order[fps.valid[order]].tolist():
        if labels[i] >= 0:
            continue
        cluster = len(centers)
        labels[i] = cluster
        members = indices[indptr[i] : indptr[i + 1]]
        free = members[labels[members] < 0]
        labels[free] = cluster
        centers.append(i)
    return finish(labels, centers)


def _tiles(n: int, size: int = 4096):
    return [(s, min(n, s + size)) for s in range(0, n, size)]


def kmeans_fingerprints(
    fps: Fingerprints,
    k: int,
    *,
    seed: int = 0,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> Clusters:
    """Mini-batch k-means on the fingerprint bits, streamed in tiles to keep memory flat."""
    from sklearn.cluster import MiniBatchKMeans

    rows = np.flatnonzero(fps.valid)
    if len(rows) < k:
        raise ValueError(f"{k} clusters need at least {k} structures (there are {len(rows)}).")
    valid = fps.take(rows)
    model = MiniBatchKMeans(n_clusters=k, random_state=seed, batch_size=4096, n_init=3)
    tiles = _tiles(len(valid))
    epochs = 3
    steps = epochs * len(tiles) + len(tiles)
    step = 0
    rng = np.random.default_rng(seed)
    for _ in range(epochs):
        for start, stop in [tiles[i] for i in rng.permutation(len(tiles))]:
            check(cancel)
            block = valid.unpacked(start, stop)
            if len(block) >= k:
                model.partial_fit(block)
            step += 1
            if progress is not None:
                progress(step, steps)
    if not hasattr(model, "cluster_centers_"):  # every tile smaller than k: fit at once
        model.partial_fit(valid.unpacked())
    labels = np.empty(len(valid), dtype=np.int64)
    distance = np.empty(len(valid))
    for start, stop in tiles:
        check(cancel)
        block = valid.unpacked(start, stop)
        labels[start:stop] = model.predict(block)
        center = model.cluster_centers_[labels[start:stop]]
        distance[start:stop] = ((block - center) ** 2).sum(axis=1)
        step += 1
        if progress is not None:
            progress(step, steps)
    return with_nearest_centers(rows, labels, distance, len(fps))


def with_nearest_centers(rows: np.ndarray, labels: np.ndarray, distance: np.ndarray, n: int):
    order = np.lexsort((distance, labels))
    first = order[np.r_[True, labels[order][1:] != labels[order][:-1]]]
    full = np.full(n, -1, dtype=np.int64)
    full[rows] = labels
    return finish(full, rows[first].tolist())


def check_dense(n: int, what: str) -> None:
    """Methods that hold the full distance matrix stop at :data:`MAX_HIERARCHICAL` rows."""
    if n > MAX_HIERARCHICAL:
        raise ValueError(
            f"{what} is limited to {MAX_HIERARCHICAL:,} rows (this has {n:,}): "
            "use another method, or select fewer rows."
        )


def _cut(z: np.ndarray, k: int) -> np.ndarray:
    from scipy.cluster.hierarchy import fcluster

    return fcluster(z, t=k, criterion="maxclust").astype(np.int64) - 1


def dense_similarity(fps: Fingerprints, metric: str) -> np.ndarray:
    """The full similarity matrix of *fps* (rows × rows, float64)."""
    bits = fps.unpacked()
    return from_counts(bits @ bits.T, fps.counts[:, None], fps.counts[None, :], metric)


def medoids(sim: np.ndarray, labels: np.ndarray, rows: np.ndarray) -> list[int]:
    """Per cluster in *labels* (indices into *sim*), the member most similar to the rest, as a
    row of *rows*."""
    centers = []
    for cluster in np.unique(labels[labels >= 0]):
        members = np.flatnonzero(labels == cluster)
        within = sim[np.ix_(members, members)].sum(axis=1)
        centers.append(int(rows[members[within.argmax()]]))
    return centers


def hierarchical_fingerprints(
    fps: Fingerprints,
    k: int,
    linkage: str = "average",
    metric: str = "tanimoto",
    *,
    cancel: CancelToken | None = None,
) -> Clusters:
    from scipy.cluster.hierarchy import linkage as build
    from scipy.spatial.distance import squareform

    if linkage == "ward":
        raise ValueError("Ward linkage needs number columns; use average or complete here.")
    rows = np.flatnonzero(fps.valid)
    check_dense(len(rows), "Hierarchical clustering")
    if len(rows) < max(2, k):
        raise ValueError(f"{k} clusters need at least {max(2, k)} structures.")
    sim = dense_similarity(fps.take(rows), metric)
    check(cancel)
    distance = 1.0 - sim
    np.fill_diagonal(distance, 0.0)
    labels = _cut(build(squareform(distance, checks=False), method=linkage), k)
    full = np.full(len(fps), -1, dtype=np.int64)
    full[rows] = labels
    return finish(full, medoids(sim, labels, rows))


# -- number columns ----------------------------------------------------------------------------
#: how number columns are put on a common scale: key -> title
SCALINGS = {
    "zscore": "Z-score",
    "minmax": "Min-max (0 to 1)",
    "robust": "Robust (median and IQR)",
    "none": "None",
}


def standardize(
    columns: Sequence[np.ndarray], scaling: str = "zscore"
) -> tuple[np.ndarray, np.ndarray]:
    """``(z-scores of complete rows, row indices)``: rows missing any value are left out.

    A constant column carries no information and is dropped. *scaling* (a key of
    :data:`SCALINGS`) picks another scale than the z-score.
    """
    x, rows, _kept = scale_columns(columns, scaling)
    return x, rows


def scale_columns(
    columns: Sequence[np.ndarray], scaling: str = "zscore"
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """:func:`standardize`, also returning which columns were kept (a bool per column)."""
    if scaling not in SCALINGS:
        raise ValueError(f"unknown column scaling {scaling!r}")
    data = np.column_stack([np.asarray(c, dtype=np.float64) for c in columns])
    rows = np.flatnonzero(np.isfinite(data).all(axis=1))
    x = data[rows]
    if not len(rows):
        return x, rows, np.ones(data.shape[1], dtype=bool)
    keep = x.std(axis=0) > 0
    x = x[:, keep]
    if scaling == "zscore":
        x = (x - x.mean(axis=0)) / x.std(axis=0)
    elif scaling == "minmax":
        low = x.min(axis=0)
        x = (x - low) / (x.max(axis=0) - low)
    elif scaling == "robust":
        q1, median, q3 = np.percentile(x, [25, 50, 75], axis=0)
        spread = q3 - q1
        spread = np.where(spread > 0, spread, x.std(axis=0))  # mostly-tied columns
        x = (x - median) / spread
    return x, rows, keep


def kmeans_numeric(
    columns: Sequence[np.ndarray], k: int, *, scaling: str = "zscore", seed: int = 0
) -> Clusters:
    x, rows = standardize(columns, scaling)
    return kmeans_matrix(x, rows, len(columns[0]), k, seed=seed)


def hierarchical_numeric(
    columns: Sequence[np.ndarray], k: int, linkage: str = "ward", *, scaling: str = "zscore"
) -> Clusters:
    x, rows = standardize(columns, scaling)
    return hierarchical_matrix(x, rows, len(columns[0]), k, linkage)


# -- feature matrices (Euclidean) --------------------------------------------------------------
def check_matrix(x: np.ndarray, rows: np.ndarray, k: int) -> None:
    if len(rows) < max(2, k):
        raise ValueError(
            f"{k} clusters need at least {max(2, k)} complete rows (there are {len(rows)})."
        )
    if not x.shape[1]:
        raise ValueError("The chosen columns do not vary.")


def kmeans_matrix(x: np.ndarray, rows: np.ndarray, n: int, k: int, *, seed: int = 0) -> Clusters:
    """K-means on the features *x* of input *rows* (of *n*); the other rows get no cluster."""
    from sklearn.cluster import KMeans

    x = np.asarray(x, dtype=np.float64)
    check_matrix(x, rows, k)
    model = KMeans(n_clusters=k, random_state=seed, n_init="auto").fit(x)
    distance = ((x - model.cluster_centers_[model.labels_]) ** 2).sum(axis=1)
    return with_nearest_centers(rows, model.labels_.astype(np.int64), distance, n)


def hierarchical_matrix(
    x: np.ndarray, rows: np.ndarray, n: int, k: int, linkage: str = "ward"
) -> Clusters:
    """Hierarchical clustering of the features *x* of input *rows* (of *n*)."""
    from scipy.cluster.hierarchy import linkage as build

    x = np.asarray(x, dtype=np.float64)
    check_dense(len(rows), "Hierarchical clustering")
    check_matrix(x, rows, k)
    labels = _cut(build(x, method=linkage), k)
    full = np.full(n, -1, dtype=np.int64)
    full[rows] = labels
    return finish(full, nearest_means(x, labels, rows))


def nearest_means(x: np.ndarray, labels: np.ndarray, rows: np.ndarray) -> list[int]:
    """Per cluster in *labels* (indices into *x*), the member nearest the cluster's mean, as a
    row of *rows*."""
    centers = []
    for cluster in np.unique(labels[labels >= 0]):
        members = np.flatnonzero(labels == cluster)
        center = x[members].mean(axis=0)
        centers.append(int(rows[members[((x[members] - center) ** 2).sum(axis=1).argmin()]]))
    return centers
