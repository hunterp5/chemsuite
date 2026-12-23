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
"""Sphere exclusion, Jarvis-Patrick, DBSCAN and HDBSCAN clustering (see :mod:`.clustering`).

Compounds that fit no cluster (DBSCAN's and HDBSCAN's noise, an unlinked compound in
Jarvis-Patrick) become clusters of one, as Butina's leftovers do; only rows that cannot be
clustered (no structure, a missing number) get none.
"""

from __future__ import annotations

import numpy as np

from chemsuite.core.jobs import CancelToken, check

from ..descriptors.fingerprints import Fingerprints, _tiles, at_least, from_counts, neighbors
from .clustering import (
    Clusters,
    Progress,
    check_dense,
    dense_similarity,
    finish,
    medoids,
    nearest_means,
    singletons_for_noise,
)

LEVELS = 1 << 30  # similarity steps in a top-k key: finer than any two fingerprint ratios


def _report(progress: Progress | None, step: int, steps: int) -> None:
    if progress is not None:
        progress(step, steps)


# -- sphere exclusion --------------------------------------------------------------------------
def sphere_exclusion(
    fps: Fingerprints,
    cutoff: float = 0.6,
    metric: str = "tanimoto",
    *,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> Clusters:
    """Sphere exclusion (Taylor 1995; Gobbi and Lee 2003; RDKit's LeaderPicker): in table
    order, a compound not yet excluded becomes a center and excludes every compound at least
    *cutoff* similar to it. Each compound then joins its most similar center.

    No list of all neighbor pairs is kept, so memory stays flat however many rows there are.
    """
    n = len(fps)
    tiles = _tiles(n)
    counts = fps.counts.astype(np.float32)
    excluded = ~fps.valid.copy()
    centers: list[int] = []
    steps = len(tiles) * (len(tiles) + 1) // 2 + len(tiles)
    step = 0
    for i, (a0, a1) in enumerate(tiles):
        check(cancel)
        candidates = a0 + np.flatnonzero(~excluded[a0:a1])
        new: list[int] = []
        if len(candidates):
            bits = fps.unpacked(a0, a1)[candidates - a0]
            hits = at_least(
                bits @ bits.T, counts[candidates, None], counts[None, candidates], metric, cutoff
            )
            gone = np.zeros(len(candidates), dtype=np.bool_)
            for j in range(len(candidates)):  # in order: a center excludes those after it
                if not gone[j]:
                    new.append(int(candidates[j]))
                    gone |= hits[j]
        centers.extend(new)
        if new:
            center_bits = _rows_unpacked(fps, new)
            for b0, b1 in tiles[i:]:
                check(cancel)
                block = fps.unpacked(b0, b1)
                hit = at_least(
                    center_bits @ block.T, counts[new, None], counts[None, b0:b1], metric, cutoff
                )
                excluded[b0:b1] |= hit.any(axis=0)
                step += 1
                _report(progress, step, steps)
        else:
            step += len(tiles) - i
            _report(progress, step, steps)
    labels = _nearest_center(fps, np.asarray(centers, dtype=np.int64), metric, cancel)
    _report(progress, steps, steps)
    return finish(labels, centers)


def _rows_unpacked(fps: Fingerprints, rows) -> np.ndarray:
    bits = np.unpackbits(fps.packed[rows], axis=1, count=fps.kind.bits)
    return bits.astype(np.float32)


def _nearest_center(
    fps: Fingerprints, centers: np.ndarray, metric: str, cancel: CancelToken | None
) -> np.ndarray:
    """Per valid row, the index (into *centers*) of its most similar center; ties go to the
    earlier center, and a center is its own."""
    n = len(fps)
    labels = np.full(n, -1, dtype=np.int64)
    if not len(centers):
        return labels
    best = np.full(n, -1.0)
    center_tiles = _tiles(len(centers))
    for a0, a1 in _tiles(n):
        block = fps.unpacked(a0, a1)
        for c0, c1 in center_tiles:
            check(cancel)
            chosen = centers[c0:c1]
            sim = from_counts(
                block @ _rows_unpacked(fps, chosen).T,
                fps.counts[a0:a1, None],
                fps.counts[None, chosen],
                metric,
            )
            top = sim.argmax(axis=1)
            value = sim[np.arange(a1 - a0), top]
            better = value > best[a0:a1]
            best[a0:a1][better] = value[better]
            labels[a0:a1][better] = c0 + top[better]
    labels[centers] = np.arange(len(centers))
    labels[~fps.valid] = -1
    return labels


# -- Jarvis-Patrick ----------------------------------------------------------------------------
def nearest_lists(
    fps: Fingerprints,
    k: int,
    metric: str = "tanimoto",
    *,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> np.ndarray:
    """Each row's *k* nearest neighbors, itself first, as a rows × k array (-1 pads a row
    with fewer valid neighbors, and fills an invalid row). Ties go to the earlier row."""
    n = len(fps)
    k = max(1, min(k, n))
    tiles = _tiles(n)
    valid = fps.valid
    out = np.full((n, k), -1, dtype=np.int64)
    out[valid, 0] = np.flatnonzero(valid)
    others = k - 1
    if not others:
        return out
    counts = fps.counts.astype(np.float32)
    best = np.full((n, others), -1, dtype=np.int64)  # keys: higher is nearer
    steps = len(tiles) * (len(tiles) + 1) // 2
    step = 0
    for i, (a0, a1) in enumerate(tiles):
        block = fps.unpacked(a0, a1)
        for b0, b1 in tiles[i:]:  # each pair of tiles once, for the rows of both
            check(cancel)
            common = block @ fps.unpacked(b0, b1).T
            _offer(best, common, a0, b0, counts, valid, metric)
            if b0 != a0:
                _offer(best, np.ascontiguousarray(common.T), b0, a0, counts, valid, metric)
            step += 1
            _report(progress, step, steps)
    shift = np.int64(1) << 32
    out[:, 1:] = np.where(best >= 0, shift - 1 - (best % shift), -1)
    out[~valid] = -1
    return out


def _offer(
    best: np.ndarray,
    common: np.ndarray,
    a0: int,
    b0: int,
    counts: np.ndarray,
    valid: np.ndarray,
    metric: str,
) -> None:
    """Merge the columns of *common* (rows from *a0*, columns from *b0*) into the rows' lists
    in *best*. A float32 estimate picks the candidates; exact keys are made for those only."""
    m, width = common.shape
    others = best.shape[1]
    shift = np.int64(1) << 32
    rough = _rough(common, counts[a0 : a0 + m, None], counts[None, b0 : b0 + width], metric)
    rough[:, ~valid[b0 : b0 + width]] = -1.0
    if a0 == b0:  # itself is listed first, not here
        rough[np.arange(m), np.arange(m)] = -1.0
    if width > others:
        floor = np.partition(rough, -others, axis=1)[:, -others]
    else:
        floor = rough.min(axis=1)
    r, c = np.nonzero((rough >= floor[:, None] - 1e-4) & (rough >= 0))
    sim = from_counts(common[r, c], counts[a0 + r], counts[b0 + c], metric)
    keys = (sim * LEVELS).astype(np.int64) * shift + (shift - 1 - (b0 + c))
    mine = best[a0 : a0 + m]
    held = mine >= 0
    best[a0 : a0 + m] = _top_per_row(
        np.concatenate([np.nonzero(held)[0], r]), np.concatenate([mine[held], keys]), m, others
    )


def _rough(common: np.ndarray, a: np.ndarray, b: np.ndarray, metric: str) -> np.ndarray:
    """Similarity in float32, for picking candidates only (0 where undefined)."""
    if metric == "tanimoto":
        below = a + b - common
    elif metric == "dice":
        common, below = 2 * common, a + b
    elif metric == "cosine":
        below = np.sqrt(a * b)
    else:
        raise ValueError(f"unknown similarity metric: {metric!r}")
    return np.divide(common, below, out=np.zeros_like(common), where=below > 0)


def _top_per_row(rows: np.ndarray, keys: np.ndarray, m: int, k: int) -> np.ndarray:
    """The *k* highest *keys* of each of *m* rows, highest first, as an m × k array (-1 pads)."""
    order = np.lexsort((-keys, rows))
    rows, keys = rows[order], keys[order]
    starts = np.searchsorted(rows, np.arange(m))
    rank = np.arange(len(rows)) - starts[rows]
    keep = rank < k
    out = np.full((m, k), -1, dtype=np.int64)
    out[rows[keep], rank[keep]] = keys[keep]
    return out


def jarvis_patrick(
    fps: Fingerprints,
    k: int = 16,
    shared: int = 10,
    metric: str = "tanimoto",
    *,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> Clusters:
    """Jarvis-Patrick (Jarvis and Patrick 1973): two compounds join when each is among the
    other's *k* nearest neighbors and their lists share at least *shared* compounds. A
    compound is its own first neighbor, and the shared count includes the two compounds
    themselves; the defaults (16 and 10) are Daylight jarpat's. Clusters are the connected
    groups; the center is the member with the most links."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    lists = nearest_lists(fps, k, metric, progress=progress, cancel=cancel)
    n = len(fps)
    i = np.repeat(np.arange(n), lists.shape[1] - 1)
    j = lists[:, 1:].ravel()
    keep = (j >= 0) & (i < j)  # each pair once; mutual membership is checked next
    i, j = i[keep], j[keep]
    linked = np.zeros(len(i), dtype=np.bool_)
    chunk = max(1, 20_000_000 // lists.shape[1] ** 2)  # pairs × k × k comparisons at a time
    for start in range(0, len(i), chunk):
        check(cancel)
        a, b = i[start : start + chunk], j[start : start + chunk]
        la, lb = lists[a], lists[b]
        mutual = (lb == a[:, None]).any(axis=1)
        common = ((la[:, :, None] == lb[:, None, :]) & (la[:, :, None] >= 0)).sum(axis=(1, 2))
        linked[start : start + chunk] = mutual & (common >= shared)
    i, j = i[linked], j[linked]
    graph = coo_matrix((np.ones(len(i), dtype=np.int8), (i, j)), shape=(n, n)).tocsr()
    _count, labels = connected_components(graph, directed=False)
    labels = np.where(fps.valid, labels, -1).astype(np.int64)
    degree = np.bincount(i, minlength=n) + np.bincount(j, minlength=n)
    return finish(labels, _most_linked(labels, degree))


def _most_linked(labels: np.ndarray, degree: np.ndarray) -> list[int]:
    """Per cluster, the member with the highest *degree* (ties: the first row)."""
    rows = np.flatnonzero(labels >= 0)
    order = rows[np.lexsort((rows, -degree[rows], labels[rows]))]
    first = np.r_[True, labels[order][1:] != labels[order][:-1]]
    return order[first].tolist()


# -- DBSCAN ------------------------------------------------------------------------------------
def dbscan_fingerprints(
    fps: Fingerprints,
    cutoff: float = 0.6,
    min_samples: int = 5,
    metric: str = "tanimoto",
    *,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> Clusters:
    """DBSCAN (Ester et al. 1996) with similarity ≥ *cutoff* as the neighborhood: a compound
    with at least *min_samples* compounds in its neighborhood (itself included) is a core
    point; core points within reach of each other form a cluster, and a compound that is not
    core joins the cluster of its first core neighbor. The center is the core member with the
    most neighbors."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components

    indptr, indices = neighbors(fps, cutoff, metric, progress=progress, cancel=cancel)
    n = len(fps)
    degree = np.diff(indptr)
    core = fps.valid & (degree + 1 >= min_samples)
    source = np.repeat(np.arange(n), degree)
    both = core[source] & core[indices]
    graph = csr_matrix(
        (np.ones(int(both.sum()), dtype=np.int8), (source[both], indices[both])), shape=(n, n)
    )
    _count, components = connected_components(graph, directed=False)
    labels = np.where(core, components, -1).astype(np.int64)
    border = np.flatnonzero(fps.valid & ~core & (degree > 0))
    for row in border.tolist():
        near = indices[indptr[row] : indptr[row + 1]]
        cores = near[core[near]]
        if len(cores):
            labels[row] = labels[cores[0]]
    labels = singletons_for_noise(labels, fps.valid)
    score = np.where(core, degree, -1)  # a core member before any other
    return finish(labels, _most_linked(labels, score))


def dbscan_matrix(
    x: np.ndarray, rows: np.ndarray, n: int, eps: float = 0.5, min_samples: int = 5
) -> Clusters:
    """DBSCAN on the features *x* of input *rows* (of *n*), Euclidean within *eps*."""
    from sklearn.cluster import DBSCAN

    x = np.asarray(x, dtype=np.float64)
    _check_features(x, rows)
    found = DBSCAN(eps=eps, min_samples=min_samples).fit(x).labels_.astype(np.int64)
    return _from_matrix_labels(x, rows, n, found)


# -- HDBSCAN -----------------------------------------------------------------------------------
def hdbscan_matrix(x: np.ndarray, rows: np.ndarray, n: int, min_cluster_size: int = 5) -> Clusters:
    """HDBSCAN (Campello et al. 2013) on the features *x* of input *rows* (of *n*)."""
    from sklearn.cluster import HDBSCAN

    x = np.asarray(x, dtype=np.float64)
    _check_features(x, rows)
    found = HDBSCAN(min_cluster_size=min_cluster_size, copy=True).fit(x).labels_.astype(np.int64)
    return _from_matrix_labels(x, rows, n, found)


def hdbscan_fingerprints(
    fps: Fingerprints,
    min_cluster_size: int = 5,
    metric: str = "tanimoto",
    *,
    cancel: CancelToken | None = None,
) -> Clusters:
    """HDBSCAN on fingerprint distances (1 − similarity); the full distance matrix is held, so
    it is limited to ``clustering.MAX_HIERARCHICAL`` rows. The center is the medoid."""
    from sklearn.cluster import HDBSCAN

    rows = np.flatnonzero(fps.valid)
    check_dense(len(rows), "HDBSCAN on fingerprints")
    if len(rows) < 2:
        raise ValueError("HDBSCAN needs at least 2 structures.")
    sim = dense_similarity(fps.take(rows), metric)
    check(cancel)
    distance = 1.0 - sim
    np.fill_diagonal(distance, 0.0)
    model = HDBSCAN(min_cluster_size=min_cluster_size, metric="precomputed", copy=False)
    found = model.fit(distance).labels_.astype(np.int64)
    found = singletons_for_noise(found, np.ones(len(rows), dtype=np.bool_))
    full = np.full(len(fps), -1, dtype=np.int64)
    full[rows] = found
    return finish(full, medoids(sim, found, rows))


def _check_features(x: np.ndarray, rows: np.ndarray) -> None:
    if len(rows) < 2:
        raise ValueError(f"Clustering needs at least 2 complete rows (there are {len(rows)}).")
    if not x.shape[1]:
        raise ValueError("The chosen columns do not vary.")


def _from_matrix_labels(x: np.ndarray, rows: np.ndarray, n: int, found: np.ndarray) -> Clusters:
    found = singletons_for_noise(found, np.ones(len(rows), dtype=np.bool_))
    full = np.full(n, -1, dtype=np.int64)
    full[rows] = found
    return finish(full, nearest_means(x, found, rows))
