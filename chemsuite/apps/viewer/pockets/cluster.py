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
"""Alpha spheres grouped into pockets: spheres whose centers lie within *join* Å of each other
are in the same pocket.

This is single linkage, so a channel of spheres joins its two ends, which is what a groove
should do. A cluster of fewer than *fewest* spheres is dropped: it is a dent, not somewhere a
ligand could sit.

**There was a second pass here and it was wrong.** It joined two clusters that shared half of
the smaller one's lining atoms, meaning to put one cavity back together when a narrow waist
split it. Measured on 3HTB, 1ATP and 6OIM (2026-12-23), it welded the protein's whole surface
into a single pocket of 135 to 316 lining residues, because a surface covered continuously by
3-6 Å spheres has neighbors that share most of their lining everywhere, not only across a
waist. With it gone the same structures give pockets of 19 to 38 lining residues and the
ligand's own site at rank 1 to 3. Whatever replaces it must be judged on a protein, not on a
pair of clusters: `docs/POCKET_PLAN.md`.

**What replaced it** is :func:`merge_touching`, a second pass over the spheres themselves
rather than over the lining: two clusters are joined when *touches* pairs of their spheres lie
within *rejoin* Å of each other, which asks the two to face each other across a waist rather
than merely to abut somewhere. It is off unless :attr:`~.model.Options.rejoin` says otherwise,
and what it is worth is measured on the 48 of `docs/pockets/p0-review.md`, never on a pair of
clusters.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree


def _components(size: int, pairs: np.ndarray) -> np.ndarray:
    """Which component each of *size* things is in, given the (p, 2) pairs that join them."""
    if not size:
        return np.zeros(0, dtype=np.int64)
    if not len(pairs):
        return np.arange(size, dtype=np.int64)
    ones = np.ones(len(pairs))
    graph = coo_matrix((ones, (pairs[:, 0], pairs[:, 1])), shape=(size, size))
    _, labels = connected_components(graph, directed=False)
    return np.asarray(labels, dtype=np.int64)


def _grouped(labels: np.ndarray) -> list[np.ndarray]:
    """The indices of each label, the labels in increasing order."""
    order = np.argsort(labels, kind="stable")
    sorted_labels = labels[order]
    cuts = np.flatnonzero(np.diff(sorted_labels)) + 1
    return [np.sort(part) for part in np.split(order, cuts) if len(part)]


def by_distance(xyz: np.ndarray, join: float) -> list[np.ndarray]:
    """The sphere centers *xyz* (m, 3) in single-linkage clusters at *join* Å: the sphere
    indices of each, as arrays."""
    points = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    if not len(points):
        return []
    found = cKDTree(points).query_pairs(join, output_type="ndarray")
    return _grouped(_components(len(points), np.asarray(found, dtype=np.int64).reshape(-1, 2)))


def merge_touching(
    xyz: np.ndarray,
    clusters: list[np.ndarray],
    rejoin: float,
    touches: int,
    under: int = 0,
) -> list[np.ndarray]:
    """The *clusters* of the sphere centers *xyz* (m, 3) with those that face each other
    joined: two are joined when at least *touches* pairs of their spheres lie within *rejoin* Å.

    This is the second pass, and *touches* is the whole of what keeps it from welding the
    surface together: two patches of surface that merely abut have a few sphere pairs across
    the seam, while the two halves of a cavity split by a narrow waist have many. With *under*
    above zero, only a pair in which one cluster holds fewer than *under* spheres is joined —
    the pieces a waist cut off, never two pockets that both stand on their own.

    Joining is transitive: a run of pieces each facing the next comes back as one cluster, and
    *under* is read on the sizes the pass was given rather than on what it has built, so a chain
    of small pieces may come to more than *under*. Measured on the 48 that is what puts a cut
    cavity back together; what it costs is the **swallowed** column of `pocket_bench.py sweep`.

    Every pocket's sphere indices come back increasing, and the pockets in a fixed order, so
    that a run is the same on every machine.
    """
    if rejoin <= 0.0 or touches < 1 or len(clusters) < 2:
        return clusters
    points = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    label = np.full(len(points), -1, dtype=np.int64)
    for which, part in enumerate(clusters):
        label[part] = which
    found = np.asarray(cKDTree(points).query_pairs(rejoin, output_type="ndarray")).reshape(-1, 2)
    if not len(found):
        return clusters
    left, right = label[found[:, 0]], label[found[:, 1]]
    across = (left >= 0) & (right >= 0) & (left != right)
    if not across.any():
        return clusters
    low = np.minimum(left[across], right[across])
    high = np.maximum(left[across], right[across])
    seams, pairs = np.unique(np.stack([low, high], axis=1), axis=0, return_counts=True)
    joined = pairs >= touches
    if under > 0:
        sizes = np.array([len(part) for part in clusters], dtype=np.int64)
        joined &= np.minimum(sizes[seams[:, 0]], sizes[seams[:, 1]]) < under
    if not joined.any():
        return clusters
    labels = _components(len(clusters), seams[joined])
    return [
        np.sort(np.concatenate([clusters[which] for which in group])) for group in _grouped(labels)
    ]


def pockets_of(
    spheres,
    join: float,
    fewest: int,
    stop: Callable[[], None] | None = None,
    rejoin: float = 0.0,
    touches: int = 1,
    under: int = 0,
) -> list[np.ndarray]:
    """The *spheres* (:class:`~.alpha.Spheres`) grouped into pockets: the sphere indices of
    each, largest first, with those of fewer than *fewest* spheres dropped.

    *rejoin*, *touches* and *under* are the second pass (:func:`merge_touching`), which runs
    before the floor is applied — putting a cut cavity back together is only worth anything if
    the pieces have not been dropped first.
    """
    if not len(spheres):
        return []
    if stop is not None:
        stop()
    clusters = by_distance(spheres.xyz, join)
    if stop is not None:
        stop()
    clusters = merge_touching(spheres.xyz, clusters, rejoin, touches, under)
    if stop is not None:
        stop()
    kept = [part for part in clusters if len(part) >= fewest]
    # largest first, and by the first sphere of each where two are the same size, so that the
    # order is the same on every machine
    kept.sort(key=lambda part: (-len(part), int(part[0])))
    return kept
