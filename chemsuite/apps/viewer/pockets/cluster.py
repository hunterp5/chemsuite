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


def pockets_of(
    spheres,
    join: float,
    fewest: int,
    stop: Callable[[], None] | None = None,
) -> list[np.ndarray]:
    """The *spheres* (:class:`~.alpha.Spheres`) grouped into pockets: the sphere indices of
    each, largest first, with those of fewer than *fewest* spheres dropped."""
    if not len(spheres):
        return []
    if stop is not None:
        stop()
    clusters = by_distance(spheres.xyz, join)
    if stop is not None:
        stop()
    kept = [part for part in clusters if len(part) >= fewest]
    # largest first, and by the first sphere of each where two are the same size, so that the
    # order is the same on every machine
    kept.sort(key=lambda part: (-len(part), int(part[0])))
    return kept
