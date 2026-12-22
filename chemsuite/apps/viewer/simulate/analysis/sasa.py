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

"""Solvent-accessible surface area by Shrake & Rupley (J. Mol. Biol. 1973, 79, 351), frame by
frame (MD_ANALYSIS_PLAN, T3).

Each atom is a sphere of its van der Waals radius plus the probe's (1.4 Å, a water). Its
surface carries :data:`POINTS` points spread evenly by the golden-section spiral, and its area
is the share of points no other atom's sphere covers, times the sphere's area. Only the atoms
asked for are measured, against every atom given as the surroundings (the whole complex, or
the set alone).

The radii are Bondi's (J. Phys. Chem. 1964, 68, 441), typed from the paper's table:
:data:`BONDI`, 1.80 Å for an element it does not list. The neighbors within reach are found by
a k-d tree; the points are tested by a numba kernel, the atoms in parallel.

Qt-free: numpy, scipy and numba.
"""

from __future__ import annotations

from functools import cache

import numba
import numpy as np
from scipy.spatial import cKDTree

from chemsuite.core.jobs import check

POINTS = 960
PROBE = 1.4
#: Bondi's van der Waals radii (Å) by atomic number
BONDI = {1: 1.20, 2: 1.40, 3: 1.82, 6: 1.70, 7: 1.55, 8: 1.52, 9: 1.47, 10: 1.54, 11: 2.27,
         12: 1.73, 14: 2.10, 15: 1.80, 16: 1.80, 17: 1.75, 18: 1.88, 19: 2.75, 28: 1.63,
         29: 1.40, 30: 1.39, 31: 1.87, 33: 1.85, 34: 1.90, 35: 1.85, 36: 2.02, 46: 1.63,
         47: 1.72, 48: 1.58, 49: 1.93, 50: 2.17, 52: 2.06, 53: 1.98, 54: 2.16, 78: 1.72,
         79: 1.66, 80: 1.55, 81: 1.96, 82: 2.02, 92: 1.86}  # fmt: skip
OTHER = 1.80


def radii(elements: np.ndarray) -> np.ndarray:
    """Each atom's Bondi radius (Å)."""
    return np.array([BONDI.get(int(z), OTHER) for z in np.asarray(elements)], np.float64)


@cache
def sphere(n: int = POINTS) -> np.ndarray:
    """*n* points spread evenly over the unit sphere (the golden-section spiral)."""
    k = np.arange(n, dtype=np.float64)
    offset = 2.0 / n
    y = k * offset - 1.0 + offset / 2.0
    r = np.sqrt(1.0 - y * y)
    phi = k * np.pi * (3.0 - np.sqrt(5.0))
    return np.column_stack([np.cos(phi) * r, y, np.sin(phi) * r])


@numba.njit(cache=True)
def _neighbors(xyz, reach, a, b, row, targets):  # pragma: no cover - compiled
    """Each target's overlapping neighbors, the nearest first: CSR starts and atoms."""
    n = len(targets)
    counts = np.zeros(n + 1, np.int64)
    within = np.zeros(len(a), np.bool_)
    for k in range(len(a)):
        i, j = a[k], b[k]
        dx, dy, dz = xyz[i, 0] - xyz[j, 0], xyz[i, 1] - xyz[j, 1], xyz[i, 2] - xyz[j, 2]
        reach2 = (reach[i] + reach[j]) ** 2
        if dx * dx + dy * dy + dz * dz < reach2:
            within[k] = True
            if row[i] >= 0:
                counts[row[i] + 1] += 1
            if row[j] >= 0:
                counts[row[j] + 1] += 1
    starts = np.cumsum(counts)
    fill = starts[:-1].copy()
    out = np.empty(starts[-1], np.int64)
    for k in range(len(a)):
        if within[k]:
            i, j = a[k], b[k]
            if row[i] >= 0:
                out[fill[row[i]]] = j
                fill[row[i]] += 1
            if row[j] >= 0:
                out[fill[row[j]]] = i
                fill[row[j]] += 1
    for t in range(n):  # nearest first (insertion sort: a few dozen each)
        first, last = starts[t], starts[t + 1]
        i = targets[t]
        dist = np.empty(last - first)
        for k in range(first, last):
            j = out[k]
            dist[k - first] = ((xyz[i, 0] - xyz[j, 0]) ** 2 + (xyz[i, 1] - xyz[j, 1]) ** 2
                               + (xyz[i, 2] - xyz[j, 2]) ** 2)  # fmt: skip
        for k in range(1, last - first):
            d, j, m = dist[k], out[first + k], k - 1
            while m >= 0 and dist[m] > d:
                dist[m + 1] = dist[m]
                out[first + m + 1] = out[first + m]
                m -= 1
            dist[m + 1] = d
            out[first + m + 1] = j
    return starts, out


@numba.njit(parallel=True, cache=True)
def _areas(xyz, reach, targets, starts, neighbors, points):  # pragma: no cover - compiled
    out = np.zeros(len(targets))
    n_points = len(points)
    for t in numba.prange(len(targets)):
        i = targets[t]
        ri = reach[i]
        first, last = starts[t], starts[t + 1]
        m = last - first
        # the neighbors relative to atom i, and their reach squared, kept close together
        near = np.empty((m, 4))
        for k in range(m):
            j = neighbors[first + k]
            near[k, 0] = xyz[j, 0] - xyz[i, 0]
            near[k, 1] = xyz[j, 1] - xyz[i, 1]
            near[k, 2] = xyz[j, 2] - xyz[i, 2]
            near[k, 3] = reach[j] * reach[j]
        free = 0
        hint = 0  # the neighbor that covered the last point is tried first
        for p in range(n_points):
            px, py, pz = ri * points[p, 0], ri * points[p, 1], ri * points[p, 2]
            covered = False
            if m:
                dx, dy, dz = px - near[hint, 0], py - near[hint, 1], pz - near[hint, 2]
                covered = dx * dx + dy * dy + dz * dz < near[hint, 3]
            if not covered:
                for k in range(m):
                    dx, dy, dz = px - near[k, 0], py - near[k, 1], pz - near[k, 2]
                    if dx * dx + dy * dy + dz * dz < near[k, 3]:
                        covered = True
                        hint = k
                        break
            if not covered:
                free += 1
        out[t] = 4.0 * np.pi * ri * ri * free / n_points
    return out


def areas(
    xyz: np.ndarray,
    elements: np.ndarray,
    targets: np.ndarray,
    around: np.ndarray | None = None,
    *,
    points: int = POINTS,
    probe: float = PROBE,
) -> np.ndarray:
    """The accessible area (Å²) of each atom of *targets* in one frame *xyz* ``(n, 3)``, the
    atoms *around* (indices; every atom by default; the targets always) covering it."""
    xyz = np.ascontiguousarray(xyz, np.float64)
    targets = np.asarray(targets, np.int64)
    around = np.arange(len(xyz)) if around is None else np.asarray(around, np.int64)
    around = np.union1d(around, targets)
    reach = radii(elements) + probe
    if not len(targets):
        return np.zeros(0)
    widest = 2.0 * float(reach[around].max())
    pairs = cKDTree(xyz[around]).query_pairs(widest, output_type="ndarray")
    row = np.full(len(xyz), -1, np.int64)
    row[targets] = np.arange(len(targets))
    starts, js = _neighbors(xyz, reach, around[pairs[:, 0]], around[pairs[:, 1]], row,
                            targets)  # fmt: skip
    return _areas(xyz, reach, targets, starts, js, sphere(points))


def areas_over(
    frames: np.ndarray,
    elements: np.ndarray,
    targets: np.ndarray,
    around: np.ndarray | None = None,
    progress=None,
    cancel=None,
) -> np.ndarray:
    """:func:`areas` of *targets* in each of *frames* ``(k, n, 3)``: ``(k, len(targets))``."""
    out = np.zeros((len(frames), len(targets)))
    for f, xyz in enumerate(frames):
        check(cancel)
        if progress is not None:
            progress(f, len(frames))
        out[f] = areas(xyz, elements, targets, around)
    return out
