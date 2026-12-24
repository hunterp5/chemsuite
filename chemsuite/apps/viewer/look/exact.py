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
"""The exact boundary of a union of spheres, and the surfaces that are built on it.

A grid can only say roughly where a surface runs. :class:`Spheres` says exactly: for a point,
how far it is from the boundary of a union of spheres and where its nearest point of that
boundary is. The nearest point lies on one of the spheres, on a circle where two of them meet,
or at a corner where three do, and it is inside no other sphere; each is tried (after Quan &
Stamm, "Mathematical analysis and calculation of molecular surfaces", J. Comput. Phys. 2016).

:func:`project` is what :mod:`.surface` builds on. The grid gives a mesh whose vertices are
near the surface and whose shape is right; every vertex is then moved onto the true surface
and takes the true normal there, for all three distance-field kinds:

- **vdW** and **SAS** are the boundary itself (the atoms' radii, grown by the probe for SAS):
  a vertex moves to its nearest point of the boundary;
- **SES** lies the probe's radius inside the SAS boundary, so a vertex moves to its nearest
  point of that boundary and then back in by the probe, along the normal there. The same step
  gives the convex patches and the reentrant ones, because a reentrant point's nearest point
  of the SAS is the center of the probe resting against it.

The normal at a point of the boundary is the way to it, and nothing else will do. On a crease,
where two spheres meet, each of them gives a normal of its own and neither is the surface's,
and that crease is what the reentrant part of the SES is made of: read from the sphere, a
vertex in a cleft slides along the surface onto a convex cap and leaves the saddle bare.

Qt-free: numpy, scipy and numba.
"""

from __future__ import annotations

import numba
import numpy as np
from scipy.spatial import cKDTree

#: a sphere may touch a point of the boundary: how far inside counts as buried
EPS = 1e-7
#: a vertex whose nearest point of the boundary is not *depth* away, by more than TOLERANCE
#: (Å), was not on the surface to begin with and does not land on it either: it is placed
#: again, from where it landed, up to PASSES times in all
PASSES = 3
TOLERANCE = 0.01


@numba.njit(cache=True)
def _buried(q, centers, radii, near):
    for a in near:
        dx, dy, dz = q[0] - centers[a, 0], q[1] - centers[a, 1], q[2] - centers[a, 2]
        r = radii[a] - EPS
        if dx * dx + dy * dy + dz * dz < r * r:
            return True
    return False


@numba.njit(cache=True)
def _corners(centers, radii, starts, neighbors):
    """Where three spheres meet, in no other: (k, 3)."""
    out = []
    for i in range(len(centers)):
        near = neighbors[starts[i] : starts[i + 1]]
        for j in near:
            if j <= i:
                continue
            ex = centers[j] - centers[i]
            d = np.sqrt((ex * ex).sum())
            if d >= radii[i] + radii[j] or d < 1e-6:
                continue
            ex = ex / d
            for k in near:
                if k <= j:
                    continue
                w = centers[k] - centers[i]
                m = (ex * w).sum()
                ey = w - m * ex
                n = np.sqrt((ey * ey).sum())
                if n < 1e-9:
                    continue
                ey = ey / n
                x = (radii[i] ** 2 - radii[j] ** 2 + d * d) / (2 * d)
                y = (radii[i] ** 2 - radii[k] ** 2 + m * m + n * n - 2 * m * x) / (2 * n)
                h = radii[i] ** 2 - x * x - y * y
                if h < 0:
                    continue
                ez = np.cross(ex, ey)
                for sign in (-1.0, 1.0):
                    q = centers[i] + x * ex + y * ey + sign * np.sqrt(h) * ez
                    if not _buried(q, centers, radii, near):
                        out.append((q[0], q[1], q[2]))
    return out


@numba.njit(cache=True)
def _by_spheres(p, x, near, best, foot, centers, radii):
    """Improves point *p* by the spheres of its neighbors: the nearest point of each, kept
    when no other sphere buries it."""
    for i in near:
        v = x - centers[i]
        d = np.sqrt((v * v).sum())
        if d > 1e-9 and abs(radii[i] - d) < best[p]:
            q = centers[i] + v * (radii[i] / d)
            if not _buried(q, centers, radii, near):
                best[p], foot[p] = abs(radii[i] - d), q


@numba.njit(cache=True)
def _by_circles(p, x, near, best, foot, centers, radii):
    """Improves point *p* by the circles where two of its neighbors meet.

    A circle on spheres *i* and *j* lies on both, so no point of it is nearer to *x* than
    either sphere's own nearest point: a sphere already further off than *best* rules out
    every circle on it. The spheres have run first, so *best* is usually the answer by now
    and that test throws out almost every pair, which is what keeps this loop off the clock.
    """
    for i in near:
        vi = x - centers[i]
        if abs(radii[i] - np.sqrt((vi * vi).sum())) >= best[p]:
            continue
        for j in near:
            if j <= i:
                continue
            vj = x - centers[j]
            if abs(radii[j] - np.sqrt((vj * vj).sum())) >= best[p]:
                continue
            axis = centers[j] - centers[i]
            d = np.sqrt((axis * axis).sum())
            if d >= radii[i] + radii[j] or d <= abs(radii[i] - radii[j]) or d < 1e-6:
                continue
            axis = axis / d
            t = (radii[i] ** 2 - radii[j] ** 2 + d * d) / (2 * d)
            ring = np.sqrt(max(radii[i] ** 2 - t * t, 0.0))
            middle = centers[i] + t * axis
            v = x - middle
            along = (v * axis).sum()
            if abs(along) >= best[p]:
                continue
            side = v - along * axis
            off = np.sqrt((side * side).sum())
            if off < 1e-9:  # on the axis every point of the circle is as near: try four
                helper = np.zeros(3)
                helper[1 if abs(axis[0]) > 0.9 else 0] = 1.0
                one = np.cross(axis, helper)
                one = one / np.sqrt((one * one).sum())
                two = np.cross(axis, one)
                tries = ((one, 1.0), (one, -1.0), (two, 1.0), (two, -1.0))
            else:
                side = side / off
                tries = ((side, 1.0), (side, 1.0), (side, 1.0), (side, 1.0))
            far = np.sqrt(along * along + (ring - off) ** 2)
            if far >= best[p]:
                continue
            for way, sign in tries:
                q = middle + sign * ring * way
                if not _buried(q, centers, radii, near):
                    best[p], foot[p] = far, q
                    break


@numba.njit(cache=True, parallel=True)
def _nearest(points, best, foot, centers, radii, starts, neighbors):
    """Improves *best*, each point's distance to the surface so far, and its *foot* there, by
    the spheres and then the circles of its neighbors."""
    for p in numba.prange(len(points)):
        x = points[p]
        near = neighbors[starts[p] : starts[p + 1]]
        _by_spheres(p, x, near, best, foot, centers, radii)
        _by_circles(p, x, near, best, foot, centers, radii)


def _lists(tree: cKDTree, points: np.ndarray, reach: float) -> tuple[np.ndarray, np.ndarray]:
    found = tree.query_ball_point(points, reach, workers=-1)
    starts = np.concatenate([[0], np.cumsum([len(f) for f in found])]).astype(np.int64)
    flat = np.concatenate([np.asarray(f, np.int64) for f in found]) if starts[-1] else starts[:0]
    return starts, flat


class Spheres:
    """The union of spheres *centers*, *radii*: how far points are from its boundary."""

    def __init__(self, centers: np.ndarray, radii: np.ndarray) -> None:
        self.centers, self.radii = centers.astype(np.float64), radii.astype(np.float64)
        self.tree, self.most = cKDTree(self.centers), float(radii.max())
        lists = _lists(self.tree, self.centers, 2 * self.most)
        corners = _corners(self.centers, self.radii, *lists)
        self.corners = cKDTree(np.array(corners)) if corners else None

    def distance(self, points: np.ndarray, bound: float = 3.0) -> tuple[np.ndarray, np.ndarray]:
        """The distance to the boundary, negative outside, and the nearest point of it; for
        points within *bound* of it (else infinite)."""
        points = points.astype(np.float64)
        best = np.full(len(points), bound)
        foot = np.full(points.shape, np.nan)
        if self.corners is not None:
            far, which = self.corners.query(points, distance_upper_bound=bound, workers=-1)
            hit = np.isfinite(far)
            best[hit], foot[hit] = far[hit], self.corners.data[which[hit]]
        # a foot within *bound* of the point can be buried only by spheres this near
        starts, near = _lists(self.tree, points, self.most + bound)
        _nearest(points, best, foot, self.centers, self.radii, starts, near)
        best[np.isnan(foot[:, 0])] = np.inf
        rows = np.repeat(np.arange(len(points)), np.diff(starts))
        apart = np.linalg.norm(points[rows] - self.centers[near], axis=1) - self.radii[near]
        inside = np.zeros(len(points), bool)
        inside[rows[apart < 0]] = True
        return np.where(inside, best, -best), foot


def _place(
    points: np.ndarray, spheres: Spheres, depth: float, bound: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """*points* moved onto the surface, their normals there, and how far each one's nearest
    point of the boundary was. A point the boundary does not reach within *bound*, or that
    lies exactly on it so that there is no way to read, keeps where it was and is given a
    normal of zero."""
    signed, foot = spheres.distance(points, bound)
    way = foot - points
    far = np.linalg.norm(way, axis=1)
    placed = np.isfinite(foot).all(axis=1) & (far > 1e-9)
    normals = np.zeros(points.shape)
    # the way out: toward the boundary from inside it, away from it from outside
    normals[placed] = (np.sign(signed)[:, None] * way / np.maximum(far, 1e-12)[:, None])[placed]
    return np.where(placed[:, None], foot - depth * normals, points), normals, far


def project(
    positions: np.ndarray,
    centers: np.ndarray,
    radii: np.ndarray,
    depth: float,
    slack: float,
) -> tuple[np.ndarray, np.ndarray]:
    """*positions*, from the grid, moved onto the exact surface, and its normals there.

    The surface is the boundary of the spheres *centers*, *radii*, less *depth* along its
    outward normal (the probe's radius for the SES; zero for the vdW and SAS kinds). The
    normal at a point is the way to its nearest point of the boundary, which is the one place
    this can be read from: on a crease, where two spheres meet, the spheres themselves give
    two different answers and neither is the surface's. That crease is where the reentrant
    part of the SES comes from, so it is not a corner case but half the surface.

    The vdW and SAS kinds are the boundary itself and are placed in one go. The SES is not,
    where the probe's surface cuts itself: a vertex the grid left in one of those cusps lands
    beside the surface rather than on it, and is placed again (:data:`PASSES`). A vertex the
    surface does not reach within *slack* keeps where the grid put it, with a normal of zero,
    and the caller leaves it alone.
    """
    positions = np.asarray(positions, np.float64)
    spheres = Spheres(centers, radii)
    bound = depth + slack
    out, normals, far = _place(positions, spheres, depth, bound)
    for _ in range(PASSES - 1 if depth else 0):
        again = np.flatnonzero((np.abs(far - depth) > TOLERANCE) & (normals != 0).any(axis=1))
        if not len(again):
            break
        moved, turned, far[again] = _place(out[again], spheres, depth, bound)
        placed = (turned != 0).any(axis=1)
        out[again[placed]] = moved[placed]
        normals[again[placed]] = turned[placed]
    return out, normals
