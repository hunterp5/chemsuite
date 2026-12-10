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

"""A simulation's periodic box, drawn as the edges of its cell.

OpenMM keeps any box as three vectors in reduced form (a along x, b in the xy plane), which
describe a slanted brick. That brick repeats the system, but it is not the shape the box was
built as: a rhombic dodecahedron's vectors make a brick with the dodecahedron's volume and none
of its faces. The cell drawn is the lattice's Wigner-Seitz cell instead — every point nearer the
center than any of its images — which for the three shapes ``addSolvent`` builds is the cube,
the rhombic dodecahedron or the truncated octahedron itself, and which is exactly the region the
solvent fills once each molecule is put at its image nearest the center
(``simulate.periodic.nearest_images``).

The edges are thin solid tubes owning no atom (:data:`NO_OWNER`), so hovering never lights them.
"""

from __future__ import annotations

import itertools

import numpy as np
from scipy.spatial import ConvexHull, Voronoi

from . import mesh as meshes

#: a vertex's owner: none, so the view's hover cannot light the box
NO_OWNER = -1
#: Å: how thick an edge is drawn
EDGE_RADIUS = 0.12
#: the box's color (r, g, b)
COLOR = (0.55, 0.62, 0.70)
#: faces whose normals differ by less than this are one face (their shared edge is not drawn)
_SAME_FACE = 1e-6


def edges(vectors: np.ndarray) -> np.ndarray:
    """The edges of the Wigner-Seitz cell of the lattice *vectors* (3, 3), about the origin, as
    (k, 2, 3): 12 for a cube, 24 for a rhombic dodecahedron, 36 for a truncated octahedron."""
    box = np.asarray(vectors, np.float64).reshape(3, 3)
    if abs(np.linalg.det(box)) < 1e-9:
        return np.zeros((0, 2, 3))
    shifts = np.array(list(itertools.product((-2, -1, 0, 1, 2), repeat=3)), np.float64)
    points = shifts @ box
    centre = int(np.flatnonzero(~shifts.any(axis=1))[0])
    found = Voronoi(points)
    region = found.regions[found.point_region[centre]]
    corners = found.vertices[region]
    hull = ConvexHull(corners)
    planes = hull.equations  # (f, 4): each triangle's outward normal and offset
    pairs: dict[tuple[int, int], list[int]] = {}
    for face, triangle in enumerate(hull.simplices):
        for i, j in ((0, 1), (1, 2), (0, 2)):
            key = tuple(sorted((int(triangle[i]), int(triangle[j]))))
            pairs.setdefault(key, []).append(face)
    out = []
    for (i, j), faces in pairs.items():
        # an edge of the cell lies between two triangles of different faces
        if len(faces) == 2 and np.abs(planes[faces[0]] - planes[faces[1]]).max() > _SAME_FACE:
            out.append((corners[i], corners[j]))
    return np.array(out, np.float64).reshape(-1, 2, 3)


def drawn(
    vectors: np.ndarray, center: np.ndarray, transform: np.ndarray | None = None
) -> tuple[meshes.Mesh, np.ndarray]:
    """The cell of *vectors* about *center* (the system's frame), put through the 4×4
    *transform* into the view's, as tubes and their look (one row per vertex)."""
    lines = edges(vectors) + np.asarray(center, np.float64)
    if transform is not None and len(lines):
        flat = lines.reshape(-1, 3) @ transform[:3, :3].T + transform[:3, 3]
        lines = flat.reshape(-1, 2, 3)
    made = meshes.tubes(lines[:, 0], lines[:, 1], EDGE_RADIUS)
    unowned = meshes.Mesh(made.vertices, made.triangles, np.full(len(made), NO_OWNER, np.int64))
    look = np.zeros((len(unowned), meshes.LOOK_FLOATS), np.float32)
    look[:, :3] = COLOR
    look[:, 3] = 1.0
    return unowned, look
