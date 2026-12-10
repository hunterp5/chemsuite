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
"""A map's contour at a level, around the selection, as a mesh owning no atom.

The block of grid around the points is contoured with the surfaces' surface nets
(:func:`~chemsuite.macromolecule.look.surface.surface_nets`), in grid index units, and each
vertex is taken to Å by the map's :attr:`~.grid.Map.to_world`. That map may shear (a skewed
cell) or, in principle, mirror; surface nets wind their triangles in index space, so a mirror
would turn them inward, and they are reversed when its determinant is negative. Normals are
taken from the triangles in Å (never from the grid's gradient, which is right only for square
voxels). The block is then carved to the points' *radius* for a round cut.

A negative contour (a difference map's) is the contour of the negated map at the negated level,
so its triangles face out of the negative blob as a positive one's do.
"""

from __future__ import annotations

import numpy as np

from ..look import mesh as meshes
from ..look.surface import surface_nets, vertex_normals
from .grid import Map

#: a vertex's owner: none, so the view's hover cannot light the density
NO_OWNER = -1
#: grid nodes contoured at once at most; a larger block is refused, not drawn
MAX_NODES = 16_000_000


class TooLarge(ValueError):
    """The block to contour holds more than :data:`MAX_NODES` grid nodes."""


def contour(
    found: Map,
    level: float,
    around: np.ndarray | None = None,
    radius: float = 0.0,
    negative: bool = False,
) -> meshes.Mesh:
    """The contour of *found* at *level* (the map's own units; see :meth:`Map.level`), within
    *radius* Å of the points *around*, or over the whole map when *around* is None. With
    *negative*, the contour of the values below *level* instead (for a difference map's
    negative contour, *level* is below the mean)."""
    if around is None:
        low, high = found.whole()
    else:
        around = np.asarray(around, np.float64).reshape(-1, 3)
        if not len(around):
            return meshes.Mesh.empty()
        low, high = found.box(around, radius)
    nodes = int(np.prod(np.maximum(high - low, 0)))
    if nodes > MAX_NODES:
        raise TooLarge(f"{nodes:,} grid nodes is more than {MAX_NODES:,} at once")
    values, low = found.block(low, high)
    if min(values.shape) < 2:
        return meshes.Mesh.empty()
    if negative:
        vertices, quads = surface_nets(-values, -level)
    else:
        vertices, quads = surface_nets(values, level)
    if not len(vertices):
        return meshes.Mesh.empty()
    triangles = np.concatenate([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
    if np.linalg.det(found.to_world[:3, :3]) < 0:
        triangles = triangles[:, ::-1]
    positions = found.world(vertices + low)
    out = np.empty((len(positions), meshes.VERTEX_FLOATS), np.float32)
    out[:, :3] = positions
    out[:, 3:] = vertex_normals(positions, triangles)
    made = meshes.Mesh(
        out, np.ascontiguousarray(triangles, np.uint32), np.full(len(out), NO_OWNER, np.int64)
    )
    return made if around is None else meshes.carve(made, around, radius)
