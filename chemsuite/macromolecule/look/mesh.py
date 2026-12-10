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
"""Triangle meshes the protein view draws (cartoons, surfaces, pharmacophores), and their look.

Every vertex belongs to an *owner*: a residue for a cartoon, an atom for a surface. Colours
and flags are given per owner and gathered per vertex (:func:`look`), so a selection or colour
change rebuilds no mesh.

Besides the meshes built from a structure there are the shapes drawn in a pocket:
:func:`dashes` (an interaction), :func:`spheres` (an icosphere each, a pharmacophore's features
and exclusion volumes) and :func:`cones` (a feature's direction), and :func:`tubes` (the edges
of a simulation's periodic box).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

VERTEX_FLOATS = 6  # x y z nx ny nz
LOOK_FLOATS = 5  # r g b a flags


@dataclass(frozen=True)
class Mesh:
    vertices: np.ndarray  # float32 (v, 6): position, unit normal
    triangles: np.ndarray  # uint32 (t, 3), counter-clockwise seen from outside
    owner: np.ndarray  # int64 (v,): residue or atom index of each vertex

    @classmethod
    def empty(cls) -> Mesh:
        return cls(
            np.zeros((0, VERTEX_FLOATS), np.float32),
            np.zeros((0, 3), np.uint32),
            np.zeros(0, np.int64),
        )

    @property
    def positions(self) -> np.ndarray:
        return self.vertices[:, :3]

    @property
    def normals(self) -> np.ndarray:
        return self.vertices[:, 3:]

    def __len__(self) -> int:
        return len(self.vertices)


def join(meshes: list[Mesh]) -> Mesh:
    meshes = [m for m in meshes if len(m)]
    if not meshes:
        return Mesh.empty()
    offsets = np.cumsum([0] + [len(m) for m in meshes[:-1]])
    return Mesh(
        np.concatenate([m.vertices for m in meshes]),
        np.concatenate([m.triangles + np.uint32(o) for m, o in zip(meshes, offsets, strict=True)]),
        np.concatenate([m.owner for m in meshes]),
    )


#: the most vertices a chunk can index with 16-bit indices
SHORT_INDICES = 65535


@dataclass(frozen=True)
class Chunk:
    """Part of a mesh small enough for 16-bit indices: which of the mesh's vertices it uses,
    and its triangles numbered within those."""

    vertex_map: np.ndarray  # int64 (k,), k <= the limit: the mesh's vertex for each
    triangles: np.ndarray  # uint16 (t, 3); or (t, 2), the lines of a wire frame


def chunks(
    mesh: Mesh, limit: int = SHORT_INDICES, indices: np.ndarray | None = None
) -> list[Chunk]:
    """The mesh cut into chunks of at most ``limit`` vertices each, for GPUs without 32-bit
    indices. Together the chunks hold every triangle once, though not in the mesh's order
    (the view tests depth, so the order of triangles does not change the picture).

    Meshes are built piece by piece (a cartoon's segments, a surface's grid cells), so a
    triangle's vertices are close in number. Triangles are put in buckets by their lowest
    vertex, ``limit // 2`` vertex numbers to a bucket: a triangle spanning fewer than that
    reaches at most into the next bucket, so each bucket's vertices fit in one chunk. The rare
    triangle that spans more (a cap closing a long tube) goes with others like it, ``limit //
    3`` triangles to a chunk. Any mesh can so be drawn. *indices* in place of the triangles
    chunks other primitives over the mesh's vertices (its :func:`edges`, as lines).
    """
    tri = np.asarray(mesh.triangles if indices is None else indices, np.int64)
    if not len(tri):
        return []
    width = max(limit // 2, 1)
    lo, hi = tri.min(axis=1), tri.max(axis=1)
    narrow = hi - lo < width
    out = []
    near = tri[narrow]
    bucket = lo[narrow] // width
    order = np.argsort(bucket, kind="stable")
    near, bucket = near[order], bucket[order]
    breaks = np.flatnonzero(np.diff(bucket)) + 1
    for part in np.split(near, breaks):
        if len(part):
            out.append(_chunk(part))
    wide = tri[~narrow]
    step = max(limit // 3, 1)
    for first in range(0, len(wide), step):
        out.append(_chunk(wide[first : first + step]))
    return out


def _chunk(triangles: np.ndarray) -> Chunk:
    vertices, numbered = np.unique(triangles, return_inverse=True)
    return Chunk(vertices, numbered.reshape(triangles.shape).astype(np.uint16))


def look(mesh: Mesh, colours: np.ndarray, flags: np.ndarray) -> np.ndarray:
    """Per vertex ``r g b a flags`` from per-owner colours (k, 4) and flags (k,)."""
    if len(colours) != len(flags):  # (an empty mesh may come with no colors)
        out = np.empty((len(mesh), LOOK_FLOATS), np.float32)
        out[:, :4] = colours[mesh.owner]
        out[:, 4] = flags[mesh.owner]
        return out
    # one gather of each owner's whole row: four times faster than gathering colors and flags
    # apart, which counts on every selection change for a cartoon of a million vertices
    table = np.empty((len(colours), LOOK_FLOATS), np.float32)
    table[:, :4] = colours
    table[:, 4] = flags
    return np.take(table, mesh.owner, axis=0)


def open_edges(mesh: Mesh) -> int:
    """How many edges are used by other than exactly two triangles (0: watertight)."""
    t = mesh.triangles.astype(np.int64)
    edges = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    edges.sort(axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    return int((counts != 2).sum())


def edges(mesh: Mesh) -> np.ndarray:
    """Every edge of the mesh once, as vertex pairs (uint32 (e, 2)): a wire-frame drawing."""
    t = mesh.triangles.astype(np.int64)
    if not len(t):
        return np.zeros((0, 2), np.uint32)
    pairs = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    pairs.sort(axis=1)
    n = np.int64(max(len(mesh), 1))
    keys = np.unique(pairs[:, 0] * n + pairs[:, 1])
    return np.stack([keys // n, keys % n], axis=1).astype(np.uint32)


#: the dots of a dotted surface: one per this many Å of surface, each this big
DOT_SPACING = 0.7
DOT_RADIUS = 0.09
_OCTAHEDRON = np.array(
    [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], np.float32
)
_OCTAHEDRON_FACES = np.array(
    [[0, 2, 4], [2, 1, 4], [1, 3, 4], [3, 0, 4], [2, 0, 5], [1, 2, 5], [3, 1, 5], [0, 3, 5]],
    np.int64,
)


def dots(mesh: Mesh, spacing: float = DOT_SPACING, radius: float = DOT_RADIUS) -> Mesh:
    """The mesh as dots: a small octahedron at about one vertex per *spacing* Å (the first
    vertex in each cube of that size), each owned as its vertex was."""
    return dotted(mesh, spacing, radius)[0]


def dotted(
    mesh: Mesh, spacing: float = DOT_SPACING, radius: float = DOT_RADIUS
) -> tuple[Mesh, np.ndarray]:
    """:func:`dots`, and for each of its vertices the mesh's vertex it stands for."""
    if not len(mesh):
        return Mesh.empty(), np.zeros(0, np.int64)
    cells = np.floor(mesh.positions / spacing).astype(np.int64)
    _, chosen = np.unique(cells, axis=0, return_index=True)
    chosen.sort()
    centres = mesh.positions[chosen]
    k = len(chosen)
    positions = centres[:, None, :] + radius * _OCTAHEDRON[None]
    normals = np.broadcast_to(_OCTAHEDRON[None], (k, 6, 3))
    vertices = np.concatenate([positions, normals], axis=2).reshape(-1, VERTEX_FLOATS)
    triangles = (_OCTAHEDRON_FACES[None] + 6 * np.arange(k)[:, None, None]).reshape(-1, 3)
    source = np.repeat(chosen, 6)
    made = Mesh(vertices.astype(np.float32), triangles.astype(np.uint32), mesh.owner[source])
    return made, source


def carve(mesh: Mesh, points: np.ndarray, distance: float) -> Mesh:
    """The part of the mesh within *distance* Å of any of *points*: the triangles whose three
    vertices all are, with only the vertices they use (an empty mesh when there are none)."""
    return carved(mesh, points, distance)[0]


def carved(mesh: Mesh, points: np.ndarray, distance: float) -> tuple[Mesh, np.ndarray]:
    """:func:`carve`, and for each vertex kept its index in the mesh."""
    points = np.asarray(points, np.float64).reshape(-1, 3)
    if not len(mesh) or not len(points):
        return Mesh.empty(), np.zeros(0, np.int64)
    from scipy.spatial import cKDTree

    near, _ = cKDTree(points).query(mesh.positions, distance_upper_bound=distance)
    keep = np.isfinite(near)
    t = mesh.triangles.astype(np.int64)
    kept = t[keep[t].all(axis=1)]
    if not len(kept):
        return Mesh.empty(), np.zeros(0, np.int64)
    used, numbered = np.unique(kept, return_inverse=True)
    triangles = numbered.reshape(-1, 3).astype(np.uint32)
    return Mesh(mesh.vertices[used], triangles, mesh.owner[used]), used


DASH = 0.25  # Å of tube, then a gap
GAP = 0.2
DASH_RADIUS = 0.05
_DASH_SIDES = 6


def dashes(starts: np.ndarray, ends: np.ndarray, radius: float = DASH_RADIUS) -> Mesh:
    """Dashed lines from ``starts`` to ``ends`` (k, 3) as thin open tubes; a vertex's owner is
    its line's index. The dashes are centred, so a line looks the same from either end."""
    starts = np.asarray(starts, np.float64).reshape(-1, 3)
    ends = np.asarray(ends, np.float64).reshape(-1, 3)
    if not len(starts):
        return Mesh.empty()
    axis = ends - starts
    length = np.linalg.norm(axis, axis=1)
    count = np.maximum(1, np.floor((length + GAP) / (DASH + GAP))).astype(np.int64)
    line = np.repeat(np.arange(len(starts)), count)
    k = np.arange(count.sum()) - np.repeat(np.cumsum(count) - count, count)
    used = count * DASH + (count - 1) * GAP
    first = (length - np.minimum(used, length)) / 2
    unit = axis / np.maximum(length, 1e-9)[:, None]
    begin = first[line] + k * (DASH + GAP)
    stop = np.minimum(begin + DASH, length[line])
    a = starts[line] + unit[line] * begin[:, None]
    b = starts[line] + unit[line] * stop[:, None]
    return _tubes(a, b, unit[line], line, radius)


def tubes(starts: np.ndarray, ends: np.ndarray, radius: float) -> Mesh:
    """Solid lines from ``starts`` to ``ends`` (k, 3) as thin open tubes; a vertex's owner is
    its line's index. A line with no length is left out."""
    starts = np.asarray(starts, np.float64).reshape(-1, 3)
    ends = np.asarray(ends, np.float64).reshape(-1, 3)
    axis = ends - starts
    length = np.linalg.norm(axis, axis=1)
    keep = np.flatnonzero(length > 1e-9)
    if not len(keep):
        return Mesh.empty()
    unit = axis[keep] / length[keep, None]
    return _tubes(starts[keep], ends[keep], unit, keep, radius)


def _tubes(a: np.ndarray, b: np.ndarray, d: np.ndarray, line: np.ndarray, radius: float) -> Mesh:
    """A tube from each of *a* to *b* (k, 3) along the unit *d*, owned by *line* (k,)."""
    # a ring of sides around each end, on two axes perpendicular to the line
    helper = np.where(np.abs(d[:, :1]) < 0.9, [[1.0, 0.0, 0.0]], [[0.0, 1.0, 0.0]])
    u = np.cross(d, helper)
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    v = np.cross(d, u)
    angles = np.linspace(0.0, 2 * np.pi, _DASH_SIDES, endpoint=False)
    ring = np.cos(angles)[None, :, None] * u[:, None] + np.sin(angles)[None, :, None] * v[:, None]
    n = len(a)
    positions = np.concatenate([a[:, None] + radius * ring, b[:, None] + radius * ring], axis=1)
    normals = np.concatenate([ring, ring], axis=1)
    vertices = np.concatenate([positions, normals], axis=2).reshape(-1, VERTEX_FLOATS)
    s = _DASH_SIDES
    j = np.arange(s)
    nxt = (j + 1) % s
    quad = np.stack([np.stack([j, nxt, s + nxt], 1), np.stack([j, s + nxt, s + j], 1)], 1)
    triangles = (quad.reshape(-1, 3)[None] + (2 * s * np.arange(n))[:, None, None]).reshape(-1, 3)
    return Mesh(
        vertices.astype(np.float32),
        triangles.astype(np.uint32),
        np.repeat(line, 2 * s).astype(np.int64),
    )


#: how often an icosphere's faces are split in four (0: 20 triangles, 1: 80, 2: 320)
SPHERE_DIVISIONS = 2
_PHI = (1.0 + 5.0**0.5) / 2.0


@lru_cache(maxsize=8)
def unit_sphere(divisions: int = SPHERE_DIVISIONS) -> tuple[np.ndarray, np.ndarray]:
    """A unit icosphere about the origin: its vertices (v, 3), each one its own normal, and its
    triangles (t, 3), counter-clockwise seen from outside. An icosahedron split *divisions*
    times, every new vertex pushed out onto the sphere, so the triangles stay even — which a
    sphere of latitudes and longitudes does not.
    """
    points = np.array(
        [[-1, _PHI, 0], [1, _PHI, 0], [-1, -_PHI, 0], [1, -_PHI, 0],
         [0, -1, _PHI], [0, 1, _PHI], [0, -1, -_PHI], [0, 1, -_PHI],
         [_PHI, 0, -1], [_PHI, 0, 1], [-_PHI, 0, -1], [-_PHI, 0, 1]],
        float,
    )  # fmt: skip
    faces = np.array(
        [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11],
         [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
         [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9],
         [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]],
        np.int64,
    )  # fmt: skip
    points /= np.linalg.norm(points, axis=1, keepdims=True)
    for _ in range(max(0, divisions)):
        points, faces = _split(points, faces)
    points.setflags(write=False)  # the cache hands the same arrays out again
    faces.setflags(write=False)
    return points, faces


def _split(points: np.ndarray, faces: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Every triangle split in four, the new vertices on the unit sphere (each edge's midpoint
    made once, so the surface stays closed)."""
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    edges = np.sort(edges, axis=1)
    unique, numbered = np.unique(edges, axis=0, return_inverse=True)
    middles = points[unique[:, 0]] + points[unique[:, 1]]
    middles /= np.linalg.norm(middles, axis=1, keepdims=True)
    out = np.concatenate([points, middles])
    n = len(faces)
    a, b, c = faces[:, 0], faces[:, 1], faces[:, 2]
    ab = numbered[:n] + len(points)
    bc = numbered[n : 2 * n] + len(points)
    ca = numbered[2 * n :] + len(points)
    made = np.concatenate(
        [np.stack([a, ab, ca], axis=1), np.stack([ab, b, bc], axis=1),
         np.stack([ca, bc, c], axis=1), np.stack([ab, bc, ca], axis=1)]
    )  # fmt: skip
    return out, made


def spheres(centers: np.ndarray, radii: np.ndarray, divisions: int = SPHERE_DIVISIONS) -> Mesh:
    """A sphere at each of *centers* (k, 3) with *radii* (k,): one icosphere per center, a
    vertex's owner its center's index."""
    centers = np.asarray(centers, np.float64).reshape(-1, 3)
    radii = np.asarray(radii, np.float64).reshape(-1)
    if not len(centers):
        return Mesh.empty()
    points, faces = unit_sphere(divisions)
    k, v = len(centers), len(points)
    positions = centers[:, None, :] + radii[:, None, None] * points[None]
    normals = np.broadcast_to(points[None], (k, v, 3))
    vertices = np.concatenate([positions, normals], axis=2).reshape(-1, VERTEX_FLOATS)
    triangles = (faces[None] + (v * np.arange(k))[:, None, None]).reshape(-1, 3)
    return Mesh(
        vertices.astype(np.float32),
        triangles.astype(np.uint32),
        np.repeat(np.arange(k), v).astype(np.int64),
    )


#: how many sides a cone's ring has
CONE_SIDES = 12


def cones(bases: np.ndarray, tips: np.ndarray, radii: np.ndarray, sides: int = CONE_SIDES) -> Mesh:
    """A closed cone from each of *bases* (k, 3) to the matching tip, *radii* (k,) wide at the
    base: a direction drawn in the pocket. A vertex's owner is its cone's index; a cone whose
    tip sits on its base is left out, so it cannot have no direction to stand on.
    """
    bases = np.asarray(bases, np.float64).reshape(-1, 3)
    tips = np.asarray(tips, np.float64).reshape(-1, 3)
    radii = np.asarray(radii, np.float64).reshape(-1)
    axis = tips - bases
    length = np.linalg.norm(axis, axis=1)
    keep = np.flatnonzero(length > 1e-9)
    if not len(keep):
        return Mesh.empty()
    bases, tips, radii, length = bases[keep], tips[keep], radii[keep], length[keep]
    d = axis[keep] / length[:, None]
    helper = np.where(np.abs(d[:, :1]) < 0.9, [[1.0, 0.0, 0.0]], [[0.0, 1.0, 0.0]])
    u = np.cross(d, helper)
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    v = np.cross(d, u)
    angles = np.linspace(0.0, 2 * np.pi, sides, endpoint=False)
    ring = np.cos(angles)[None, :, None] * u[:, None] + np.sin(angles)[None, :, None] * v[:, None]
    rim = bases[:, None] + radii[:, None, None] * ring
    # the slope's normal: perpendicular to the line from a rim point to the tip
    slope = length[:, None, None] * ring + radii[:, None, None] * d[:, None]
    slope /= np.linalg.norm(slope, axis=2, keepdims=True)
    k = len(keep)
    down = np.broadcast_to(-d[:, None], (k, sides, 3))
    positions = np.concatenate([rim, tips[:, None], rim, bases[:, None]], axis=1)
    normals = np.concatenate([slope, d[:, None], down, -d[:, None]], axis=1)
    vertices = np.concatenate([positions, normals], axis=2).reshape(-1, VERTEX_FLOATS)
    j = np.arange(sides)
    nxt = (j + 1) % sides
    tip, rim_cap, middle = sides, sides + 1, 2 * sides + 1
    side_faces = np.stack([j, nxt, np.full(sides, tip)], axis=1)
    cap_faces = np.stack([np.full(sides, middle), rim_cap + nxt, rim_cap + j], axis=1)
    faces = np.concatenate([side_faces, cap_faces])
    per = 2 * sides + 2
    triangles = (faces[None] + (per * np.arange(k))[:, None, None]).reshape(-1, 3)
    return Mesh(
        vertices.astype(np.float32),
        triangles.astype(np.uint32),
        np.repeat(keep, per).astype(np.int64),
    )
