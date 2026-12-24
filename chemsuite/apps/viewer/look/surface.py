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
"""Molecular surfaces, contoured with surface nets: four kinds.

- **SES** (solvent excluded, Connolly's molecular surface; the default): where a probe sphere
  rolling over the atoms cannot reach. On a grid, the solvent-accessible inside is found, and
  the SES is the set of points at least the probe radius from the solvent outside it (the
  Euclidean distance transform; EDTSurf's method, Xu & Zhang, PLoS ONE 2009).
- **SAS** (solvent accessible): the atoms' radii grown by the probe's, where its center can go.
- **vdW**: the union of the atoms' van der Waals spheres.
- **Blob** (Gaussian): each atom adds a Gaussian whose level set at :data:`LEVEL` lies at its
  van der Waals radius plus :data:`PADDING`, so neighbors blend into a smooth skin, as in
  VMD's QuickSurf. Atoms are splatted onto a grid and blurred with one Gaussian per radius.

The vdW and SAS kinds are signed distance fields, ``min(|x - c| - r)`` over the atoms: per
radius, the distance transform's feature map finds each grid point's nearest atom, and the
distance to that atom's true center is exact, so there is no loop over atoms.

Surface nets put one vertex in each grid cell the surface crosses, at the mean of the
crossings on its edges, and one quad across every grid edge that crosses; the grid is padded,
so the surface is closed. *Smoothing* (Taubin's lambda-mu filter, which does not shrink) takes
the grid's terraces off the distance-field kinds. Each vertex's owner is its nearest atom, so
the surface takes the atoms' colors and selection.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

from chemsuite.chem.molview.elements import vdw_radii

from ..structure.model import Structure
from . import blocks, exact
from .mesh import VERTEX_FLOATS, Mesh

SES, SAS, VDW, BLOB = "ses", "sas", "vdw", "blob"
KINDS = {
    SES: "Molecular (SES)",
    SAS: "Solvent Accessible (SAS)",
    VDW: "Van der Waals",
    BLOB: "Gaussian",
}
#: grid spacing (Å) of each quality for the distance-field kinds; the blob's is 1.2 times it
QUALITIES = {"coarse": 0.8, "normal": 0.5, "fine": 0.35, "very fine": 0.25, "ultra": 0.15}
#: what a new surface is made at: a pocket is small enough to be worth the finest detail,
#: a whole protein is not
POCKET_QUALITY = "very fine"
#: Taubin passes of each smoothing setting
SMOOTHING = {"off": 0, "low": 4, "high": 16}
PROBE = 1.4  # water
PROBES = (1.0, 1.2, 1.4, 1.6, 2.0)

LEVEL = 0.3
PADDING = 0.3
#: grid spacing (Å) of the blob, widened for big boxes so the grid stays under MAX_VOXELS
SPACING = 0.6
MAX_VOXELS = 12_000_000
#: the distance-field kinds are contoured a block at a time (:mod:`.blocks`), so the whole
#: grid is never held and this is no longer what memory allows: it is a guard against a
#: spacing and a box that together make no sense, and is far past the largest protein at the
#: finest quality. Before 2026-12-23 it was 8 million, and it silently coarsened Fine to
#: 0.43 Å on a large protein.
MAX_FIELD_VOXELS = 400_000_000
#: a Gaussian's sigma for an atom of radius r: its LEVEL contour at r
_SIGMA_PER_RADIUS = 1.0 / np.sqrt(2.0 * np.log(1.0 / LEVEL))
#: Taubin's weights: a smoothing step, then an inflating one slightly larger
_LAMBDA, _MU = 0.5, -0.53


@dataclass(frozen=True)
class SurfaceOptions:
    """How a surface is made: its *kind*, the *probe* radius (Å; SES and SAS), the grid's
    *quality* and the *smoothing* (keys of :data:`QUALITIES` and :data:`SMOOTHING`)."""

    kind: str = SES
    probe: float = PROBE
    quality: str = "normal"
    smoothing: str = "low"

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(f"unknown surface kind: {self.kind!r}")
        if not 0.5 <= self.probe <= 3.0:
            raise ValueError("the probe radius must be between 0.5 and 3 Å")
        if self.quality not in QUALITIES:
            raise ValueError(f"unknown surface quality: {self.quality!r}")
        if self.smoothing not in SMOOTHING:
            raise ValueError(f"unknown smoothing: {self.smoothing!r}")

    @property
    def spacing(self) -> float:
        step = QUALITIES[self.quality]
        return step * SPACING / QUALITIES["normal"] if self.kind == BLOB else step

    def state(self) -> dict:
        return {
            "kind": self.kind,
            "probe": self.probe,
            "quality": self.quality,
            "smoothing": self.smoothing,
        }

    @classmethod
    def from_state(cls, state: object) -> SurfaceOptions:
        """Options read back from :meth:`state`; anything missing or wrong is a Blob, as every
        surface was before there were kinds."""
        if not isinstance(state, dict):
            return BLOB_OPTIONS
        try:
            return cls(
                kind=str(state.get("kind", BLOB)),
                probe=float(state.get("probe", PROBE)),
                quality=str(state.get("quality", "normal")),
                smoothing=str(state.get("smoothing", "low")),
            )
        except (TypeError, ValueError):
            return BLOB_OPTIONS


DEFAULT_OPTIONS = SurfaceOptions()
BLOB_OPTIONS = SurfaceOptions(kind=BLOB)


def build(
    structure: Structure,
    atoms: np.ndarray,
    model: int = 0,
    options: SurfaceOptions = BLOB_OPTIONS,
    cut: Callable[[Mesh], Mesh] | None = None,
    stop: Callable[[], None] | None = None,
) -> Mesh:
    """The surface of ``atoms`` (indices), owned by those atoms.

    *cut* keeps a part of it (:func:`.mesh.carve`, for a pocket's wall). It is applied to the
    mesh the grid gives, before each vertex is placed exactly, because a pocket keeps about an
    eighth of the grid's vertices and only those kept are worth placing.

    *stop* is called once a block (:mod:`.blocks`) and may raise to cancel the build; the
    Gaussian kind is built in one piece and does not ask.
    """
    atoms = np.asarray(atoms, np.int64)
    if not len(atoms):
        return Mesh.empty()
    centers = structure.xyz(model)[atoms].astype(np.float64)
    vdw = vdw_radii(structure.element[atoms]).astype(np.float64)
    if options.kind == BLOB:
        density, origin, step = _density(centers, vdw + PADDING, options.spacing)
        vertices, quads = surface_nets(density, LEVEL)
        if not len(vertices):
            return Mesh.empty()
        gradient = np.stack(
            [map_coordinates(g, vertices.T, order=1, mode="nearest") for g in np.gradient(density)],
            axis=1,
        )
        normals = -gradient / np.maximum(np.linalg.norm(gradient, axis=1, keepdims=True), 1e-9)
        positions = origin + vertices * step
        triangles = _triangles(quads)
    else:
        origin, step, vertices, quads = _contoured(centers, vdw, options, stop)
        if not len(vertices):
            return Mesh.empty()
        triangles = _triangles(quads)
        positions = smooth(origin + vertices * step, triangles, SMOOTHING[options.smoothing])
        normals = vertex_normals(positions, triangles)
    mesh = _owned(positions, normals, triangles, centers, atoms)
    if cut is not None:
        mesh = cut(mesh)
    if options.kind == BLOB or not len(mesh):
        return mesh
    return _placed(mesh, centers, vdw, options, step)


def _contoured(
    centers: np.ndarray,
    vdw: np.ndarray,
    options: SurfaceOptions,
    stop: Callable[[], None] | None,
) -> tuple[np.ndarray, float, np.ndarray, np.ndarray]:
    """``(origin, step, vertices, quads)`` of the contour of the distance-field kinds,
    contoured a block at a time so that a fine grid need not fit in memory."""
    grown = vdw + (0.0 if options.kind == VDW else options.probe)
    reach = float(grown.max()) + 3 * options.spacing
    origin, step, shape = _grid(centers, reach, options.spacing, MAX_FIELD_VOXELS)
    level = _level(options)
    far = float(grown.max()) + options.probe + 2 * step
    tree = cKDTree(centers)

    def piece(low: np.ndarray, high: np.ndarray) -> tuple[np.ndarray, ...] | None:
        # the empty space around a protein is most of its box and holds no surface at all
        corner = origin + low * step
        middle = corner + (high - low - 1) * step / 2
        if tree.query(middle)[0] > far + float(np.linalg.norm((high - low) * step)) / 2:
            return None
        return nets(_field(centers, grown, options, origin, step, low, high), level)

    vertices, quads = blocks.contoured(shape, piece, _margin(options, step), stop)
    return origin, step, vertices, quads


def _owned(
    positions: np.ndarray,
    normals: np.ndarray,
    triangles: np.ndarray,
    centers: np.ndarray,
    atoms: np.ndarray,
) -> Mesh:
    """One mesh of the pieces the grid gives, each vertex owned by its nearest atom."""
    _, nearest = cKDTree(centers).query(positions)
    out = np.empty((len(positions), VERTEX_FLOATS), np.float32)
    out[:, :3] = positions
    out[:, 3:] = normals
    return Mesh(out, triangles, atoms[nearest])


def _placed(
    mesh: Mesh, centers: np.ndarray, vdw: np.ndarray, options: SurfaceOptions, step: float
) -> Mesh:
    """*mesh*, from the grid, with every vertex moved onto the exact surface and given its
    true normal there (:func:`.exact.project`). A vertex the exact surface does not reach
    keeps where the grid put it.

    A crease has two true normals and the grid gives it one vertex, shared by the faces of
    both sides, so for some of them the exact normal faces away from the face it lights.
    Those vertices keep the mesh's own normal, the average of their faces, which is what
    shading a shared vertex wants; splitting them is phase 5 of the plan.
    """
    grown = vdw + (0.0 if options.kind == VDW else options.probe)
    depth = options.probe if options.kind == SES else 0.0
    moved, exact_normals = exact.project(
        mesh.positions.astype(np.float64), centers, grown, depth, 2 * step + 1.0
    )
    placed = (exact_normals != 0).any(axis=1)
    positions = np.where(placed[:, None], moved, mesh.positions)
    own = vertex_normals(positions, mesh.triangles)
    facing = placed & (np.einsum("ij,ij->i", exact_normals, own) > 0)
    vertices = np.empty_like(mesh.vertices)
    vertices[:, :3] = positions
    vertices[:, 3:] = np.where(facing[:, None], exact_normals, own)
    return Mesh(vertices, mesh.triangles, mesh.owner)


def _triangles(quads: np.ndarray) -> np.ndarray:
    return np.concatenate([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]]).astype(np.uint32)


def _grid(
    centers: np.ndarray, reach: float, spacing: float, limit: int
) -> tuple[np.ndarray, float, np.ndarray]:
    """``(origin, step, shape)`` of a grid over *centers* with *reach* to spare, at *spacing*
    unless that would pass *limit* voxels."""
    low = centers.min(axis=0) - reach
    size = centers.max(axis=0) + reach - low
    step = max(spacing, float(np.cbrt(np.prod(size) / limit)))
    shape = np.ceil(size / step).astype(int) + 1
    return low, step, shape


def _level(options: SurfaceOptions) -> float:
    """The value :func:`_field` is above inside the surface."""
    return options.probe if options.kind == SES else 0.0


def _margin(options: SurfaceOptions, step: float) -> int:
    """How many grid points past its own cells a block needs for its values to be right. The
    SES reads the grid as far as the probe's radius away; the rest read only their own
    point, and need the one point that makes their cells whole."""
    if options.kind != SES:
        return 2
    return int(np.ceil(options.probe / step)) + 3


def _field(
    centers: np.ndarray,
    grown: np.ndarray,
    options: SurfaceOptions,
    origin: np.ndarray,
    step: float,
    low: np.ndarray,
    high: np.ndarray,
) -> np.ndarray:
    """The field at the grid points ``low <= index < high``, above :func:`_level` inside the
    surface (the negated signed distance for vdW and SAS; for SES, the distance to the
    solvent). *grown* are the radii the probe is already added to."""
    signed = _signed_distance(centers, grown, origin, step, low, high)
    if options.kind != SES:
        return -signed
    inside = signed < 0
    if inside.all():  # no solvent in this block to measure from, and so no surface either
        return np.full(signed.shape, np.float32(options.probe + 1.0))
    # each inside point's distance to the solvent: to its nearest outside grid point, less
    # how far that point lies beyond the SAS (known exactly), so the SES does not sit half a
    # grid step out. The SES is where this passes the probe radius; outside, the (negative)
    # distance to the SAS keeps the field going.
    distance, index = distance_transform_edt(inside, sampling=step, return_indices=True)
    beyond = signed[index[0], index[1], index[2]]
    del index
    depth = (distance - np.where(inside, beyond, 0.0)).astype(np.float32)
    return np.where(inside, depth, -signed)


def _signed_distance(
    centers: np.ndarray,
    radii: np.ndarray,
    origin: np.ndarray,
    step: float,
    low: np.ndarray,
    high: np.ndarray,
) -> np.ndarray:
    """``min(|x - c| - r)`` over the atoms at the grid points ``low <= index < high`` of the
    grid that starts at *origin* and steps by *step* (negative inside a sphere).

    Each radius's atoms are worked on in the box they span plus a margin, and no more of that
    box than can reach these points: beyond the margin they are more than three grid steps
    away, so they cannot be the nearest surface there, and a rare radius (sulfur, a metal)
    costs only its own small box. A point's coordinate is worked out from *origin* and its
    place in the whole grid, never from a block's own corner, so that two blocks give one
    cell the same value.
    """
    low, high = np.asarray(low, np.int64), np.asarray(high, np.int64)
    out = np.full(tuple(int(n) for n in high - low), np.inf, np.float32)
    voxel = np.round((centers - origin) / step).astype(np.int64)
    rounded = np.round(radii / 0.05) * 0.05
    for radius in np.unique(rounded):
        members = np.flatnonzero(rounded == radius)
        margin = int(np.ceil(radius / step)) + 3
        start = np.maximum(voxel[members].min(axis=0) - margin, low - margin)
        end = np.minimum(voxel[members].max(axis=0) + margin + 1, high + margin)
        there = _nearest_surface(centers, members, voxel, radius, origin, step, start, end)
        if there is None:
            continue
        here = np.maximum(low, start), np.minimum(high, end)
        if (here[1] <= here[0]).any():
            continue
        mine = tuple(slice(int(a - b), int(c - b)) for a, c, b in zip(*here, low, strict=True))
        box = tuple(slice(int(a - b), int(c - b)) for a, c, b in zip(*here, start, strict=True))
        np.minimum(out[mine], there[box], out=out[mine])
    _refine(out, centers, rounded, origin, step, low)
    return out


def _nearest_surface(
    centers: np.ndarray,
    members: np.ndarray,
    voxel: np.ndarray,
    radius: float,
    origin: np.ndarray,
    step: float,
    start: np.ndarray,
    end: np.ndarray,
) -> np.ndarray | None:
    """``|x - c| - radius`` to the nearest of the atoms *members* over the box
    ``start <= index < end``: the distance transform's feature map says which atom each point
    is nearest, and the distance to that atom's true center is then exact."""
    box = tuple(int(e - s) for s, e in zip(start, end, strict=True))
    if min(box) < 1:
        return None
    local = voxel[members] - start
    within = ((local >= 0) & (local < np.array(box))).all(axis=1)
    if not within.any():
        return None
    local, kept = local[within], members[within]
    free = np.ones(box, bool)
    owner = np.zeros(box, np.int32)
    free[tuple(local.T)] = False
    owner[tuple(local.T)] = kept
    index = distance_transform_edt(free, return_distances=False, return_indices=True)
    nearest = owner[index[0], index[1], index[2]]
    del index
    squared = np.zeros(box, np.float32)
    for k in range(3):
        shape_k = [1, 1, 1]
        shape_k[k] = -1
        grid = (origin[k] + step * np.arange(start[k], end[k])).astype(np.float32)
        squared += (grid.reshape(shape_k) - centers[nearest, k].astype(np.float32)) ** 2
    return np.sqrt(squared) - np.float32(radius)


def _refine(
    out: np.ndarray,
    centers: np.ndarray,
    rounded: np.ndarray,
    origin: np.ndarray,
    step: float,
    low: np.ndarray,
) -> None:
    """The points of *out* near the surface, worked out again against the true centers.

    The transform above finds each point's nearest atom from centers rounded to the grid, so
    the atom it hands back is sometimes not the nearest one and the distance comes out too
    large — never too small — by at most ``sqrt(3) * step``, which puts small false bubbles of
    'outside' inside the protein. Only points within that of the surface can have the wrong
    sign, and for each radius one query of the true centers settles them exactly. The band is
    twice that, because the SES reads the field again a grid step the other side of the
    surface (:func:`_field`), and those points are to be right as well.
    """
    band = np.flatnonzero(np.abs(out.reshape(-1)) <= np.float32(2 * np.sqrt(3.0) * step))
    if not len(band):
        return
    points = origin + (low + np.stack(np.unravel_index(band, out.shape), axis=1)) * step
    best = np.full(len(points), np.inf)
    for radius in np.unique(rounded):
        away, _ = cKDTree(centers[rounded == radius]).query(points, workers=-1)
        np.minimum(best, away - radius, out=best)
    out.reshape(-1)[band] = best.astype(np.float32)


def smooth(positions: np.ndarray, triangles: np.ndarray, passes: int) -> np.ndarray:
    """*positions* moved by Taubin's lambda-mu smoothing over the mesh's edges, *passes* times
    (a shrinking step and an inflating one each, so the surface keeps its size)."""
    if not passes or not len(triangles):
        return positions
    from scipy.sparse import coo_matrix

    t = triangles.astype(np.int64)
    n = len(positions)
    a = np.concatenate([t[:, 0], t[:, 1], t[:, 2]])
    b = np.concatenate([t[:, 1], t[:, 2], t[:, 0]])
    # each edge is in two triangles, once each way round: a symmetric 0/1 adjacency
    adjacency = coo_matrix((np.ones(2 * len(a)), (np.r_[a, b], np.r_[b, a])), shape=(n, n))
    adjacency = adjacency.tocsr()
    adjacency.data[:] = 1.0  # duplicates summed on conversion: back to one per neighbor
    degree = np.maximum(np.asarray(adjacency.sum(axis=1)).ravel(), 1.0)[:, None]
    out = positions.astype(np.float64).copy()
    for _ in range(passes):
        for weight in (_LAMBDA, _MU):
            out += weight * (adjacency @ out / degree - out)
    return out


def vertex_normals(positions: np.ndarray, triangles: np.ndarray) -> np.ndarray:
    """Unit normals per vertex: the area-weighted sum of its triangles' outward normals."""
    t = triangles.astype(np.int64)
    p = positions.astype(np.float64)
    faces = np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]])
    normals = np.zeros_like(p)
    for k in range(3):
        np.add.at(normals, t[:, k], faces)
    return normals / np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-12)


def _density(
    centers: np.ndarray, radii: np.ndarray, spacing: float
) -> tuple[np.ndarray, np.ndarray, float]:
    reach = radii.max() * 2.0 + 2 * spacing
    low, step, shape = _grid(centers, reach, spacing, MAX_VOXELS)
    density = np.zeros(shape)
    position = (centers - low) / step
    # one blur per radius, to 0.2 Å (carbon, nitrogen and oxygen: two or three blurs)
    rounded = np.round(radii / 0.2) * 0.2
    for radius in np.unique(rounded):
        group = rounded == radius
        splat = np.zeros(shape)
        _trilinear(splat, position[group])
        sigma = radius * _SIGMA_PER_RADIUS / step
        # a blurred unit splat peaks at 1 / (2 pi sigma^2)^(3/2): scale it back to 1
        density += gaussian_filter(splat, sigma, mode="constant", truncate=3.0) * (
            (2 * np.pi * sigma * sigma) ** 1.5
        )
    return density, low, step


def _trilinear(grid: np.ndarray, points: np.ndarray) -> None:
    base = np.floor(points).astype(int)
    frac = points - base
    for corner in range(8):
        offset = np.array([(corner >> 2) & 1, (corner >> 1) & 1, corner & 1])
        weight = np.prod(np.where(offset, frac, 1 - frac), axis=1)
        index = base + offset
        np.add.at(grid, (index[:, 0], index[:, 1], index[:, 2]), weight)


def surface_nets(density: np.ndarray, level: float) -> tuple[np.ndarray, np.ndarray]:
    """The *level* contour of *density*: vertices in grid index units and quads, wound
    counter-clockwise seen from outside (``density <= level``) in index space, so a map to
    space whose determinant is negative reverses them. Used by the surfaces and by density
    maps (``macromolecule.density.contour``)."""
    return nets(density, level)[1:]


def nets(density: np.ndarray, level: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """:func:`surface_nets`, and first the grid cell each vertex came from, which is what
    says that two blocks of one grid found the same vertex (:mod:`.blocks`)."""
    inside = density > level
    shape = np.array(density.shape)
    cells = shape - 1
    cell_index = np.full(cells, -1, np.int64)
    total = np.zeros((*cells, 3))
    count = np.zeros(cells)
    crossings = []
    for axis in range(3):
        a = [slice(None)] * 3
        b = [slice(None)] * 3
        a[axis], b[axis] = slice(None, -1), slice(1, None)
        changed = inside[tuple(a)] != inside[tuple(b)]
        points = np.argwhere(changed)
        d0, d1 = density[tuple(a)][changed], density[tuple(b)][changed]
        t = (level - d0) / (d1 - d0)
        where = points.astype(float)
        where[:, axis] += t
        # the cells around this edge: the other two axes at offset 0 or -1
        others = [k for k in range(3) if k != axis]
        for du in (0, -1):
            for dv in (0, -1):
                cell = points.copy()
                cell[:, others[0]] += du
                cell[:, others[1]] += dv
                ok = ((cell >= 0) & (cell < cells)).all(axis=1)
                np.add.at(total, tuple(cell[ok].T), where[ok])
                np.add.at(count, tuple(cell[ok].T), 1)
        crossings.append((axis, points, inside[tuple(a)][changed]))
    active = count > 0
    cell_index[active] = np.arange(int(active.sum()))
    cell_of = np.argwhere(active)  # each vertex's cell, in the numbering above
    vertices = total[active] / count[active][:, None]
    quads = []
    for axis, points, first_inside in crossings:
        u, v = [k for k in range(3) if k != axis]
        corners = []
        for du, dv in ((0, 0), (-1, 0), (-1, -1), (0, -1)):
            cell = points.copy()
            cell[:, u] += du
            cell[:, v] += dv
            corners.append(cell)
        ok = np.all([((c >= 0) & (c < cells)).all(axis=1) for c in corners], axis=0)
        ids = np.stack([cell_index[tuple(c[ok].T)] for c in corners], axis=1)
        # wind so the normal points from inside to outside
        flip = ~(first_inside[ok] ^ (axis == 1))
        ids[flip] = ids[flip][:, ::-1]
        quads.append(ids)
    return cell_of, vertices, np.concatenate(quads) if quads else np.zeros((0, 4), np.int64)
