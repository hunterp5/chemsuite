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

"""Periodic boxes and images in a box of three vectors: no OpenMM.

The box a system is built in (S6, :func:`box_for`): every shape's reduced vectors, sized by the
padding (the least water between the complex and any face of the box's Wigner-Seitz cell about
the complex's center, which is where ``addSolvent`` puts it) or by the shape's own edges;
the rotation that turns a complex's principal axes onto the box's (:func:`aligning`); and how
close the complex comes to its own nearest image (:func:`nearest_image_distance`).


A run's frames are written unwrapped (``worker_md``: the complex never jumps a box length), so
the water drifts out of the cell as it diffuses. To draw the box with its water, each molecule
is moved whole to its image nearest the complex's center (:func:`nearest_images`): the result
fills the cell's Wigner-Seitz shape about that center, which for a rhombic dodecahedron or a
truncated octahedron is the shape the box was built as (``look.cell``).
"""

from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.spatial import cKDTree

from .solvate import CUBE, DODECAHEDRON, HEXAGONAL, OCTAHEDRON, RECTANGULAR, SolvationSpec

#: the lattice shifts tried about the reduced image: enough for a box in OpenMM's reduced form
_SHIFTS = np.array(list(itertools.product((-1, 0, 1), repeat=3)), np.float64)


def nearest_images(
    xyz: np.ndarray, starts: np.ndarray, vectors: np.ndarray, center: np.ndarray
) -> np.ndarray:
    """*xyz* (n, 3) with each molecule moved whole by lattice vectors so that its first atom is
    the image nearest *center*. *starts* (m + 1,) are where the molecules begin and end in
    *xyz*; *vectors* (3, 3) are the box's, a along x and b in the xy plane (OpenMM's reduced
    form)."""
    xyz = np.asarray(xyz, np.float64)
    starts = np.asarray(starts, np.int64)
    if not len(xyz) or len(starts) < 2:
        return xyz.copy()
    box = np.asarray(vectors, np.float64).reshape(3, 3)
    first = xyz[starts[:-1]] - np.asarray(center, np.float64)
    shift = np.zeros_like(first)
    moved = first.copy()
    for axis in (2, 1, 0):  # c, then b, then a: each leaves the earlier components alone
        k = np.round(moved[:, axis] / box[axis, axis])
        moved -= k[:, None] * box[axis]
        shift -= k[:, None] * box[axis]
    # the reduced image is within one lattice step of the nearest one: try the 27 about it
    lattice = _SHIFTS @ box  # (27, 3)
    distance = np.linalg.norm(moved[:, None, :] + lattice[None], axis=2)
    shift += lattice[np.argmin(distance, axis=1)]
    counts = np.diff(starts)
    return xyz + np.repeat(shift, counts, axis=0)


def box_vectors(cell: np.ndarray) -> np.ndarray:
    """Each frame's box (k, 3, 3), in reduced form, from a DCD's unit cells (k, 6):
    ``a, cos γ, b, cos β, cos α, c`` as OpenMM writes them (lengths in Å)."""
    cell = np.asarray(cell, np.float64).reshape(-1, 6)
    a, cos_g, b, cos_b, cos_a, c = cell.T
    sin_g = np.sqrt(np.clip(1.0 - cos_g**2, 1e-12, None))
    out = np.zeros((len(cell), 3, 3))
    out[:, 0, 0] = a
    out[:, 1, 0], out[:, 1, 1] = b * cos_g, b * sin_g
    out[:, 2, 0] = c * cos_b
    out[:, 2, 1] = c * (cos_a - cos_b * cos_g) / sin_g
    out[:, 2, 2] = np.sqrt(np.clip(c**2 - out[:, 2, 0] ** 2 - out[:, 2, 1] ** 2, 0.0, None))
    return out


def shape_vectors(shape: str, edges: tuple[float, float, float]) -> np.ndarray:
    """The reduced box vectors (3, 3) of *shape* with these edges (Å): a cube's edge, a
    dodecahedron's or octahedron's lattice length (``addSolvent``'s own vectors for them), a
    rectangular box's a, b and c, or a hexagonal prism's side a (``edges[0]``) and height c."""
    a, b, c = (float(e) for e in edges)
    if shape == CUBE:
        return np.diag([a, a, a])
    if shape == DODECAHEDRON:
        return np.array([[a, 0, 0], [0, a, 0], [a / 2, a / 2, a * math.sqrt(2) / 2]])
    if shape == OCTAHEDRON:
        r2, r6 = math.sqrt(2), math.sqrt(6)
        return np.array([[a, 0, 0], [a / 3, 2 * r2 * a / 3, 0], [-a / 3, r2 * a / 3, r6 * a / 3]])
    if shape == RECTANGULAR:
        return np.diag([a, b, c])
    if shape == HEXAGONAL:
        return np.array([[a, 0, 0], [a / 2, a * math.sqrt(3) / 2, 0], [0, 0, c]])
    raise ValueError(f"no box shape {shape!r}")


def padded_edges(shape: str, xyz: np.ndarray, padding: float) -> tuple[float, float, float]:
    """The edges that leave at least *padding* Å between every atom of *xyz* and every face of
    the cell about their bounding box's center: for the cube, dodecahedron and octahedron, a
    lattice length of the sphere about that center through the farthest atom plus twice the
    padding (``addSolvent``'s width with twice the padding: their cells' nearest faces lie half
    a lattice length out); a rectangular box's extent plus twice the padding along each axis; a
    hexagonal prism's side twice the farthest atom from the center's axis in x and y plus twice
    the padding, and its height the z extent plus twice the padding."""
    xyz = np.asarray(xyz, np.float64).reshape(-1, 3)
    low, high = xyz.min(axis=0), xyz.max(axis=0)
    center = (low + high) / 2
    if shape in (CUBE, DODECAHEDRON, OCTAHEDRON):
        width = 2 * float(np.linalg.norm(xyz - center, axis=1).max()) + 2 * padding
        return (width, width, width)
    if shape == RECTANGULAR:
        a, b, c = (float(e) for e in high - low + 2 * padding)
        return (a, b, c)
    if shape == HEXAGONAL:
        side = 2 * float(np.linalg.norm((xyz - center)[:, :2], axis=1).max()) + 2 * padding
        return (side, side, float(high[2] - low[2]) + 2 * padding)
    raise ValueError(f"no box shape {shape!r}")


def box_for(spec: SolvationSpec, xyz: np.ndarray) -> np.ndarray:
    """The reduced box vectors (3, 3, Å) *spec* asks for around the complex at *xyz*."""
    edges = spec.box if spec.box is not None else padded_edges(spec.shape, xyz, spec.padding)
    return shape_vectors(spec.shape, edges)


def aligning(xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The rotation (3, 3) about the centroid (3,) that turns the principal axes of *xyz* onto
    x, y and z, the longest (most spread) on z: ``(xyz - center) @ rotation.T + center``."""
    xyz = np.asarray(xyz, np.float64).reshape(-1, 3)
    center = xyz.mean(axis=0)
    _values, axes = np.linalg.eigh(np.cov((xyz - center).T))  # ascending: the longest last
    rotation = axes.T
    if np.linalg.det(rotation) < 0:  # a turn, never a mirror
        rotation[0] *= -1
    return rotation, center


def nearest_image_distance(xyz: np.ndarray, vectors: np.ndarray) -> float:
    """How close the atoms at *xyz* come to their own images one box away (Å): the least
    distance between an atom and any atom of a copy moved by a lattice vector."""
    xyz = np.asarray(xyz, np.float64).reshape(-1, 3)
    box = np.asarray(vectors, np.float64).reshape(3, 3)
    tree = cKDTree(xyz)
    best = math.inf
    for shift in _SHIFTS:
        if not shift.any() or tuple(-shift) < tuple(shift):  # each pair of opposites once
            continue
        found, _ = tree.query(xyz + shift @ box, k=1)
        best = min(best, float(found.min()))
    return best


def volume(vectors: np.ndarray) -> float:
    """The box's volume (Å³)."""
    return abs(float(np.linalg.det(np.asarray(vectors, np.float64).reshape(3, 3))))
