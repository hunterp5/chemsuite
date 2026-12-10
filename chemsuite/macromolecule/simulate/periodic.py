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

"""Periodic images in a box of three vectors, for drawing: no OpenMM.

A run's frames are written unwrapped (``worker_md``: the complex never jumps a box length), so
the water drifts out of the cell as it diffuses. To draw the box with its water, each molecule
is moved whole to its image nearest the complex's center (:func:`nearest_images`): the result
fills the cell's Wigner-Seitz shape about that center, which for a rhombic dodecahedron or a
truncated octahedron is the shape the box was built as (``look.cell``).
"""

from __future__ import annotations

import itertools

import numpy as np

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
