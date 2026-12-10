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
"""Synthetic CCP4 maps whose every value is known: a Gaussian in a skewed cell, written with
any axis order, mode, box or lie. Written here with struct and the PDB orthogonalization
convention, independently of the engine and of gemmi, so the tests can check both. No map file
is committed (``docs/DENSITY_PLAN.md``)."""

from __future__ import annotations

import gzip
import itertools
import math
import struct
from pathlib import Path

import numpy as np

MONOCLINIC = (40.0, 36.0, 32.0, 90.0, 114.6, 90.0)
TRICLINIC = (38.0, 34.0, 30.0, 80.0, 105.0, 95.0)
GRID = (56, 52, 46)
ORDERS = list(itertools.permutations((1, 2, 3)))
#: numpy type and integer range of each mode written
MODES = {
    0: ("<i1", (-127, 127)),
    1: ("<i2", (-32767, 32767)),
    2: ("<f4", None),
    6: ("<u2", (0, 65535)),
    12: ("<f2", None),
}


def orthogonalization(cell: tuple[float, ...]) -> np.ndarray:
    """Fractional -> Å, a along x and b in the xy plane."""
    a, b, c, alpha, beta, gamma = cell
    ca, cb, cg = (math.cos(math.radians(x)) for x in (alpha, beta, gamma))
    sg = math.sin(math.radians(gamma))
    volume = a * b * c * math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg)
    return np.array(
        [
            [a, b * cg, c * cb],
            [0.0, b * sg, c * (ca - cb * cg) / sg],
            [0.0, 0.0, volume / (a * b * sg)],
        ]
    )


def analytic(points: np.ndarray, center: np.ndarray, width: float) -> np.ndarray:
    return np.exp(-np.sum((points - center) ** 2, axis=-1) / (2 * width**2))


def gaussian(
    cell: tuple[float, ...], shape: tuple[int, int, int] = GRID, width: float = 1.6
) -> tuple[np.ndarray, np.ndarray]:
    """A Gaussian of *width* Å at the cell's center, on the cell's grid (indexed x, y, z), and
    its center in Å."""
    m = orthogonalization(cell)
    axes = [np.arange(k) / k for k in shape]
    frac = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
    delta = frac - 0.5
    delta -= np.round(delta)
    center = m @ np.full(3, 0.5)
    return analytic(delta @ m.T + center, center, width).astype(np.float32), center


def write(
    path: Path,
    grid: np.ndarray,
    cell: tuple[float, ...],
    axes: tuple[int, int, int] = (1, 2, 3),
    mode: int = 2,
    start: tuple[int, int, int] = (0, 0, 0),
    sampling: tuple[int, int, int] | None = None,
    ispg: int = 1,
    counts: tuple[int, int, int] | None = None,
    keep: float = 1.0,
    magic: bytes = b"MAP ",
    claimed_axes: tuple[int, int, int] | None = None,
    origin: tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> Path:
    """Write *grid* (indexed x, y, z) as a CCP4 map whose columns, rows and sections run along
    *axes*. *start* (x, y, z) places it as a box in a cell sampled on *sampling* (x, y, z;
    the grid's own shape by default). *counts* writes those column, row and section counts
    into the header instead of the true ones, and *claimed_axes* that axis order; *keep* writes
    only that share of the data. A path ending in .gz is compressed."""
    mapc, mapr, maps = axes
    data = np.transpose(grid, (maps - 1, mapr - 1, mapc - 1))  # sections, rows, columns
    ns, nr, nc = data.shape
    kind, span = MODES.get(mode, ("<f4", None))
    if span is None:
        payload = np.ascontiguousarray(data, dtype=kind)
    else:
        low, high = span
        unit = (data - data.min()) / max(float(np.ptp(data)), 1e-12)
        payload = np.ascontiguousarray((low + unit * (high - low)).round(), dtype=kind)
    file_start = tuple(start[a - 1] for a in axes)
    head = bytearray(1024)
    struct.pack_into(
        "<10i", head, 0, *(counts or (nc, nr, ns)), mode, *file_start, *(sampling or grid.shape)
    )
    struct.pack_into("<6f", head, 40, *cell)
    struct.pack_into("<3i", head, 64, *(claimed_axes or axes))
    struct.pack_into("<3f", head, 76, float(data.min()), float(data.max()), float(data.mean()))
    struct.pack_into("<2i", head, 88, ispg, 0)
    struct.pack_into("<3f", head, 196, *origin)  # Å, x, y, z
    head[208:212] = magic
    head[212:216] = b"\x44\x41\x00\x00"
    struct.pack_into("<f", head, 216, float(data.std()))
    body = payload.tobytes()
    raw = bytes(head) + body[: int(len(body) * keep)]
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(raw))
    else:
        path.write_bytes(raw)
    return path
