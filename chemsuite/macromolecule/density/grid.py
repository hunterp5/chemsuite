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
"""A density map: its values on a grid, and where each grid node is in space.

The values are indexed along the cell's x, y and z, whatever order the file stored them in.
:attr:`Map.to_world` takes a grid index ``(i, j, k, 1)`` to Å: the cell's orthogonalization
(the PDB convention, a along x and b in the xy plane) over the cell's sampling, after the
offset of the stored box, and then any rigid move the protein has had since (a superpose,
composed in by :meth:`Map.moved`). A skewed cell makes it shear; nothing assumes square voxels.

σ and the mean are taken once over the whole map, never over the part shown, so a level in σ
does not drift as the selection moves (gate 2 of ``docs/density/v0-review.md``).

A map that wraps (a crystal's) repeats with the cell, so a block may run past its edges and
is read modulo the grid. One that does not (a cryo-EM box) is empty outside its box: a block is
cut at the box's faces, never extended past them (gate 8).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

#: values summed at a time for σ, so a 1 GiB map needs no 2 GiB float64 copy
_CHUNK = 1 << 24
#: Å and degrees: how far an X-ray model's cell may be from its map's and still agree
CELL_LENGTH_TOLERANCE = 0.01  # relative
CELL_ANGLE_TOLERANCE = 1.0


@dataclass(frozen=True, eq=False)
class Map:
    values: np.ndarray  # float32 (nx, ny, nz), indexed along the cell's x, y, z
    to_world: np.ndarray  # float64 (4, 4): grid index -> Å
    periodic: bool  # whether it repeats with the cell
    mean: float
    sigma: float  # the whole map's standard deviation
    cell: tuple[float, float, float, float, float, float]  # a, b, c (Å), alpha, beta, gamma (°)
    space_group: str

    @classmethod
    def of(
        cls,
        values: np.ndarray,
        to_world: np.ndarray,
        periodic: bool,
        cell: tuple[float, float, float, float, float, float],
        space_group: str = "P 1",
    ) -> Map:
        """A map over *values*, with its mean and σ taken from them."""
        mean, sigma = moments(values)
        return cls(
            values, np.asarray(to_world, np.float64), periodic, mean, sigma, cell, space_group
        )

    @property
    def shape(self) -> tuple[int, int, int]:
        return self.values.shape

    def level(self, sigmas: float) -> float:
        """The value *sigmas* σ from the mean (PyMOL's normalized level; Coot's for a map whose
        mean is zero, as a crystal map's nearly is)."""
        return self.mean + sigmas * self.sigma

    def moved(self, matrix: np.ndarray) -> Map:
        """The same map after the rigid move *matrix* (4×4, Å), as its protein was moved."""
        return replace(self, to_world=np.asarray(matrix, np.float64) @ self.to_world)

    def index(self, points: np.ndarray) -> np.ndarray:
        """Å -> fractional grid index, (n, 3)."""
        inverse = np.linalg.inv(self.to_world)
        return np.asarray(points, np.float64).reshape(-1, 3) @ inverse[:3, :3].T + inverse[:3, 3]

    def world(self, index: np.ndarray) -> np.ndarray:
        """Grid index -> Å, (n, 3)."""
        index = np.asarray(index, np.float64).reshape(-1, 3)
        return index @ self.to_world[:3, :3].T + self.to_world[:3, 3]

    def box(self, points: np.ndarray, radius: float) -> tuple[np.ndarray, np.ndarray]:
        """``(low, high)``: the grid indices of a block holding every point within *radius* Å
        of *points*, with a node to spare. Not yet cut to the map: see :meth:`block`."""
        inverse = np.linalg.inv(self.to_world)[:3, :3]
        at = self.index(points)
        # a sphere of radius r reaches r * |row| along each index axis, however skewed
        reach = radius * np.linalg.norm(inverse, axis=1) + 1.0
        low = np.floor(at.min(axis=0) - reach).astype(np.int64)
        high = np.ceil(at.max(axis=0) + reach).astype(np.int64) + 1
        return low, high

    def whole(self) -> tuple[np.ndarray, np.ndarray]:
        """The block of the whole map: a periodic one with one more node on each axis, read
        from the far side, so its contour closes across the cell's edges."""
        shape = np.array(self.shape, np.int64)
        return np.zeros(3, np.int64), shape + 1 if self.periodic else shape

    def block(self, low: np.ndarray, high: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """``(values, low)``: the values from *low* up to *high*. A periodic map reads past
        its edges modulo the grid; any other is cut to its box, so *low* may move up and the
        block may be empty."""
        low, high = np.asarray(low, np.int64), np.asarray(high, np.int64)
        shape = np.array(self.shape, np.int64)
        if self.periodic:
            axes = [np.arange(lo, hi) % n for lo, hi, n in zip(low, high, shape, strict=True)]
            return self.values[np.ix_(*axes)], low
        low, high = np.clip(low, 0, shape), np.clip(high, 0, shape)
        cut = tuple(slice(lo, hi) for lo, hi in zip(low, high, strict=True))
        return self.values[cut], low


def moments(values: np.ndarray) -> tuple[float, float]:
    """The mean and standard deviation of *values*, in float64, summed a slab at a time."""
    flat = values.reshape(-1)
    count = len(flat)
    if not count:
        return 0.0, 0.0
    total = 0.0
    for start in range(0, count, _CHUNK):
        total += float(flat[start : start + _CHUNK].sum(dtype=np.float64))
    mean = total / count
    squares = 0.0
    for start in range(0, count, _CHUNK):
        d = flat[start : start + _CHUNK].astype(np.float64) - mean
        squares += float(d @ d)
    return mean, (squares / count) ** 0.5


def cell_disagreement(found: tuple[float, ...], cell: tuple[float, ...]) -> str | None:
    """Why a map's cell *found* is not the model's *cell* (each a, b, c, alpha, beta, gamma),
    or None when they agree. For X-ray models only: AlphaFold models and EM entries carry
    placeholder cells."""
    lengths = np.array(found[:3], np.float64), np.array(cell[:3], np.float64)
    angles = np.array(found[3:], np.float64), np.array(cell[3:], np.float64)
    if np.all(np.abs(lengths[0] - lengths[1]) <= CELL_LENGTH_TOLERANCE * lengths[1]) and np.all(
        np.abs(angles[0] - angles[1]) <= CELL_ANGLE_TOLERANCE
    ):
        return None
    shown = ", ".join(f"{x:g}" for x in found)
    model = ", ".join(f"{x:g}" for x in cell)
    return f"The map's unit cell ({shown}) is not the structure's ({model})."


def is_xray(meta: dict[str, str]) -> bool:
    """Whether a structure's ``meta`` says it was solved by X-ray diffraction."""
    return "X-RAY" in meta.get("method", "").upper()


def model_cell(meta: dict[str, str]) -> tuple[float, ...] | None:
    """The unit cell a structure's ``meta`` keeps (``structure.io``), or None."""
    parts = meta.get("cell", "").split()
    try:
        cell = tuple(float(x) for x in parts)
    except ValueError:
        return None
    return cell if len(cell) == 6 else None
