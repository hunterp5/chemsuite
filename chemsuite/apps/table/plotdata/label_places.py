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
"""Where the labels of a plot's points go: each beside its own point, none over another label or a
point; those with no room are left out."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np

CELL = 2  # pixels: the grid on which what is taken is marked
GAP = 2.0  # pixels between a marker and its label
MOST = 300  # labels drawn at once
TRIES = 1500  # points with some room that are tried for them, so that a crowded plot stays quick
#: the spots round a point, best first: which way the label lies (right, up)
SPOTS = ((1, 0), (1, 1), (1, -1), (-1, 0), (-1, 1), (-1, -1), (0, 1), (0, -1))

Box = tuple[float, float, float, float]  # left, top, right, bottom


@dataclass(frozen=True)
class Place:
    index: int  # the point
    left: float
    top: float


class _Taken:
    """The cells of a *width* × *height* area that something stands on."""

    def __init__(self, width: float, height: float) -> None:
        self.shape = int(np.ceil(height / CELL)) + 1, int(np.ceil(width / CELL)) + 1
        self.width, self.height = width, height
        self.cells = np.zeros(self.shape, dtype=np.bool_)

    def mark(self, left, top, right, bottom) -> None:
        """Take the cells the boxes (arrays of their sides) touch: +1 at each one's first
        corner, −1 past its sides, summed up both ways."""
        rows, columns = self.shape
        x0 = np.clip(np.floor(left / CELL).astype(np.int64), 0, columns)
        x1 = np.clip(np.floor(right / CELL).astype(np.int64) + 1, 0, columns)
        y0 = np.clip(np.floor(top / CELL).astype(np.int64), 0, rows)
        y1 = np.clip(np.floor(bottom / CELL).astype(np.int64) + 1, 0, rows)
        step = np.zeros((rows + 1, columns + 1), dtype=np.int64)
        for ys, xs, by in ((y0, x0, 1), (y1, x1, 1), (y0, x1, -1), (y1, x0, -1)):
            np.add.at(step, (ys, xs), by)
        self.cells |= step.cumsum(axis=0).cumsum(axis=1)[:-1, :-1] > 0

    def _cells(self, box: Box) -> tuple[slice, slice]:
        left, top, right, bottom = (int(side // CELL) for side in box)
        return slice(top, bottom + 1), slice(left, right + 1)

    def roomy(self, x: np.ndarray, y: np.ndarray, radius: np.ndarray, least) -> np.ndarray:
        """Which of the points at *x*, *y* have a spot free for a label of size *least*."""
        rows, columns = self.shape
        summed = np.zeros((rows + 1, columns + 1), dtype=np.int64)
        summed[1:, 1:] = self.cells.cumsum(axis=0).cumsum(axis=1)
        found = np.zeros(len(x), dtype=np.bool_)
        for spot in SPOTS:
            left, top, right, bottom = _box(x, y, radius, least, spot)
            ok = (left >= 0) & (top >= 0) & (right <= self.width) & (bottom <= self.height)
            x0, y0 = (np.where(ok, side // CELL, 0).astype(np.int64) for side in (left, top))
            x1, y1 = (
                np.where(ok, side // CELL + 1, 0).astype(np.int64) for side in (right, bottom)
            )
            held = summed[y1, x1] - summed[y0, x1] - summed[y1, x0] + summed[y0, x0]
            found |= ok & (held == 0)
        return found

    def free(self, box: Box) -> bool:
        left, top, right, bottom = box
        if left < 0 or top < 0 or right > self.width or bottom > self.height:
            return False
        return not self.cells[self._cells(box)].any()

    def take(self, box: Box) -> None:
        self.cells[self._cells(box)] = True


def _box(x, y, radius, size: tuple[float, float], spot: tuple[int, int]):
    """The label's box when it lies at *spot* of the point (or points) at *x*, *y*."""
    (w, h), (across, up) = size, spot
    away = radius + GAP + CELL  # a cell more, as the marker takes whole cells
    left = x - w / 2 if across == 0 else x + away if across > 0 else x - away - w
    if across == 0:
        top = y - away - h if up > 0 else y + away
    else:  # beside the point: level with it, or a little above or below
        top = y - h / 2 - up * (h / 2 + radius / 2)
    return left, top, left + w, top + h


def place_labels(
    x: np.ndarray,
    y: np.ndarray,
    radius: np.ndarray,
    order: Sequence[int] | np.ndarray,
    measure: Callable[[int], tuple[float, float]],
    width: float,
    height: float,
    blocked: Sequence[Box] = (),
    least: tuple[float, float] = (0.0, 0.0),
) -> list[Place]:
    """Labels for the points of *order*, first come first served, in an area of *width* ×
    *height* pixels. Every point (*x*, *y* and the *radius* of its marker, in pixels) and
    *blocked* box is kept clear; *measure* gives a point's label size,
    and none is smaller than *least*."""
    if width < 1 or height < 1:
        return []
    taken = _Taken(width, height)
    seen = np.isfinite(x) & np.isfinite(y)
    inside = seen & (x >= 0) & (x <= width) & (y >= 0) & (y <= height)
    if seen.any():
        px, py, r = x[seen], y[seen], radius[seen]
        taken.mark(px - r, py - r, px + r, py + r)
    if blocked:
        taken.mark(*np.asarray(blocked, dtype=np.float64).T)
    order = np.asarray(order, dtype=np.int64)
    order = order[inside[order]]
    order = order[taken.roomy(x[order], y[order], radius[order], least)]
    found: list[Place] = []
    for index in order[:TRIES].tolist():
        size = measure(index)
        for spot in SPOTS:
            box = _box(float(x[index]), float(y[index]), float(radius[index]), size, spot)
            if taken.free(box):
                taken.take(box)
                found.append(Place(index, box[0], box[1]))
                break
        if len(found) == MOST:
            break
    return found
