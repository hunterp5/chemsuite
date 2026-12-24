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

"""Reducing pictures as the networks were shown them in training."""

from __future__ import annotations

import numpy as np


def resized(picture: np.ndarray, high: int, wide: int) -> np.ndarray:
    """*picture* (rows x columns, or with colors last) at another size, as OpenCV's bilinear
    interpolation gives it: four neighbors and no smoothing, whatever the reduction, and the mean
    of four pixels at exactly half the size. Bytes stay bytes
    (OpenCV's own rounding of them depends on the processor)."""
    if picture.shape[:2] == (high, wide):
        return picture
    if picture.shape[:2] == (2 * high, 2 * wide):
        parts = picture.astype(np.float32)
        made = (parts[::2, ::2] + parts[1::2, ::2] + parts[::2, 1::2] + parts[1::2, 1::2]) / 4
    else:
        top, low, down = _places(picture.shape[0], high)
        left, right, along = _places(picture.shape[1], wide)
        color = (1,) * (picture.ndim - 2)
        down = down.reshape(-1, 1, *color)
        along = along.reshape(1, -1, *color)
        rows = [picture[at].astype(np.float32) for at in (top, low)]
        upper, lower = (row[:, left] * (1 - along) + row[:, right] * along for row in rows)
        made = upper * (1 - down) + lower * down
    if picture.dtype == np.uint8:
        return np.clip(np.rint(made), 0, 255).astype(np.uint8)
    return made


def _places(size: int, wanted: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For each new line: the two old ones it lies between, and how far it is to the second."""
    at = (np.arange(wanted) + 0.5) * (size / wanted) - 0.5
    first = np.floor(at).astype(int)
    share = (at - first).astype(np.float32)
    return np.clip(first, 0, size - 1), np.clip(first + 1, 0, size - 1), share


def gray(picture: np.ndarray) -> np.ndarray:
    """An RGB picture's brightness, 0 to 255, in the whole numbers OpenCV works with."""
    red, green, blue = (picture[..., i].astype(np.int32) for i in range(3))
    return ((red * 4899 + green * 9617 + blue * 1868 + 8192) >> 14).astype(np.uint8)


def inked(picture: np.ndarray) -> tuple[int, int, int, int] | None:
    """The box (top, left, bottom, right) of what is not pure white; None for a blank picture."""
    seen = (picture != 255).any(axis=2)
    rows, columns = np.flatnonzero(seen.any(axis=1)), np.flatnonzero(seen.any(axis=0))
    if not len(rows):
        return None
    return int(rows[0]), int(columns[0]), int(rows[-1]) + 1, int(columns[-1]) + 1
