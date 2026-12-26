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
"""Parallel coordinates: which lines are inside the brushes, and which pass through a shape.

A line has a height (0 to 1, NaN where the value is missing) at each axis, and axis *k* stands at
x = *k*. A missing value leaves a gap on both sides of its axis.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np

from .geometry import box_mask, lasso_mask

#: a range brushed on an axis: the column, and its lowest and highest value
Brush = tuple[str, float, float]
SOLID = 20  # lines crossing in a pixel, at least, that make it solid in a picture
AT_ONCE = 100_000  # numbers in an array while a picture is counted


def clean_brushes(value: object) -> tuple[Brush, ...]:
    """The brushes in a saved setting, one for a column; what is not a brush is left out."""
    found: dict[str, Brush] = {}
    for item in value if isinstance(value, Sequence) and not isinstance(value, str) else ():
        if not isinstance(item, Sequence) or isinstance(item, str) or len(item) != 3:
            continue
        name, low, high = item
        ends = [e for e in (low, high) if isinstance(e, int | float) and not isinstance(e, bool)]
        if isinstance(name, str) and len(ends) == 2 and np.isfinite(ends).all():
            found[name] = (name, float(min(ends)), float(max(ends)))
    return tuple(found.values())


def inside(values: np.ndarray, brushes: Mapping[int, tuple[float, float]]) -> np.ndarray:
    """The rows of *values* (rows × axes) within every brush, its ends included; none without
    brushes, and never a row whose value is missing."""
    mask = np.full(len(values), bool(brushes))
    for axis, (low, high) in brushes.items():
        mask &= (values[:, axis] >= low) & (values[:, axis] <= high)
    return mask


def unscale(at: float, low: float, high: float) -> float:
    """The value at height *at*; the ends exactly, so that a brush to the top takes the highest."""
    if at <= 0:
        return low
    return high if at >= 1 else low + at * (high - low)


def _points(scaled: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    rows, axes = scaled.shape
    return np.tile(np.arange(axes, dtype=np.float64), rows), scaled.ravel()


def through_box(scaled: np.ndarray, x0: float, y0: float, x1: float, y1: float) -> np.ndarray:
    """The lines that pass through a rectangle."""
    x0, x1 = sorted((x0, x1))
    y0, y1 = sorted((y0, y1))
    hit = box_mask(*_points(scaled), x0, x1, y0, y1).reshape(scaled.shape).any(axis=1)
    for k in range(scaled.shape[1] - 1):
        left, right = max(x0, k), min(x1, k + 1)
        if left > right:
            continue
        rise = scaled[:, k + 1] - scaled[:, k]
        a, b = scaled[:, k] + (left - k) * rise, scaled[:, k] + (right - k) * rise
        hit |= (np.maximum(a, b) >= y0) & (np.minimum(a, b) <= y1)  # False where either is NaN
    return hit


def through_lasso(scaled: np.ndarray, polygon: np.ndarray) -> np.ndarray:
    """The lines that pass through a drawn shape."""
    polygon = np.asarray(polygon, dtype=np.float64)
    hit = lasso_mask(*_points(scaled), polygon).reshape(scaled.shape).any(axis=1)
    if len(polygon) < 3:
        return hit
    near = through_box(scaled, *polygon.min(axis=0), *polygon.max(axis=0)) & ~hit
    rows = np.flatnonzero(near)
    crossed = np.zeros(len(rows), dtype=np.bool_)
    for p, q in zip(polygon, np.roll(polygon, -1, axis=0), strict=True):
        (px, py), (qx, qy) = (p, q) if p[0] <= q[0] else (q, p)
        for k in range(max(int(np.floor(px)), 0), min(int(np.ceil(qx)) + 1, scaled.shape[1] - 1)):
            left, right = max(px, k), min(qx, k + 1)
            if left > right:
                continue
            slope = (qy - py) / (qx - px) if qx > px else 0.0
            ends = (py, qy) if qx == px else (py + (left - px) * slope, py + (right - px) * slope)
            start, rise = scaled[rows, k], scaled[rows, k + 1] - scaled[rows, k]
            over = ends[0] - (start + (left - k) * rise)
            under = ends[1] - (start + (right - k) * rise)
            crossed |= over * under <= 0  # the edge's ends are on two sides of the line
    hit[rows] = crossed
    return hit


def nearest_line(
    scaled: np.ndarray, x: float, y: float, sx: float, sy: float, radius: float
) -> int | None:
    """The line nearest a point, at most *radius* pixels away; *sx* and *sy* are a pixel's size."""
    rows, axes = scaled.shape
    if not rows or not axes:
        return None
    at = int(np.clip(round(x), 0, axes - 1))  # the nearest axis: a value with gaps beside it
    away = np.hypot((x - at) / sx, (scaled[:, at] - y) / sy)
    k = int(np.floor(x))
    if 0 <= k < axes - 1:
        rise = scaled[:, k + 1] - scaled[:, k]
        up = (scaled[:, k] + (x - k) * rise - y) / sy
        away = np.fmin(away, np.abs(up) / np.hypot(1.0, rise / sy * sx))
    if np.isnan(away).all():
        return None
    best = int(np.nanargmin(away))
    return best if away[best] <= radius else None


def joined(scaled: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The lines as one: x, y and whether each point is joined to the next."""
    x, y = _points(scaled)
    there = np.isfinite(scaled)
    connect = np.zeros(scaled.shape, dtype=np.bool_)
    connect[:, :-1] = there[:, :-1] & there[:, 1:]
    return x, np.nan_to_num(y), connect.ravel()


def alone(scaled: np.ndarray) -> np.ndarray:
    """Where a value has a gap on both sides, so that no line shows it."""
    there = np.pad(np.isfinite(scaled), ((0, 0), (1, 1)))
    return there[:, 1:-1] & ~there[:, :-2] & ~there[:, 2:]


def picture(
    scaled: np.ndarray,
    codes: np.ndarray,
    colors: Sequence[tuple[int, int, int]],
    size: tuple[int, int],
    alpha: float,
    thick: int = 1,
) -> np.ndarray:
    """Many lines as one picture: ``(height, width, 4)`` bytes of red, green, blue and alpha.

    Each line is *thick* pixels tall, of the color its row's code picks. Where lines cross, a pixel
    has their mean color. It is as solid as *alpha* (0 to 1) for one line, and the more solid the
    more there are, on a log scale to the most anywhere.
    A value with a gap on both sides is not in it.
    """
    width, height = size
    rows, axes = scaled.shape
    image = np.zeros((height, width, 4), dtype=np.uint8)
    lines = np.zeros((height, width), dtype=np.int32)
    if not rows or axes < 2 or not len(colors):
        return image
    palette, codes = np.asarray(colors, dtype=np.float32), codes.astype(np.int32)
    down = (1 - scaled.astype(np.float32)) * (height - 1)
    at_axis = np.round(np.arange(axes) * (width - 1) / (axes - 1)).astype(int)
    for k in range(axes - 1):
        there = np.isfinite(down[:, k]) & np.isfinite(down[:, k + 1])
        start, last = down[there, k], int(at_axis[k + 1] - at_axis[k])
        if not last or not len(start):
            continue
        rise = (down[there, k + 1] - start) / last
        columns = last + (k == axes - 2)
        # as many columns at once as keep the arrays small
        most = min(AT_ONCE // len(start), AT_ONCE // (len(palette) * height))
        for first in range(0, columns, max(most, 1)):
            across = np.arange(first, min(first + max(most, 1), columns))
            counts = _covered(start, rise, codes[there], len(palette), height, thick, across, last)
            total = counts.sum(axis=1)
            i, y = np.nonzero(total)
            crossing = total[i, y]
            one = len(palette) == 1
            mean = palette[0] if one else (counts[i, :, y] @ palette) / crossing[:, None]
            x = at_axis[k] + across[i]
            image[y, x, :3] = np.round(mean)
            lines[y, x] = crossing
    most = max(int(lines.max()), SOLID)
    solid = alpha + (1 - alpha) * np.log(np.arange(1, most + 1)) / np.log(most)
    image[..., 3] = np.append(0, np.round(255 * solid)).astype(np.uint8)[lines]
    return image


def _covered(
    start: np.ndarray,
    rise: np.ndarray,
    codes: np.ndarray,
    colors: int,
    height: int,
    thick: int,
    across: np.ndarray,
    last: int,
) -> np.ndarray:
    """How many lines of each color cover each pixel of the columns *across*, between two axes
    *last* columns apart: ``(columns, colors, height)``."""
    tall = height + 1  # a line's end is counted one below it
    ends = np.minimum(np.append(across, across[-1] + 1), last).astype(np.float32)
    heights = (start + rise * ends[:, None] + 0.5).astype(np.int32)
    # from its height here to that at the next column, so that a steep line has no gaps
    top = np.minimum(heights[:-1], heights[1:])
    below = np.minimum(np.maximum(heights[:-1], heights[1:]) + thick, height)
    base = (np.arange(len(across), dtype=np.int32)[:, None] * colors + codes) * tall
    size = len(across) * colors * tall
    counts = np.bincount((base + top).ravel(), minlength=size)
    counts -= np.bincount((base + below).ravel(), minlength=size)
    return counts.reshape(len(across), colors, tall)[:, :, :height].cumsum(axis=2)
