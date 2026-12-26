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
"""Lines and shapes as Bézier paths: what an annotation is drawn with, and the arithmetic to cut
one short or to tell how near a point is. Lengths are bond lengths, y up."""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass

Point = tuple[float, float]
Box = tuple[float, float, float, float]  # x0, y0, x1, y1

_STEPS = 16  # straight pieces a segment is measured with


@dataclass(frozen=True)
class Outline:
    """A path: a start, then two control points and an end for each segment."""

    points: tuple[Point, ...]
    closed: bool = False
    filled: bool = False
    dashed: bool = False


def mix(a: Point, b: Point, t: float) -> Point:
    return a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t


def straight(corners: Sequence[Point]) -> tuple[Point, ...]:
    """Straight lines from corner to corner."""
    out = [corners[0]]
    for a, b in zip(corners, corners[1:], strict=False):
        out += [mix(a, b, 1 / 3), mix(a, b, 2 / 3), b]
    return tuple(out)


def arc(center: Point, one: Point, other: Point, start: float, sweep: float) -> tuple[Point, ...]:
    """Part of the ellipse whose half axes end at *one* and *other*: from the angle *start*
    (0 at *one*, a quarter turn at *other*) through *sweep*, in pieces of a quarter turn at most."""
    (x, y), (ux, uy), (vx, vy) = center, *((p[0] - center[0], p[1] - center[1])
                                           for p in (one, other))  # fmt: skip

    def at(c: float, s: float) -> Point:
        return x + c * ux + s * vx, y + c * uy + s * vy

    pieces = max(1, math.ceil(abs(sweep) / (math.pi / 2) - 1e-6))
    step = sweep / pieces
    k = 4 / 3 * math.tan(step / 4)
    out = [at(math.cos(start), math.sin(start))]
    for i in range(pieces):
        a, b = start + i * step, start + (i + 1) * step
        (ca, sa), (cb, sb) = (math.cos(a), math.sin(a)), (math.cos(b), math.sin(b))
        out += [at(ca - k * sa, sa + k * ca), at(cb + k * sb, sb - k * cb), at(cb, sb)]
    return tuple(out)


def segments(points: Sequence[Point]) -> list[tuple[Point, Point, Point, Point]]:
    return [
        (points[i], points[i + 1], points[i + 2], points[i + 3])
        for i in range(0, len(points) - 3, 3)
    ]


def on(segment: Sequence[Point], t: float) -> Point:
    a, b, c, d = segment
    p, q, r = mix(a, b, t), mix(b, c, t), mix(c, d, t)
    return mix(mix(p, q, t), mix(q, r, t), t)


def middle(points: Sequence[Point]) -> Point:
    """The point halfway through the path's segments."""
    parts = segments(points)
    half = len(parts) / 2
    i = min(int(half), len(parts) - 1)
    return on(parts[i], half - i)


def sampled(points: Sequence[Point]) -> list[Point]:
    out = [points[0]]
    for part in segments(points):
        out += [on(part, k / _STEPS) for k in range(1, _STEPS + 1)]
    return out


def box(outlines: Iterable[Outline]) -> Box:
    spots = [p for line in outlines for p in sampled(line.points)]
    xs, ys = [p[0] for p in spots], [p[1] for p in spots]
    return min(xs), min(ys), max(xs), max(ys)


def distance(outlines: Iterable[Outline], p: Point) -> float:
    """From *p* to the nearest of the lines."""
    best = math.inf
    for line in outlines:
        spots = sampled(line.points)
        ends = spots[1:] + spots[:1] if line.closed else spots[1:]
        best = min([best, *(_to_line(p, a, b) for a, b in zip(spots, ends, strict=False))])
    return best


def _to_line(p: Point, a: Point, b: Point) -> float:
    dx, dy = b[0] - a[0], b[1] - a[1]
    size = dx * dx + dy * dy
    t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / size if size else 0.0
    return math.dist(p, mix(a, b, min(1.0, max(0.0, t))))


def cut(points: tuple[Point, ...], start: float = 0.0, end: float = 0.0) -> tuple[Point, ...]:
    """The path without what lies within *start* of its beginning and *end* of its end; all of
    it when nothing would be left."""
    if start > 0:
        points = _cut_start(points, start)
    if end > 0:
        points = _cut_start(points[::-1], end)[::-1]
    return points


def _cut_start(points: tuple[Point, ...], gap: float) -> tuple[Point, ...]:
    here, parts = points[0], segments(points)
    for i, part in enumerate(parts):
        for k in range(1, _STEPS + 1):
            if math.dist(here, on(part, k / _STEPS)) < gap:
                continue
            low, high = (k - 1) / _STEPS, k / _STEPS
            for _ in range(20):
                t = (low + high) / 2
                low, high = (t, high) if math.dist(here, on(part, t)) < gap else (low, t)
            a, b, c, d = part
            q, r = mix(b, c, high), mix(c, d, high)
            rest = (on(part, high), mix(q, r, high), r, d)
            return (*rest, *(p for more in parts[i + 1 :] for p in more[1:]))
    return points
