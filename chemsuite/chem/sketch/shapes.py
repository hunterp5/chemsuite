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
"""Lines, frames and pairs of brackets: drawing only. The brackets of a polymer are S-groups
(``sgroups.py``), which mean something and follow their atoms; these do neither."""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace
from enum import Enum

from chemsuite.chem.sketch import outline
from chemsuite.chem.sketch.outline import Box, Outline, Point

CORNER = 0.42  # the radius of a rounded corner: ChemDraw's 6 points
LIP = 0.3  # how far a bracket reaches in
LEAST = 0.05  # nothing smaller is drawn
FRAME_GAP = 0.6  # between a molecule and the frame put round it


class Kind(Enum):
    LINE = "line"
    RECTANGLE = "rectangle"
    ROUNDED = "rounded"
    ELLIPSE = "ellipse"
    SQUARE = "square"
    ROUND = "round"
    CURLY = "curly"


BRACKETS = (Kind.SQUARE, Kind.ROUND, Kind.CURLY)
#: A pair of brackets is always written with solid lines.
TITLES = {
    Kind.LINE: "Line", Kind.RECTANGLE: "Rectangle", Kind.ROUNDED: "Rounded Rectangle",
    Kind.ELLIPSE: "Ellipse", Kind.SQUARE: "Square Brackets", Kind.ROUND: "Parentheses",
    Kind.CURLY: "Curly Brackets",
}  # fmt: skip


@dataclass(frozen=True)
class Shape:
    """A shape round its middle, ``width`` by ``height`` before it is turned by ``angle``
    (radians, counterclockwise). A line has no height."""

    x: float
    y: float
    width: float
    height: float
    kind: Kind = Kind.LINE
    angle: float = 0.0
    dashed: bool = False
    color: str = ""

    @classmethod
    def between(cls, a: Point, b: Point, kind: Kind = Kind.LINE, dashed: bool = False) -> Shape:
        """A line from *a* to *b*, or another shape with these as opposite corners."""
        (x, y), dx, dy = outline.mix(a, b, 0.5), b[0] - a[0], b[1] - a[1]
        if kind is Kind.LINE:
            return cls(x, y, math.hypot(dx, dy), 0.0, kind, math.atan2(dy, dx), dashed)
        return cls(x, y, abs(dx), abs(dy), kind, 0.0, dashed)

    def at(self, along: float, up: float) -> Point:
        """The point *along* the width and *up* the height from the middle."""
        c, s = math.cos(self.angle), math.sin(self.angle)
        return self.x + along * c - up * s, self.y + along * s + up * c

    def outlines(self) -> list[Outline]:
        w, h = self.width / 2, self.height / 2
        dash = {"dashed": self.dashed}
        if self.kind is Kind.LINE:
            return [Outline(outline.straight([self.at(-w, 0), self.at(w, 0)]), **dash)]
        if self.kind is Kind.RECTANGLE:
            corners = [(-w, -h), (w, -h), (w, h), (-w, h), (-w, -h)]
            path = outline.straight([self.at(*c) for c in corners])
            return [Outline(path, closed=True, **dash)]
        if self.kind is Kind.ELLIPSE:
            path = outline.arc((self.x, self.y), self.at(w, 0), self.at(0, h), 0.0, 2 * math.pi)
            return [Outline(path, closed=True, **dash)]
        if self.kind is Kind.ROUNDED:
            return [Outline(self._rounded(w, h), closed=True, **dash)]
        return [Outline(self._bracket(side, w, h)) for side in (-1, 1)]

    def _rounded(self, w: float, h: float) -> tuple[Point, ...]:
        r = min(CORNER, w, h)
        path: tuple[Point, ...] = (self.at(w, r - h),)
        for i, (x, y) in enumerate(
            ((w - r, h - r), (r - w, h - r), (r - w, r - h), (w - r, r - h))
        ):
            corner = outline.arc(self.at(x, y), self.at(x + r, y), self.at(x, y + r),
                                 i * math.pi / 2, math.pi / 2)  # fmt: skip
            path += (*outline.straight([path[-1], corner[0]])[1:], *corner[1:])
        return (*path, *outline.straight([path[-1], path[0]])[1:])

    def _bracket(self, side: int, w: float, h: float) -> tuple[Point, ...]:
        """One of a pair, from its foot to its top; *side* is -1 for the left one."""
        lip = min(LIP, 0.35 * h, 0.8 * w)

        def put(inward: float, up: float) -> Point:
            return self.at(side * (w - inward), up)

        if self.kind is Kind.SQUARE:
            return outline.straight([put(lip, -h), put(0, -h), put(0, h), put(lip, h)])
        if self.kind is Kind.ROUND:
            return (put(lip, -h), put(-lip / 3, -h / 3), put(-lip / 3, h / 3), put(lip, h))
        half = lip / 2  # the shaft is in the middle, between the lips and the point
        path = [put(lip, -h)]
        for foot, top, sign in ((-h, 0.0, 1), (0.0, h, -1)):
            begin, end = (lip, 0.0) if sign > 0 else (0.0, lip)
            bend = min(lip, h / 2)
            path += [put(half, foot), put(half, foot), put(half, foot + bend)]
            path[-3] = put((begin + half) / 2 if sign > 0 else half, foot)
            path += outline.straight([path[-1], put(half, top - bend)])[1:]
            path += [put(half, top), put(half if sign > 0 else (end + half) / 2, top),
                     put(end, top)]  # fmt: skip
        return tuple(path)

    def box(self) -> Box:
        return outline.box(self.outlines())

    def moved(self, dx: float, dy: float) -> Shape:
        return replace(self, x=self.x + dx, y=self.y + dy)

    def mapped(self, place: Callable[[Point], Point]) -> Shape:
        """Turned, mirrored or scaled: its own mirror images are itself."""
        (x, y), one, other = place((self.x, self.y)), place(self.at(1, 0)), place(self.at(0, 1))
        return replace(
            self, x=x, y=y, angle=math.atan2(one[1] - y, one[0] - x),
            width=self.width * math.dist((x, y), one),
            height=self.height * math.dist((x, y), other),
        )  # fmt: skip

    def handles(self) -> list[Point]:
        """Its ends, or its corners in order round it."""
        w, h = self.width / 2, self.height / 2
        if self.kind is Kind.LINE:
            return [self.at(-w, 0), self.at(w, 0)]
        return [self.at(-w, -h), self.at(w, -h), self.at(w, h), self.at(-w, h)]

    def pulled(self, handle: int, to: Point) -> Shape:
        """With one handle dragged to *to* while the opposite one stays."""
        spots = self.handles()
        fixed = spots[(handle + len(spots) // 2) % len(spots)]
        if self.kind is Kind.LINE:
            ends = (to, fixed) if handle == 0 else (fixed, to)
            return replace(Shape.between(*ends, self.kind, self.dashed), color=self.color)
        c, s = math.cos(self.angle), math.sin(self.angle)
        dx, dy = to[0] - fixed[0], to[1] - fixed[1]
        x, y = outline.mix(fixed, to, 0.5)
        return replace(self, x=x, y=y, width=max(LEAST, abs(dx * c + dy * s)),
                       height=max(LEAST, abs(dy * c - dx * s)))  # fmt: skip

    def holds(self) -> bool:
        flat = self.height == 0 if self.kind is Kind.LINE else self.height > 0
        return self.width > 0 and flat and not (self.dashed and self.kind in BRACKETS)


def round_box(box: Box, kind: Kind, dashed: bool = False) -> Shape:
    """A frame or brackets round something that fills *box*. An ellipse is large enough to go
    through no corner of it."""
    x0, y0, x1, y1 = box
    gap = FRAME_GAP
    a, b = (x0 - gap, y0 - gap), (x1 + gap, y1 + gap)
    if kind is Kind.ELLIPSE:
        grow = (math.sqrt(2) - 1) / 2
        w, h = (x1 - x0) * grow, (y1 - y0) * grow
        a, b = (a[0] - w, a[1] - h), (b[0] + w, b[1] + h)
    return Shape.between(a, b, kind, dashed)
