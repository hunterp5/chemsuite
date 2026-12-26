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
"""What a mechanism is drawn with: curved arrows and lone pairs.

They are drawing only. A lone pair changes no charge, hydrogen count or valence, and a curved
arrow makes nothing a reaction. Both can be attached to atoms, which ``attachments.py`` follows.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace

from chemsuite.chem.sketch import outline
from chemsuite.chem.sketch.outline import Box, Outline, Point

HEAD = 0.36  # an arrowhead, in bond lengths (ChemDraw's mechanism arrow: 0.42)
HEAD_WIDTH = 0.11  # to either side
NOTCH = 0.875  # how far from its tip the shaft meets it
#: How far from what they are attached to the ends stay.
ATOM_GAP, BOND_GAP, PAIR_GAP = 0.26, 0.1, 0.12
BEND = ((0.2, 0.45), (0.8, 0.45))  # a new arrow's control points
LOOP = 1.0  # how far out they are, in bond lengths, when the ends are close together

#: A lone pair as ChemDraw places it: 7.9 points from the atom at a bond length of 14.4.
PAIR_AT = 0.55
PAIR_APART = 0.18  # from one dot to the other
DOT = 0.045


@dataclass(frozen=True)
class CurvedArrow:
    """Electrons moving from ``start`` to ``end``: two with a full head, one with half of one.

    An end is attached to an atom, or to a bond by its two atoms; an arrow can also begin at
    the lone pair ``pair``. ``x0`` to ``y1`` say where the ends are. ``via`` holds the curve's
    points between them, along and across the line from end to end in its lengths, so the arrow
    keeps its shape when they move.
    """

    x0: float
    y0: float
    x1: float
    y1: float
    start: tuple[int, ...] = ()
    end: tuple[int, ...] = ()
    pair: int = 0
    via: tuple[Point, ...] = BEND
    half: bool = False
    color: str = ""

    @classmethod
    def along(cls, points: tuple[Point, ...], half: bool = False, color: str = "") -> CurvedArrow:
        """An arrow over a path, attached to nothing."""
        ends = cls(*points[0], *points[-1], half=half, color=color)
        return replace(ends, via=tuple(map(ends._within, points[1:-1])))

    def shaped(self) -> CurvedArrow:
        """Curved as a new arrow is. Between ends that are close together, such as a bond and its
        atom, it makes a loop wide enough to be seen."""
        length = math.hypot(*self._frame())
        if length >= LOOP / BEND[0][1]:
            return replace(self, via=BEND)
        spread = max(0.0, 0.3 * (1.2 - length)) / length
        out = max(BEND[0][1], LOOP / length * min(1.0, 0.55 + 0.25 / length))
        return replace(self, via=((0.2 - spread, out), (0.8 + spread, out)))

    def _frame(self) -> tuple[float, float]:
        dx, dy = self.x1 - self.x0, self.y1 - self.y0
        return (dx, dy) if math.hypot(dx, dy) > 1e-6 else (1e-6, 0.0)

    def _within(self, p: Point) -> Point:
        (dx, dy), x, y = self._frame(), p[0] - self.x0, p[1] - self.y0
        size = dx * dx + dy * dy
        return (x * dx + y * dy) / size, (y * dx - x * dy) / size

    def path(self) -> tuple[Point, ...]:
        """From end to end, before anything is left out beside what they are attached to."""
        dx, dy = self._frame()
        between = ((self.x0 + a * dx - c * dy, self.y0 + a * dy + c * dx) for a, c in self.via)
        return (self.x0, self.y0), *between, (self.x1, self.y1)

    def shaft(self) -> tuple[Point, ...]:
        """The arrow as it is seen, from its tail to its tip."""
        gaps = [{0: 0.0, 1: ATOM_GAP, 2: BOND_GAP}[len(ids)] for ids in (self.start, self.end)]
        return outline.cut(self.path(), PAIR_GAP if self.pair else gaps[0], gaps[1])

    @property
    def bulge(self) -> float:
        """How far its middle lies to the left of the line between its ends, in its lengths."""
        return self._within(outline.middle(self.path()))[1]

    def outlines(self) -> list[Outline]:
        shaft = self.shaft()
        spots = outline.sampled(shaft)
        head = min(HEAD, 0.4 * sum(map(math.dist, spots, spots[1:])))
        back = outline.cut(shaft, end=head * NOTCH)
        tip, neck = shaft[-1], back[-1]
        length = math.dist(tip, neck) or 1.0
        ux, uy = (tip[0] - neck[0]) / length, (tip[1] - neck[1]) / length

        def barb(side: float) -> Point:
            wide = side * HEAD_WIDTH * head / HEAD
            return (tip[0] - head * ux - wide * uy, tip[1] - head * uy + wide * ux)  # fmt: skip

        if self.half:  # on the outside of the curve
            corners = [tip, barb(math.copysign(1.0, self.bulge)), neck]
        else:
            corners = [tip, barb(1.0), neck, barb(-1.0)]
        filled = Outline(outline.straight([*corners, tip]), closed=True, filled=True)
        return [Outline(back), filled]

    def box(self) -> Box:
        return outline.box(self.outlines())

    def moved(self, dx: float, dy: float) -> CurvedArrow:
        return replace(self, x0=self.x0 + dx, y0=self.y0 + dy, x1=self.x1 + dx, y1=self.y1 + dy)

    def mapped(self, place: Callable[[Point], Point]) -> CurvedArrow:
        new = CurvedArrow.along(tuple(map(place, self.path())), self.half, self.color)
        return replace(new, start=self.start, end=self.end, pair=self.pair)

    def flipped(self) -> CurvedArrow:
        """Curved to the other side."""
        return replace(self, via=tuple((a, -c) for a, c in self.via))

    def bent(self, to: Point) -> CurvedArrow:
        """Curved so that its middle is as far from the line between its ends as *to*."""

        def pushed(by: float) -> CurvedArrow:  # the more, the nearer to the middle
            return replace(self, via=tuple((a, c + by * max(0.0, 4 * a * (1 - a)))
                                           for a, c in self.via))  # fmt: skip

        gain = pushed(1.0).bulge - self.bulge
        return pushed((self._within(to)[1] - self.bulge) / gain) if abs(gain) > 1e-6 else self

    def handles(self) -> list[Point]:
        path = self.path()
        return [path[0], outline.middle(path), path[-1]]

    def pulled(self, handle: int, to: Point) -> CurvedArrow:
        """With one of its handles dragged to *to*; an end that is pulled off is attached to
        nothing."""
        if handle == 1:
            return self.bent(to)
        if handle == 0:
            return replace(self, x0=to[0], y0=to[1], start=(), pair=0)
        return replace(self, x1=to[0], y1=to[1], end=())

    def holds(self) -> bool:
        return (
            len(self.via) % 3 == 2
            and len(self.via) <= 60
            and all(len(ids) <= 2 for ids in (self.start, self.end))
            and not (self.pair and self.start)
        )


@dataclass(frozen=True)
class LonePair:
    """Two dots beside an atom, in the direction ``angle`` (in radians, counterclockwise from
    the right). ``x`` and ``y`` are the atom's position."""

    x: float
    y: float
    atom: int
    angle: float = math.pi / 2
    color: str = ""

    @property
    def center(self) -> Point:
        return (self.x + PAIR_AT * math.cos(self.angle), self.y + PAIR_AT * math.sin(self.angle))

    @property
    def dots(self) -> tuple[Point, Point]:
        (x, y), half = self.center, PAIR_APART / 2
        dx, dy = -half * math.sin(self.angle), half * math.cos(self.angle)
        return (x - dx, y - dy), (x + dx, y + dy)

    def outlines(self) -> list[Outline]:
        return [
            Outline(outline.arc((x, y), (x + DOT, y), (x, y + DOT), 0.0, 2 * math.pi),
                    closed=True, filled=True)
            for x, y in self.dots
        ]  # fmt: skip

    def box(self) -> Box:
        return outline.box(self.outlines())

    def moved(self, dx: float, dy: float) -> LonePair:
        return replace(self, x=self.x + dx, y=self.y + dy)

    def mapped(self, place: Callable[[Point], Point]) -> LonePair:
        return replace(self, **dict(zip("xy", place((self.x, self.y)), strict=True))).aimed(
            place(self.center)
        )

    def aimed(self, at: Point) -> LonePair:
        """On the side of its atom that *at* is on."""
        dx, dy = at[0] - self.x, at[1] - self.y
        return replace(self, angle=math.atan2(dy, dx)) if math.hypot(dx, dy) > 1e-6 else self

    def handles(self) -> list[Point]:
        return []

    def pulled(self, handle: int, to: Point) -> LonePair:
        return self.aimed(to)

    def holds(self) -> bool:
        return abs(self.angle) <= 2 * math.pi


def free_side(taken: list[float]) -> float:
    """The direction furthest from those *taken*, of every 15 degrees, up before down."""

    def room(angle: float) -> float:
        return min((abs(math.remainder(angle - t, 2 * math.pi)) for t in taken), default=math.pi)

    around = [math.pi / 2 + sign * k * math.pi / 12 for k in range(13) for sign in (1, -1)]
    best = max(around, key=lambda a: round(room(a), 3))
    return math.remainder(best, 2 * math.pi)
