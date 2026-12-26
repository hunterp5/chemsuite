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

"""Where the parts of a reaction go: on one line, components with plus signs between them, the
arrow, and agents over or under it. A reaction read from a file and one tidied by Clean are laid
out by the same rule, from the space each part takes. Lengths are in bond lengths."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

Point = tuple[float, float]
Box = tuple[float, float, float, float]  # x0, y0, x1, y1

GAP = 0.8  # between a component and a plus sign or the arrow
MIN_ARROW = 2.5
AGENT_LIFT = 0.6  # agents sit this far from the arrow


@dataclass
class Line:
    """How far each part moves, and where the signs go; the arrow's middle is at (0, 0)."""

    left: list[Point] = field(default_factory=list)
    right: list[Point] = field(default_factory=list)
    above: list[Point] = field(default_factory=list)
    below: list[Point] = field(default_factory=list)
    pluses: list[Point] = field(default_factory=list)  # from left to right
    half: float = MIN_ARROW / 2  # of the arrow's length


def arrange(
    left: Sequence[Box], right: Sequence[Box], above: Sequence[Box], below: Sequence[Box] = ()
) -> Line:
    """Lay out the parts of a reaction, each given by the box it fills. Agents are stacked from
    the arrow outwards in the order given."""
    out = Line()
    out.half = max([MIN_ARROW] + [x1 - x0 + 2 * GAP for x0, _, x1, _ in (*above, *below)]) / 2

    def row(boxes: Sequence[Box], x: float) -> tuple[list[Point], list[Point]]:
        moves, pluses = [], []
        for i, (x0, y0, x1, y1) in enumerate(boxes):
            if i:
                pluses.append((x + GAP, 0.0))
                x += 2 * GAP
            moves.append((x - x0, -(y0 + y1) / 2))
            x += x1 - x0
        return moves, pluses

    def stack(boxes: Sequence[Box], sign: int) -> list[Point]:
        moves, lift = [], AGENT_LIFT
        for x0, y0, x1, y1 in boxes:
            moves.append((-(x0 + x1) / 2, lift - y0 if sign > 0 else -lift - y1))
            lift += y1 - y0 + GAP
        return moves

    wide = sum(x1 - x0 for x0, _, x1, _ in left) + 2 * GAP * max(len(left) - 1, 0)
    out.left, before = row(left, -out.half - GAP - wide)
    out.right, after = row(right, out.half + GAP)
    out.pluses = before + after
    out.above, out.below = stack(above, 1), stack(below, -1)
    return out
