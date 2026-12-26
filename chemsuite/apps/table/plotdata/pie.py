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
"""The slices of a pie: where each group's wedge begins and ends.

A pie shows parts of a whole, so a column summed into **negative** parts has no pie at all, and
:func:`slices` says so rather than drawing something that adds up wrong. The plot draws them
(``plots/pie.py``).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

#: the most slices drawn; the rest of the values share "Other" (``data.categories``' own limit)
MAX_SLICES = 12
#: a pie's first slice starts here and they run clockwise, as a clock's hand does
START = math.pi / 2
NEGATIVE = "A pie shows parts of a whole: this column sums to a negative value in some group."


@dataclass(frozen=True)
class Slices:
    """Every group's wedge: its share of the whole, and the angles it spans (radians)."""

    labels: list[str]
    values: np.ndarray  # what each slice is sized by
    shares: np.ndarray  # of the whole, from 0 to 1
    starts: np.ndarray  # the angle each wedge begins at
    spans: np.ndarray  # and how far it reaches, clockwise (negative angles)
    problem: str = ""  # what stops a pie being drawn at all

    def __len__(self) -> int:
        return len(self.labels)

    def at(self, x: float, y: float, hole: float = 0.0) -> int | None:
        """The slice holding a point of the unit circle, if any (*hole*: the donut's inside)."""
        radius = math.hypot(x, y)
        if radius > 1.0 or radius < hole:
            return None
        angle = math.atan2(y, x)
        for i, (start, span) in enumerate(zip(self.starts, self.spans, strict=True)):
            swept = (start - angle) % (2 * math.pi)  # clockwise from this slice's start
            if swept <= -span + 1e-12 and span < 0:
                return i
        return None


def slices(labels: list[str], values: np.ndarray) -> Slices:
    """The wedges for these groups' *values*, in the order given, clockwise from the top."""
    totals = np.asarray(values, dtype=float)
    totals = np.nan_to_num(totals)
    if (totals < 0).any():
        return Slices(labels, totals, np.zeros(len(labels)), np.zeros(0), np.zeros(0), NEGATIVE)
    whole = float(totals.sum())
    if whole <= 0:
        return Slices(labels, totals, np.zeros(len(labels)), np.zeros(0), np.zeros(0))
    shares = totals / whole
    spans = -2 * math.pi * shares  # clockwise
    starts = START + np.concatenate([[0.0], np.cumsum(spans)[:-1]])
    return Slices(labels, totals, shares, starts, spans)
