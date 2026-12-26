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
"""Where the bars of a bar chart split by a second column stand: side by side or stacked.

:func:`place` works out every segment from the summed values; the bar chart's renderer draws
them (``plots/colored_bars.py``) and asks :meth:`Segments.at` which segment a point is in.

Stacking is offered for Count and Sum alone: stacked means or medians would add up to nothing.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: how the bars of one group stand: key -> title
STACKS = {"grouped": "Grouped", "stacked": "Stacked", "percent": "Stacked to 100%"}
#: the summaries that may be stacked (a stacked mean means nothing)
STACKABLE = ("count", "sum")
WIDTH = 0.8  # of a group, in plot coordinates (its center is at the group's index)
GAP = 0.08  # between the grouped bars of one group, as a share of a bar's width


@dataclass(frozen=True)
class Segments:
    """Where each ``(group, series)`` bar stands, and what it says when hovered.

    Every field is ``(groups, series)``. A segment with no rows has zero height and is not
    drawn. *share* is filled in for "Stacked to 100%", where *value* stays the value summed.
    """

    x0: np.ndarray
    x1: np.ndarray
    bottom: np.ndarray
    top: np.ndarray
    value: np.ndarray
    count: np.ndarray
    spread: np.ndarray
    share: np.ndarray | None = None
    #: groups whose values do not add up to a positive total, so no share can be drawn
    unshared: int = 0

    @property
    def shape(self) -> tuple[int, int]:
        return self.value.shape

    def at(self, x: float, y: float) -> tuple[int, int] | None:
        """The segment holding this point, if any (the nearest edge wins a tie)."""
        inside = (self.x0 <= x) & (x <= self.x1)
        low, high = np.minimum(self.bottom, self.top), np.maximum(self.bottom, self.top)
        inside &= (low <= y) & (y <= high) & (self.count > 0)
        hit = np.argwhere(inside)
        if not len(hit):
            return None
        return int(hit[0][0]), int(hit[0][1])


def place(values: np.ndarray, counts: np.ndarray, spread: np.ndarray, mode: str) -> Segments:
    """Where the segments of ``(groups, series)`` summed *values* stand, grouped or stacked.

    Blank cells (no rows) are flat. Stacked bars grow from zero, positives up and negatives
    down, in the order of the series.
    """
    if mode not in STACKS:
        raise ValueError(f"unknown bar layout {mode!r}")
    groups, series = values.shape
    heights = np.nan_to_num(values)
    heights[counts == 0] = 0.0
    centers = np.arange(groups, dtype=float)[:, None]
    share, unshared = None, 0
    if mode == "grouped":
        each = WIDTH / max(series, 1)
        starts = centers - WIDTH / 2 + np.arange(series) * each
        x0 = starts + each * GAP / 2
        x1 = starts + each * (1 - GAP / 2)
        bottom = np.zeros_like(heights)
        top = heights
    else:
        x0 = np.repeat(centers - WIDTH / 2, series, axis=1)
        x1 = np.repeat(centers + WIDTH / 2, series, axis=1)
        drawn = heights
        if mode == "percent":
            totals = heights.sum(axis=1, keepdims=True)
            good = totals > 0
            unshared = int((~good).sum())
            with np.errstate(invalid="ignore", divide="ignore"):
                share = np.where(good, 100.0 * heights / totals, 0.0)
            drawn = share
        up = np.cumsum(np.where(drawn > 0, drawn, 0.0), axis=1)
        down = np.cumsum(np.where(drawn < 0, drawn, 0.0), axis=1)
        ends = np.where(drawn > 0, up, down)
        bottom = ends - drawn
        top = ends
    return Segments(x0, x1, bottom, top, values, counts, spread, share, unshared)
