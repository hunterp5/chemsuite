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
"""Several Y columns in one plot: a point for each row and column, those of the right-hand axis
placed on the left one's scale."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.axis_range import PADDING, PLAIN, AxisLook
from chemsuite.apps.table.plotdata.data import XY, xy


@dataclass(frozen=True)
class Placing:
    """Where the right axis's values stand on the left axis: at *slope* × value + *offset*."""

    slope: float = 1.0
    offset: float = 0.0

    def place(self, values):
        return self.slope * values + self.offset

    def value(self, placed):
        return (placed - self.offset) / self.slope


AS_IS = Placing()


@dataclass(frozen=True)
class SeveralY:
    """A row has a point for each column it has a value in, so *oids* may repeat."""

    names: tuple[str, ...]
    left: int  # the first so many of *names* are on the left axis, the others on the right
    oids: np.ndarray
    x: np.ndarray
    y: np.ndarray  # in each column's own units (log10 of them on a log axis)
    placed: np.ndarray  # where they are drawn
    series: np.ndarray  # each point's column, as an index of *names*
    placing: Placing
    missing: int  # blank values, and those a log axis leaves out
    nonpositive: int
    #: what the left axis must show for the right one to run between the ends typed for it
    view: tuple[float, float] | None = None

    def placing_of(self, code: int) -> Placing:
        return AS_IS if code < self.left else self.placing


def _span(parts: Sequence[XY]) -> tuple[float, float] | None:
    ends = [(p.y.min(), p.y.max()) for p in parts if len(p.y)]
    if not ends:
        return None
    lo, hi = float(min(e[0] for e in ends)), float(max(e[1] for e in ends))
    return (lo, hi) if hi > lo else (lo - 0.5, hi + 0.5)


def placing(left: Sequence[XY], right: Sequence[XY]) -> Placing:
    """Puts the lowest and highest of the *right* values level with those of the *left*."""
    here, there = _span(left), _span(right)
    if here is None or there is None:
        return AS_IS
    slope = (here[1] - here[0]) / (there[1] - there[0])
    return Placing(slope, here[0] - slope * there[0])


def typed_placing(
    left: Sequence[XY], right: Sequence[XY], y_axis: AxisLook, right_axis: AxisLook, log: bool
) -> tuple[Placing, tuple[float, float]] | None:
    """Puts the ends typed for the right axis level with the left one's, which then has to show
    just the span returned; None when none were typed."""
    there = right_axis.span(_span(right), log)
    if there is None:
        return None
    lo, hi = _span(left) or there
    here = y_axis.span((lo, hi), log)
    if here is None:
        room = (hi - lo) * PADDING
        here = lo - room, hi + room
    slope = (here[1] - here[0]) / (there[1] - there[0])
    return Placing(slope, here[0] - slope * there[0]), here


def several_y(
    table: Table,
    x: str,
    left: Sequence[str],
    right: Sequence[str],
    oids: np.ndarray,
    whole: np.ndarray | None,
    *,
    log_x: bool,
    log_y: bool,
    y_axis: AxisLook = PLAIN,
    right_axis: AxisLook = PLAIN,
) -> SeveralY:
    """The points of *oids*; the axes are matched over *whole* (None: *oids*), so that the
    panes of a split plot agree."""

    def points(rows: np.ndarray) -> list[XY]:
        return [xy(table, x, name, rows, log_x=log_x, log_y=log_y) for name in (*left, *right)]

    parts = points(oids)
    every = parts if whole is None else points(whole)
    here, there = every[: len(left)], every[len(left) :]
    typed = typed_placing(here, there, y_axis, right_axis, log_y) if right else None
    match, view = typed if typed is not None else (placing(here, there), None)
    series = np.repeat(np.arange(len(parts)), [len(p.oids) for p in parts])
    y = np.concatenate([p.y for p in parts])
    return SeveralY(
        names=(*left, *right),
        left=len(left),
        oids=np.concatenate([p.oids for p in parts]),
        x=np.concatenate([p.x for p in parts]),
        y=y,
        placed=np.where(series < len(left), y, match.place(y)),
        series=series,
        placing=match,
        missing=sum(p.missing for p in parts),
        nonpositive=sum(p.nonpositive for p in parts),
        view=view,
    )
