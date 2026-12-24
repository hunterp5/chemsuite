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
"""A plot split into panes: which rows each pane draws, the grid they stand in, and the axis
ranges they share."""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import dataclass
from math import ceil

import numpy as np

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.data import BLANK_LABEL, OTHER_LABEL, categories

Span = tuple[float, float]
#: a pane looks best about this much wider than high
PANE_SHAPE = 1.25
#: room left at each end of a shared axis, as a share of its length
PADDING = 0.04


@dataclass(frozen=True)
class Facet:
    label: str
    oids: np.ndarray


def natural_key(text: str) -> list[tuple[int, int, str]]:
    """Sorts "Assay 2" before "Assay 10", whatever the case."""
    parts = re.split(r"([0-9]+)", text.casefold())
    return [(0, int(p), "") if i % 2 else (1, 0, p) for i, p in enumerate(parts)]


def facets(
    table: Table, column: str, oids: np.ndarray, limit: int, *, rest: bool = True
) -> list[Facet]:
    """A pane for each of the *limit* most frequent values of *column*, in natural order, then
    one for the other values (with *rest*) and one for the blank cells."""
    if not len(oids):
        return []
    cats = categories(table, column, oids, limit=limit)
    found = [Facet(label, oids[cats.codes == code]) for code, label in enumerate(cats.labels)]
    tail = [BLANK_LABEL]
    if len(cats.labels) > limit and cats.labels[limit] == OTHER_LABEL:
        other = found.pop(limit)
        found += [other] if rest else []
        tail = [OTHER_LABEL, BLANK_LABEL]
    named = [f for f in found[:limit] if f.label != BLANK_LABEL]
    last = [f for f in found if all(f is not n for n in named)]
    last.sort(key=lambda f: tail.index(f.label))
    return sorted(named, key=lambda f: natural_key(f.label)) + last


def grid_shape(n: int, width: float, height: float) -> tuple[int, int]:
    """``(rows, columns)`` for *n* panes that makes them largest in *width* × *height*."""
    if n < 1:
        return 0, 0

    def size(columns: int) -> float:
        rows = ceil(n / columns)
        return min(max(width, 1.0) / columns / PANE_SHAPE, max(height, 1.0) / rows)

    columns = max(range(1, n + 1), key=lambda c: (size(c), -(c * ceil(n / c))))
    return ceil(n / columns), columns


def shared_range(spans: Iterable[Span | None]) -> Span | None:
    """One range over all *spans* (None: a pane with nothing drawn), with room at the ends."""
    known = [s for s in spans if s is not None and np.isfinite(s).all()]
    if not known:
        return None
    lo, hi = min(s[0] for s in known), max(s[1] for s in known)
    room = (hi - lo) * PADDING if hi > lo else 0.5
    return lo - room, hi + room
