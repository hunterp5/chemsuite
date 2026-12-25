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
"""Marker shapes by a column: which shape each point gets, and what the legend says of them."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.data import BLANK_LABEL, OTHER_LABEL, categories

from .legend import Shapes

CIRCLE = "o"
#: pyqtgraph's names of the shapes the most frequent values get, in order
SHAPES = (CIRCLE, "s", "t1", "d", "star", "t", "p")
OTHER_SHAPE = "h"
BLANK_SHAPE = "x"


def shape_of(code: int, label: str) -> str:
    if label == BLANK_LABEL:
        return BLANK_SHAPE
    if code >= len(SHAPES) or (label == OTHER_LABEL and code == len(SHAPES)):
        return OTHER_SHAPE
    return SHAPES[code]


def point_shapes(
    table: Table, column: str, oids: np.ndarray, among: np.ndarray | None
) -> tuple[np.ndarray, Shapes]:
    """The shape of each of *oids*, alike in every part of *among*, and the legend's section."""
    cats = categories(table, column, oids, limit=len(SHAPES), among=among)
    shapes = [shape_of(code, label) for code, label in enumerate(cats.labels)]
    items = tuple(
        (shape, f"{label} ({count:,})")
        for shape, label, count in zip(shapes, cats.labels, cats.counts, strict=True)
    )
    return np.array(shapes, dtype=object)[cats.codes], Shapes(column, items)
