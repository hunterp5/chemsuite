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
"""The result table of Fit Curves: one row per compound (``docs/DOSE_PLAN.md``, E2)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np

from chemsuite.apps.table.doseresponse.batch import Curve
from chemsuite.apps.table.doseresponse.points import Points, encode
from chemsuite.apps.table.doseresponse.report import (
    CLASS,
    DECIMALS,
    FIXED,
    FLAGS,
    P_DECIMALS,
    PARAMETER_COLUMNS,
    Naming,
    encode_fixed,
    row,
)
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import (
    GENERAL,
    Column,
    NumberColumn,
    StructureColumn,
    TextColumn,
)

ID = "ID"
STRUCTURE = "Structure"
#: the document part holding how the set was fitted (``report.settings_json``)
PART_KEY = "dose_response"


def result_columns(
    curves: Sequence[Curve],
    points: Sequence[Points],
    fixed: Sequence[str],
    naming: Naming,
) -> dict[str, Column]:
    """The result cells of compounds, in table order after ID and Structure: what Fit Curves
    writes for a set and the review panel for one refitted row. *fixed* is each compound's
    ``Fixed`` text."""
    rows = [row(curve, naming) for curve in curves]

    def numbers(name: str, decimals: int) -> NumberColumn:
        return NumberColumn.from_floats(np.array([r[name] for r in rows], np.float64), decimals)

    def texts(name: str) -> TextColumn:
        return TextColumn.from_texts([str(r[name]) for r in rows])

    columns: dict[str, Column] = {
        naming.value: numbers(naming.value, GENERAL),
        naming.qualifier: texts(naming.qualifier),
        naming.p_value: numbers(naming.p_value, P_DECIMALS),
    }
    for name in (naming.ci_low, naming.ci_high):
        columns[name] = numbers(name, GENERAL)
    for name in PARAMETER_COLUMNS:
        columns[name] = numbers(name, DECIMALS[name])
    columns[FLAGS] = texts(FLAGS)
    columns[CLASS] = texts(CLASS)
    columns[naming.points] = TextColumn.from_texts([encode(p) for p in points])
    columns[FIXED] = TextColumn.from_texts(list(fixed))
    return columns


def result_table(
    ids: Sequence[str],
    points: Sequence[Points],
    curves: Sequence[Curve],
    fixed: Mapping[str, float],
    naming: Naming,
    structures: Sequence[str] | None = None,
) -> Table:
    """The compounds' results in the order given, with their structures when *structures*
    (one SMILES or molfile per compound, "" for none) is given."""
    columns: dict[str, object] = {ID: TextColumn.from_texts([str(i) for i in ids])}
    if structures is not None:
        columns[STRUCTURE] = StructureColumn.from_texts(list(structures))
    held = [encode_fixed(fixed)] * len(curves)
    columns.update(result_columns(curves, points, held, naming))
    return Table.from_values(columns)
