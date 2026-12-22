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

"""The generated molecules as table data: structures as structures, scores as numbers."""

from __future__ import annotations

from chemsuite.apps.table.generate.learn import LearnResult
from chemsuite.apps.table.generate.result import Generated
from chemsuite.apps.table.model.table.columns import StructureColumn


def table_of(made: Generated | LearnResult) -> dict[str, object]:
    """*made* as columns for :meth:`chemsuite.apps.table.model.table.Table.from_values`.

    A sampling run's molecules and a campaign's are the same thing here: columns of text, some of
    which are structures and some numbers.

    The structure columns are given explicitly so they are structures rather than text; a column
    whose every value is a number is handed over as numbers, so it sorts and plots as one.
    """
    structures = set(made.structures)
    data: dict[str, object] = {}
    for name, values in made.columns.items():
        if name in structures:
            data[name] = StructureColumn.from_texts(values)
        else:
            data[name] = _numbers(values) or values
    return data


def _numbers(values: list[str]) -> list[float] | None:
    """*values* as floats, or None when any of them is not a number."""
    numbers: list[float] = []
    for text in values:
        stripped = text.strip()
        if not stripped:
            numbers.append(float("nan"))
            continue
        try:
            numbers.append(float(stripped))
        except ValueError:
            return None
    return numbers
