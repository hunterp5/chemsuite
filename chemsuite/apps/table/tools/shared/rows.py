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
"""Choosing and keeping rows: the activity column, the rows a saved analysis covered."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QComboBox

from chemsuite.apps.table.column_math.selectivity import looks_like_assay
from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.plotdata.data import number_columns


def activity_combo(ctx: ToolContext) -> QComboBox:
    combo = QComboBox()
    names = number_columns(ctx.table)
    combo.addItems(names)
    first = next((n for n in names if looks_like_assay(n)), None)
    if first:
        combo.setCurrentText(first)
    return combo


def saved_rows(ctx: ToolContext, state: dict, *columns: str) -> list[int]:
    """The rows a saved analysis covered that are still in the table. Raises KeyError when
    a column it used has gone (the panel is then not reopened)."""
    for name in columns:
        if name not in ctx.table:
            raise KeyError(name)
    oids = np.asarray(state.get("oids", []), dtype=np.int64)
    return oids[np.isin(oids, ctx.table.oids)].tolist()
