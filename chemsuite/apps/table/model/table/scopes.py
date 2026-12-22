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
"""Which rows a command works on: the selected, the shown or all of them."""

from __future__ import annotations

import numpy as np

from .table import Table


def shown_oids(table: Table) -> np.ndarray:
    """Rows the table shows now (filters applied), in display order."""
    return table.oids[table.view()]


def scope_oids(table: Table, selected: np.ndarray, scope: str) -> np.ndarray:
    """The rows in *scope*: ``"selected"`` (*selected*), ``"shown"`` (passing the filters, in
    display order) or ``"all"`` (storage order)."""
    if scope == "selected":
        return selected
    if scope == "shown":
        return shown_oids(table)
    return table.oids.copy()
