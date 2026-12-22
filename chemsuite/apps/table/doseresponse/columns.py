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
"""Finding a fitted set in a table: its points column, "Points (µM)" (a light module, imported
by menu declarations to say whether a tool can run)."""

from __future__ import annotations

import re
from collections.abc import Sequence

#: the points column Fit Curves writes, its unit a molar one
POINTS_RE = re.compile(r"^Points \((M|mM|µM|nM|pM|fM)\)$")
NEEDS_POINTS = "Needs a “Points (µM)” column, as Fit Curves writes"


def points_column(names: Sequence[str]) -> str | None:
    """The first column of points among *names*."""
    return next((name for name in names if POINTS_RE.match(name)), None)


def points_unit(name: str) -> str:
    found = POINTS_RE.match(name)
    if found is None:
        raise ValueError(f"not a points column: {name!r}")
    return found.group(1)
