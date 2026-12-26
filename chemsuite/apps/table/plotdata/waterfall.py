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
"""A waterfall's order: one bar per row, sorted by a column.

The rows are ranked by their value, and rows of equal value keep the table's order (a stable
sort), so the picture does not shuffle when it is drawn again. Rows without a value are left
out and counted. The plot draws them (``plots/waterfall.py``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: which end a waterfall starts at: key -> title
ORDERS = {"high": "Highest first", "low": "Lowest first"}
#: a bar's width, of the one unit each rank is given, so neighboring bars almost touch
BAR_WIDTH = 0.82


@dataclass(frozen=True)
class Ranking:
    """The rows in the order they are drawn, with their values and the bars' ends."""

    oids: np.ndarray
    values: np.ndarray
    bottom: np.ndarray  # where each bar starts (the baseline)
    top: np.ndarray  # and ends (the value)
    left_out: int  # rows without a value

    def __len__(self) -> int:
        return len(self.oids)

    @property
    def ranks(self) -> np.ndarray:
        """Where each bar stands along the X axis, from zero."""
        return np.arange(len(self.oids), dtype=float)

    def at(self, x: float, y: float) -> int | None:
        """The rank of the bar holding this point, if any."""
        rank = int(round(x))
        if not 0 <= rank < len(self.oids) or abs(x - rank) > BAR_WIDTH / 2:
            return None
        low = min(self.bottom[rank], self.top[rank])
        high = max(self.bottom[rank], self.top[rank])
        return rank if low <= y <= high or self.top[rank] == self.bottom[rank] else None


def rank(
    oids: np.ndarray, values: np.ndarray, order: str = "high", baseline: float = 0.0
) -> Ranking:
    """The rows with a value, ranked by it; *order* is a key of :data:`ORDERS`."""
    if order not in ORDERS:
        raise ValueError(f"unknown waterfall order {order!r}")
    ok = np.isfinite(values)
    kept, found = oids[ok], values[ok]
    sorted_by = np.argsort(-found if order == "high" else found, kind="stable")
    found = found[sorted_by]
    bottom = np.full(len(found), float(baseline))
    return Ranking(kept[sorted_by], found, bottom, found, int((~ok).sum()))
