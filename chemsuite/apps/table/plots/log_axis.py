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
"""The 2D plots' axes: their numbers written as the user chose; on a log scale, decades labeled as
plain numbers (1, 10, 100) and the ticks between them unlabeled when the axis spans several decades,
as Prism does."""

from __future__ import annotations

import pyqtgraph as pg

from chemsuite.apps.table.plotdata.axis_range import AUTO, write_number
from chemsuite.apps.table.plotdata.style import log_tick_labels


class PlotAxis(pg.AxisItem):
    numbers = AUTO  # how its numbers are written, a key of ``axis_range.NUMBERS``

    def write_as(self, numbers: str) -> None:
        if numbers != self.numbers:
            self.numbers = numbers
            self.enableAutoSIPrefix(numbers == AUTO)  # else a title could say "(x1e+06)"
            self.picture = None
            self.update()

    def tickStrings(self, values, scale, spacing) -> list[str]:  # pyqtgraph names it
        if self.logMode or self.numbers == AUTO:
            return super().tickStrings(values, scale, spacing)
        return [write_number(value * scale, self.numbers) for value in values]

    def logTickStrings(self, values, scale, spacing) -> list[str]:
        low, high = self.range
        labels = log_tick_labels(list(values), abs(high - low))  # the plots never scale an axis
        if self.numbers == AUTO:
            return labels
        return [
            write_number(10.0**value, self.numbers) if label else ""
            for value, label in zip(values, labels, strict=True)
        ]
