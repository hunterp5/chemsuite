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
"""The second Y axis: the plot has one view, in the left axis's units, and this axis labels it in
the right-hand columns' units."""

from __future__ import annotations

from chemsuite.apps.table.plotdata.several_y import AS_IS, Placing

from .log_axis import PlotAxis


class RightAxis(PlotAxis):
    def __init__(self) -> None:
        super().__init__("right")
        self.placing = AS_IS

    def follow(self, placing: Placing) -> None:
        """Label the view in the units that *placing* puts on it."""
        self.placing = placing
        view = self.linkedView()
        if view is not None:
            self.linkedViewChanged(view)

    def linkedViewChanged(self, view, newRange=None) -> None:  # pyqtgraph names it
        low, high = view.viewRange()[1] if newRange is None else newRange
        if view.yInverted():
            low, high = high, low
        self.setRange(self.placing.value(low), self.placing.value(high))

    def setGrid(self, grid) -> None:  # pyqtgraph names it
        super().setGrid(False)  # the left axis's lines are the plot's
