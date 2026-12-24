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
"""The settings of a plot split into panes, made for :class:`~.controls.PlotControls`."""

from __future__ import annotations

from dataclasses import dataclass

from PySide6.QtWidgets import QCheckBox, QComboBox, QSpinBox, QWidget

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.ui.widgets.flow_layout import compact

from .spec import MAX_PANES, PANES, SHARED_Y, SPLIT_KINDS


def can_split(kind: str) -> bool:
    return kind in SPLIT_KINDS or kind in GUIDES


@dataclass(frozen=True)
class SplitControls:
    column: QComboBox
    panes: QSpinBox
    free_y: QCheckBox

    def rows(self, kind: str, split: bool) -> tuple[QWidget, ...]:
        """The form rows *kind* shows, *split* or not."""
        if not can_split(kind):
            return ()
        if not split:
            return (self.column,)
        free = () if kind in SHARED_Y else (self.free_y,)
        return (self.column, self.panes, *free)


def make_split_controls() -> SplitControls:
    column = QComboBox()
    column.setToolTip("Draw a pane for each value of this column, side by side on the same axes")
    compact(column, chars=16)
    panes = QSpinBox()
    panes.setRange(2, MAX_PANES)
    panes.setValue(PANES)
    panes.setToolTip(
        "The most frequent values get a pane each, up to this many; the others share one "
        "(a Dose-Response plot leaves them out)"
    )
    free_y = QCheckBox("Free Y axis")
    free_y.setToolTip("Give each pane a Y range of its own, for values on different scales")
    return SplitControls(column, panes, free_y)
