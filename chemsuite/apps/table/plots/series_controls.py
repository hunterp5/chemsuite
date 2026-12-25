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
"""The settings of what a scatter or line plot draws for each point, made for
:class:`~.controls.PlotControls`."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from PySide6.QtWidgets import QComboBox, QWidget

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.plotdata.replicates import ERROR_BARS
from chemsuite.ui.widgets.flow_layout import compact

from .spec import BARRED, SHAPED

SAME_X = "Same X"


def can_shape(kind: str) -> bool:
    return kind in SHAPED or kind in GUIDES


@dataclass(frozen=True)
class SeriesControls:
    shape: QComboBox
    error_bars: QComboBox
    error_column: QComboBox
    replicates: QComboBox

    @property
    def combos(self) -> tuple[QComboBox, ...]:
        return (self.shape, self.error_bars, self.error_column, self.replicates)

    def rows(self, kind: str) -> tuple[QWidget, ...]:
        """The form rows *kind* shows."""
        rows: tuple[QWidget, ...] = (self.shape,) if can_shape(kind) else ()
        if kind not in BARRED:
            return rows
        rows += (self.error_bars,)
        how = self.error_bars.currentData()
        if how == "column":
            return (*rows, self.error_column)
        return (*rows, self.replicates) if how and kind == "scatter" else rows

    def fill_replicates(self, texts: Sequence[str]) -> None:
        """Offer the *texts* columns, keeping the one chosen while it is there."""
        current, combo = self.replicates.currentData(), self.replicates
        combo.blockSignals(True)
        combo.clear()
        combo.addItem(SAME_X, None)
        for name in texts:
            combo.addItem(name, name)
        combo.setCurrentIndex(max(0, combo.findData(current)))
        combo.blockSignals(False)


def make_series_controls() -> SeriesControls:
    shape, error_bars, error_column, replicates = (QComboBox() for _ in range(4))
    shape.setToolTip(
        "Give the most frequent values of this column a marker shape each (up to seven; the "
        "others share one)"
    )
    error_bars.addItem("None", None)
    for key, title in ERROR_BARS.items():
        error_bars.addItem(title, key)
    error_bars.setToolTip(
        "Draw the mean of each set of replicates with its standard deviation (SD), standard "
        "error (SEM) or 95% confidence interval, over the faded replicates; From Column gives "
        "each point its own"
    )
    error_column.setToolTip("The number column holding each row's ± value")
    replicates.setToolTip(
        "Which rows are replicates: those with the same X, or those sharing a value of a text "
        "column, such as the compound's ID (X then has an error bar too). Points of different "
        "colors or shapes are never averaged together."
    )
    compact(shape, error_column, replicates, chars=16)
    return SeriesControls(shape, error_bars, error_column, replicates)
