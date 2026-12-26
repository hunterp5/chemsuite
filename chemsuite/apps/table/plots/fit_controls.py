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
"""The settings of a scatter plot's fitted curves, made for :class:`~.controls.PlotControls`."""

from __future__ import annotations

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtWidgets import QCheckBox, QComboBox, QSpinBox

from chemsuite.apps.table.statistics.columns import CURVE_MODELS

from .scale_controls import side_by_side


class FitControls(QObject):
    """Fit, the curve model, the polynomial's degree and the band, in one row (:attr:`row`)."""

    changed = Signal()

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.fit = QCheckBox("Fit")
        self.fit.setToolTip("Least-squares curve; one per category when colored by text")
        self.model = QComboBox()
        for key, title in CURVE_MODELS.items():
            self.model.addItem(title.split("  ")[0], key)  # "Power", not its equation
            self.model.setItemData(self.model.count() - 1, title, Qt.ItemDataRole.ToolTipRole)
        self.degree = QSpinBox()
        self.degree.setRange(1, 6)
        self.degree.setPrefix("Degree ")
        self.degree.setToolTip("1 is a straight line")
        self.band = QCheckBox("95% band")
        self.band.setToolTip("Shade where the curve itself lies with 95% confidence")
        self.row = side_by_side(self.fit, self.model, self.degree, self.band)
        self.fit.toggled.connect(self.enable)
        self.fit.toggled.connect(self.changed)
        self.model.currentIndexChanged.connect(self.enable)
        self.model.currentIndexChanged.connect(self.changed)
        self.degree.valueChanged.connect(self.changed)
        self.band.toggled.connect(self.changed)
        self.enable()

    def enable(self) -> None:
        """The model and the band need Fit ticked; the degree, a polynomial too."""
        self.model.setEnabled(self.fit.isChecked())
        self.band.setEnabled(self.fit.isChecked())
        self.degree.setEnabled(self.fit.isChecked() and self.model.currentData() == "polynomial")
