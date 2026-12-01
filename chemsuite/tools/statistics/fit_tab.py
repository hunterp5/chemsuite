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
"""The Curve Fit tab: a least-squares fit of one column on another."""

from __future__ import annotations

from PySide6.QtWidgets import QPlainTextEdit, QSpinBox, QVBoxLayout, QWidget

from chemsuite.analysis.statistics import CURVE_MODELS, fit_curve

from .common import (
    Rows,
    choice_combo,
    column_combo,
    form,
    refill,
    restore_data,
    restore_number,
    restore_text,
)

MODEL_TIPS = {
    "polynomial": "A straight line (degree 1) or a curve with up to 5 bends.",
    "exponential": "Fitted on the values themselves (not their logs); needs every y above 0.",
    "logx": "Needs every x above 0.",
    "power": "A straight line on log-log axes; needs every x and y above 0.",
}


class FitTab(QWidget):
    def __init__(self, panel: Rows) -> None:
        super().__init__()
        self.panel = panel
        self.x = column_combo()
        self.y = column_combo()
        self.model = choice_combo(CURVE_MODELS, MODEL_TIPS)
        self.degree = QSpinBox()
        self.degree.setRange(1, 6)
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        layout_form = form()
        layout_form.addRow("X:", self.x)
        layout_form.addRow("Y:", self.y)
        layout_form.addRow("Model:", self.model)
        layout_form.addRow("Degree:", self.degree)
        layout = QVBoxLayout(self)
        layout.addLayout(layout_form)
        layout.addWidget(self.report, 1)
        for signal in (
            self.x.currentIndexChanged,
            self.y.currentIndexChanged,
            self.model.currentIndexChanged,
            self.degree.valueChanged,
        ):
            signal.connect(lambda *_: self.refresh())

    def fill_columns(self) -> None:
        names = self.panel.number_columns()
        refill(self.x, names)
        refill(self.y, names)
        if self.y.currentIndex() == 0 and len(names) > 1 and self.x.currentIndex() == 0:
            self.y.setCurrentIndex(1)

    def state(self) -> dict:
        return {
            "x": self.x.currentText(),
            "y": self.y.currentText(),
            "model": self.model.currentData(),
            "degree": self.degree.value(),
        }

    def set_state(self, state: dict) -> None:
        widgets = (self.x, self.y, self.model, self.degree)
        for widget in widgets:
            widget.blockSignals(True)
        restore_text(self.x, state.get("x"))
        restore_text(self.y, state.get("y"))
        restore_data(self.model, state.get("model"))
        restore_number(self.degree, state.get("degree"))
        for widget in widgets:
            widget.blockSignals(False)

    def refresh(self) -> None:
        self.degree.setEnabled(self.model.currentData() == "polynomial")
        x, y = self.x.currentText(), self.y.currentText()
        if not x or not y:
            self.report.setPlainText("Needs number columns.")
            return
        oids = self.panel.oids()
        result = fit_curve(
            self.panel.values(x, oids),
            self.panel.values(y, oids),
            self.model.currentData(),
            degree=self.degree.value(),
            x_name=x,
            y_name=y,
        )
        self.report.setPlainText(result.report())
