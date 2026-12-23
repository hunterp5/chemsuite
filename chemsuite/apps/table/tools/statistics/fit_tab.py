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
"""The Curve Fit tab: a least-squares fit of one column on another, per group if grouped."""

from __future__ import annotations

import math

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QLabel,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.table.model.table.columns import NumberColumn
from chemsuite.apps.table.statistics.columns import CURVE_MODELS, CurveFit
from chemsuite.apps.table.statistics.group_tests import fit_by_group, fitted_values
from chemsuite.ui.widgets.flow_layout import FlowRow

from .common import (
    Groups,
    Rows,
    choice_combo,
    column_combo,
    copy_table,
    form,
    number_text,
    read_only,
    refill,
    restore_data,
    restore_number,
    restore_text,
)
from .plots import embedded_plot, show_spec, split

MODEL_TIPS = {
    "polynomial": "A straight line (degree 1) or a curve with up to 5 bends.",
    "exponential": "Fitted on the values themselves (not their logs); needs every y above 0.",
    "logx": "Needs every x above 0.",
    "power": "A straight line on log-log axes; needs every x and y above 0.",
}
HEADINGS = ("Equation", "N", "R²", "RMSE")
#: decimals of the Fitted and Residual columns
DECIMALS = 4


class FitTab(QWidget):
    def __init__(self, panel: Rows) -> None:
        super().__init__()
        self.panel = panel
        self.fits: list[tuple[str, CurveFit]] = []
        self.x = column_combo()
        self.y = column_combo()
        self.model = choice_combo(CURVE_MODELS, MODEL_TIPS)
        self.degree = QSpinBox()
        self.degree.setRange(1, 6)
        self.note = QLabel()
        self.note.setWordWrap(True)
        self.grid = QTableWidget(0, len(HEADINGS))
        read_only(self.grid)
        self.grid.verticalHeader().setVisible(False)
        self.grid.horizontalHeader().setStretchLastSection(True)
        copy = QPushButton("Copy Table")
        copy.setToolTip("Copy the fits as tab-separated text, for a spreadsheet.")
        copy.clicked.connect(lambda: copy_table(self.grid))
        self.add_button = QPushButton("Add Fit Columns")
        self.add_button.setToolTip(
            "<Y> Fitted: each row's value on its curve (its group's, when grouped). "
            "<Y> Residual: Y minus it."
        )
        self.add_button.clicked.connect(lambda: self.add_columns())
        buttons = FlowRow()  # wraps when the panel is docked narrow
        buttons.addWidget(self.add_button)
        buttons.addWidget(copy)
        results = QWidget()
        inner = QVBoxLayout(results)
        inner.setContentsMargins(0, 0, 0, 0)
        inner.addWidget(self.note)
        inner.addWidget(self.grid, 1)
        inner.addWidget(buttons)
        self.plot = embedded_plot(panel.ctx, panel.grouped_oids, "scatter")
        layout_form = form()
        layout_form.addRow("X:", self.x)
        layout_form.addRow("Y:", self.y)
        layout_form.addRow("Model:", self.model)
        layout_form.addRow("Degree:", self.degree)
        layout = QVBoxLayout(self)
        layout.addLayout(layout_form)
        layout.addWidget(split(results, self.plot), 1)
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

    # -- fitting ------------------------------------------------------------------------------
    def _fit(self) -> tuple[np.ndarray, Groups | None, str]:
        """Fit :attr:`fits` over the panel's rows: ``(oids, groups, problem)``."""
        self.fits = []
        x, y = self.x.currentText(), self.y.currentText()
        oids = self.panel.oids()
        if not x or not y:
            return oids, None, "Needs number columns."
        groups = self.panel.groups(oids)
        if groups is not None and groups.problem:
            return oids, None, groups.problem
        self.fits = fit_by_group(
            self.panel.values(x, oids),
            self.panel.values(y, oids),
            None if groups is None else groups.codes,
            [] if groups is None else groups.labels,
            self.model.currentData(),
            degree=self.degree.value(),
            x_name=x,
            y_name=y,
        )
        return oids, groups, ""

    def refresh(self) -> None:
        polynomial = self.model.currentData() == "polynomial"
        self.degree.setEnabled(polynomial)
        _oids, groups, problem = self._fit()
        self.note.setText(problem)
        self.note.setVisible(bool(problem))
        self._show_fits(grouped=groups is not None)
        self.add_button.setEnabled(any(fit.ok for _label, fit in self.fits))
        show_spec(
            self.plot,
            kind="scatter",
            x=self.x.currentText() or None,
            y=self.y.currentText() or None,
            color=None if groups is None else groups.column,
            fit=True,
            fit_model=self.model.currentData(),
            fit_degree=self.degree.value() if polynomial else 1,
        )

    def _show_fits(self, *, grouped: bool) -> None:
        heads = (["Group"] if grouped else []) + list(HEADINGS)
        self.grid.setColumnCount(len(heads))
        self.grid.setHorizontalHeaderLabels(heads)
        self.grid.setRowCount(len(self.fits))
        right = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        for row, (label, fit) in enumerate(self.fits):
            cells = [QTableWidgetItem(label)] if grouped else []
            cells.append(QTableWidgetItem(fit.equation if fit.ok else fit.message))
            for value in (fit.n, fit.r2, fit.rmse):
                shown = fit.ok and (isinstance(value, int) or math.isfinite(value))
                item = QTableWidgetItem(number_text(value) if shown else "")
                item.setTextAlignment(right)
                cells.append(item)
            for col, item in enumerate(cells):
                self.grid.setItem(row, col, item)
        self.grid.resizeColumnsToContents()

    # -- writing ------------------------------------------------------------------------------
    def add_columns(self) -> dict[str, str]:
        """Add "<Y> Fitted" and "<Y> Residual" for the rows in scope, as one undo step."""
        oids, groups, problem = self._fit()
        if problem or not any(fit.ok for _label, fit in self.fits):
            return {}
        x, y = self.x.currentText(), self.y.currentText()
        codes = None if groups is None else groups.codes
        fitted = fitted_values(self.panel.values(x, oids), self.fits, codes)
        residual = self.panel.values(y, oids) - fitted
        ctx = self.panel.ctx
        names = ctx.apply_results(
            {
                f"{y} Fitted": (oids, NumberColumn.from_floats(fitted, DECIMALS)),
                f"{y} Residual": (oids, NumberColumn.from_floats(residual, DECIMALS)),
            },
            label=f"Fit {y} on {x}",
        )
        ctx.show_message(f"Added {' and '.join(names.values())}")
        return names
