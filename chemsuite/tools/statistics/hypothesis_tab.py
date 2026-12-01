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
"""The Tests tab: hypothesis tests on one or two columns."""

from __future__ import annotations

from PySide6.QtWidgets import QDoubleSpinBox, QPlainTextEdit, QVBoxLayout, QWidget

from chemsuite.analysis.statistics import TESTS, run_test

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

TEST_TIPS = {
    "welch_t": "Do two columns' means differ? Does not assume equal variances.",
    "paired_t": "Does the mean difference between two columns, row by row, differ from 0?",
    "mann_whitney": "Does one column tend to have larger values than the other? Makes no "
    "assumption about the distributions.",
    "one_sample_t": "Does the column's mean differ from a given value?",
    "shapiro": "Are the values normally distributed? A small p (say below 0.05) suggests not.",
}


class HypothesisTab(QWidget):
    def __init__(self, panel: Rows) -> None:
        super().__init__()
        self.panel = panel
        self.test = choice_combo(
            {key: title for key, (title, _columns) in TESTS.items()}, TEST_TIPS
        )
        self.a = column_combo()
        self.b = column_combo()
        self.mean = QDoubleSpinBox()
        self.mean.setRange(-1e9, 1e9)
        self.mean.setDecimals(4)
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        self.form = form()
        self.form.addRow("Test:", self.test)
        self.form.addRow("Column:", self.a)
        self.form.addRow("Second column:", self.b)
        self.form.addRow("Compare with mean:", self.mean)
        layout = QVBoxLayout(self)
        layout.addLayout(self.form)
        layout.addWidget(self.report, 1)
        for signal in (
            self.test.currentIndexChanged,
            self.a.currentIndexChanged,
            self.b.currentIndexChanged,
            self.mean.valueChanged,
        ):
            signal.connect(lambda *_: self.refresh())

    def fill_columns(self) -> None:
        names = self.panel.number_columns()
        refill(self.a, names)
        refill(self.b, names)
        if self.a.currentIndex() == self.b.currentIndex() and len(names) > 1:
            self.b.setCurrentIndex(1)

    def state(self) -> dict:
        return {
            "test": self.test.currentData(),
            "a": self.a.currentText(),
            "b": self.b.currentText(),
            "mean": self.mean.value(),
        }

    def set_state(self, state: dict) -> None:
        widgets = (self.test, self.a, self.b, self.mean)
        for widget in widgets:
            widget.blockSignals(True)
        restore_data(self.test, state.get("test"))
        restore_text(self.a, state.get("a"))
        restore_text(self.b, state.get("b"))
        restore_number(self.mean, state.get("mean"))
        for widget in widgets:
            widget.blockSignals(False)

    def refresh(self) -> None:
        test = self.test.currentData()
        two = TESTS[test][1] == 2
        self.form.setRowVisible(2, two)
        self.form.setRowVisible(3, test == "one_sample_t")
        a, b = self.a.currentText(), self.b.currentText()
        if not a or (two and not b):
            self.report.setPlainText("Needs number columns.")
            return
        oids = self.panel.oids()
        result = run_test(
            test,
            self.panel.values(a, oids),
            self.panel.values(b, oids) if two else None,
            a_name=a,
            b_name=b,
            mean=self.mean.value(),
        )
        self.report.setPlainText(result.report())
