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
"""The Tests tab: hypothesis tests on one or two columns, or across the panel's groups."""

from __future__ import annotations

import math

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.table.statistics.columns import TESTS, TestResult, run_test
from chemsuite.apps.table.statistics.group_tests import GROUP_TESTS, compare_groups
from chemsuite.ui.widgets.flow_layout import compact

from .common import (
    Groups,
    Rows,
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

TEST_TIPS = {
    "welch_anova": "Do the groups' means differ? Does not assume equal variances. Each pair "
    "of groups is then compared by Games-Howell.",
    "anova": "Do the groups' means differ? Assumes every group has the same variance. Each "
    "pair is then compared by Tukey's HSD.",
    "kruskal": "Do some groups tend to have larger values than others? Makes no assumption "
    "about the distributions. Each pair is then compared by Dunn's test, adjusted by Holm.",
    "welch_t_groups": "Do two groups' means differ? Does not assume equal variances.",
    "mann_whitney_groups": "Does one group tend to have larger values than the other? Makes "
    "no assumption about the distributions.",
    "welch_t": "Do two columns' means differ? Does not assume equal variances.",
    "paired_t": "Does the mean difference between two columns, row by row, differ from 0?",
    "mann_whitney": "Does one column tend to have larger values than the other? Makes no "
    "assumption about the distributions.",
    "one_sample_t": "Does the column's mean differ from a given value?",
    "shapiro": "Are the values normally distributed? A small p (say below 0.05) suggests not.",
}
DEFAULT_GROUP_TEST = "welch_anova"
DEFAULT_TEST = "welch_t"
# Rows of the form.
TEST, COLUMN, GROUP_A, GROUP_B, SECOND, MEAN = range(6)


class HypothesisTab(QWidget):
    def __init__(self, panel: Rows) -> None:
        super().__init__()
        self.panel = panel
        self.test = QComboBox()
        compact(self.test, chars=12)
        self.a = column_combo()
        self.b = column_combo()
        self.group_a = column_combo()
        self.group_b = column_combo()
        self._wanted_groups: tuple[object, object] = (None, None)
        #: the group column the plot shows (None: no plot, as for the column tests)
        self._plotted: str | None = None
        self.mean = QDoubleSpinBox()
        self.mean.setRange(-1e9, 1e9)
        self.mean.setDecimals(4)
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        self.pairs = QTableWidget(0, 5)
        read_only(self.pairs)
        self.pairs.horizontalHeader().setStretchLastSection(True)
        self.pairs.verticalHeader().setVisible(False)
        self.copy_pairs = QPushButton("Copy Table")
        self.copy_pairs.setToolTip("Copy the pairs as tab-separated text, for a spreadsheet.")
        self.copy_pairs.clicked.connect(lambda: copy_table(self.pairs))
        self.form = form()
        self.form.addRow("Test:", self.test)
        self.form.addRow("Column:", self.a)
        self.form.addRow("Group:", self.group_a)
        self.form.addRow("vs:", self.group_b)
        self.form.addRow("Second column:", self.b)
        self.form.addRow("Compare with mean:", self.mean)
        copy_row = QHBoxLayout()
        copy_row.addStretch(1)
        copy_row.addWidget(self.copy_pairs)
        results = QWidget()
        inner = QVBoxLayout(results)
        inner.setContentsMargins(0, 0, 0, 0)
        inner.addWidget(self.report, 1)
        inner.addWidget(self.pairs, 2)
        inner.addLayout(copy_row)
        self.plot = embedded_plot(panel.ctx, panel.grouped_oids, "box")
        layout = QVBoxLayout(self)
        layout.addLayout(self.form)
        layout.addWidget(split(results, self.plot), 1)
        self.fill_tests(grouped=False)
        for signal in (
            self.test.currentIndexChanged,
            self.a.currentIndexChanged,
            self.b.currentIndexChanged,
            self.group_a.currentIndexChanged,
            self.group_b.currentIndexChanged,
            self.mean.valueChanged,
        ):
            signal.connect(lambda *_: self.refresh())

    # -- choices ------------------------------------------------------------------------------
    def fill_tests(self, *, grouped: bool) -> None:
        """List the group tests (while the panel groups rows) above the column tests."""
        had_groups = self.test.findData(DEFAULT_GROUP_TEST) >= 0
        current = self.test.currentData()
        self.test.blockSignals(True)
        self.test.clear()
        tests = {key: title for key, (title, _two) in GROUP_TESTS.items()} if grouped else {}
        for key, title in tests.items():
            self._add_test(key, title)
        if grouped:
            self.test.insertSeparator(self.test.count())
        for key, (title, _columns) in TESTS.items():
            self._add_test(key, title)
        if grouped and not had_groups:
            current = DEFAULT_GROUP_TEST  # grouping just turned on: compare the groups
        index = self.test.findData(current)
        self.test.setCurrentIndex(index if index >= 0 else self.test.findData(DEFAULT_TEST))
        self.test.blockSignals(False)

    def _add_test(self, key: str, title: str) -> None:
        self.test.addItem(title, key)
        self.test.setItemData(self.test.count() - 1, TEST_TIPS[key], Qt.ItemDataRole.ToolTipRole)

    def fill_columns(self) -> None:
        names = self.panel.number_columns()
        refill(self.a, names)
        refill(self.b, names)
        if self.a.currentIndex() == self.b.currentIndex() and len(names) > 1:
            self.b.setCurrentIndex(1)

    def _fill_groups(self, labels: list[str]) -> None:
        """List *labels* in both group combos, keeping (or restoring) the choices, and never
        leave the two on the same group when there is another."""
        refill(self.group_a, labels)
        refill(self.group_b, labels)
        wanted_a, wanted_b = self._wanted_groups
        self._wanted_groups = (None, None)
        self.group_a.blockSignals(True)
        self.group_b.blockSignals(True)
        restore_text(self.group_a, wanted_a)
        restore_text(self.group_b, wanted_b)
        if self.group_a.currentIndex() == self.group_b.currentIndex() and len(labels) > 1:
            self.group_b.setCurrentIndex(1 if self.group_a.currentIndex() == 0 else 0)
        self.group_a.blockSignals(False)
        self.group_b.blockSignals(False)

    # -- saving -------------------------------------------------------------------------------
    def state(self) -> dict:
        return {
            "test": self.test.currentData(),
            "a": self.a.currentText(),
            "b": self.b.currentText(),
            "group_a": self.group_a.currentText(),
            "group_b": self.group_b.currentText(),
            "mean": self.mean.value(),
        }

    def set_state(self, state: dict) -> None:
        """Restore the choices; the panel lists the tests for its grouping first."""
        widgets = (self.test, self.a, self.b, self.mean)
        for widget in widgets:
            widget.blockSignals(True)
        restore_data(self.test, state.get("test"))
        restore_text(self.a, state.get("a"))
        restore_text(self.b, state.get("b"))
        restore_number(self.mean, state.get("mean"))
        for widget in widgets:
            widget.blockSignals(False)
        self._wanted_groups = (state.get("group_a"), state.get("group_b"))

    # -- running ------------------------------------------------------------------------------
    def _show_fields(self, test: str) -> None:
        group_test = test in GROUP_TESTS
        two_groups = group_test and GROUP_TESTS[test][1]
        self.form.setRowVisible(GROUP_A, two_groups)
        self.form.setRowVisible(GROUP_B, two_groups)
        self.form.setRowVisible(SECOND, not group_test and TESTS[test][1] == 2)
        self.form.setRowVisible(MEAN, test == "one_sample_t")

    def refresh(self) -> None:
        test = self.test.currentData()
        self._show_fields(test)
        self._plotted = None
        self._show(self._run(test))
        self._show_plot()

    def _show_plot(self) -> None:
        """The column's spread in each group, for the tests that compare groups."""
        self.plot.setVisible(self._plotted is not None)
        if self._plotted is not None:
            show_spec(self.plot, kind="box", x=self._plotted, y=self.a.currentText())

    def _run(self, test: str) -> TestResult:
        a, b = self.a.currentText(), self.b.currentText()
        if not a:
            return TestResult(False, ["Needs number columns."])
        oids = self.panel.oids()
        if test in GROUP_TESTS:
            groups = self.panel.groups(oids)
            if groups is None:
                return TestResult(False, ["Choose a Group by column."])
            return self._compare(test, groups, a, oids)
        two = TESTS[test][1] == 2
        if two and not b:
            return TestResult(False, ["Needs number columns."])
        return run_test(
            test,
            self.panel.values(a, oids),
            self.panel.values(b, oids) if two else None,
            a_name=a,
            b_name=b,
            mean=self.mean.value(),
        )

    def _compare(self, test: str, groups: Groups, column: str, oids) -> TestResult:
        if groups.problem:
            return TestResult(False, [groups.problem])
        self._plotted = groups.column
        self._fill_groups(groups.labels)
        return compare_groups(
            test,
            self.panel.values(column, oids),
            groups.codes,
            groups.labels,
            a=self.group_a.currentText(),
            b=self.group_b.currentText(),
            name=column,
        )

    def _show(self, result: TestResult) -> None:
        self.report.setPlainText(result.report())
        pairs = result.pairs
        self.pairs.setVisible(bool(pairs))
        self.copy_pairs.setVisible(bool(pairs))
        self.pairs.setRowCount(len(pairs))
        self.pairs.setHorizontalHeaderLabels(
            ["Group", "vs", result.pair_measure, "95% CI", "p (adjusted)"]
        )
        right = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        for row, pair in enumerate(pairs):
            interval = (
                f"{pair.low:.4g} to {pair.high:.4g}"
                if math.isfinite(pair.low) and math.isfinite(pair.high)
                else ""
            )
            p = "< 0.0001" if pair.p < 1e-4 else f"{pair.p:.4f}"
            cells = [pair.a, pair.b, number_text(pair.difference), interval, p]
            for col, text in enumerate(cells):
                item = QTableWidgetItem(text)
                if col >= 2:
                    item.setTextAlignment(right)
                self.pairs.setItem(row, col, item)
        self.pairs.resizeColumnsToContents()
