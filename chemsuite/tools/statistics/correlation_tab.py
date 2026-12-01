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
"""The Correlation tab: a colored matrix of pairwise correlations."""

from __future__ import annotations

import math

from PySide6.QtCore import Qt
from PySide6.QtGui import QBrush, QColor
from PySide6.QtWidgets import (
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.analysis.statistics import CORRELATION_METHODS, Correlation, correlation_matrix
from chemsuite.app.shell.jobs import QUICK
from chemsuite.app.widgets.flow_layout import FlowRow, field

from .common import Rows, choice_combo, copy_table, read_only, restore_data

#: Correlations above this many cells (rows × columns) wait for the Calculate button.
AUTO_CORRELATION_CELLS = 2_000_000

METHOD_TIPS = {
    "pearson": "Linear association between the values.",
    "spearman": "Association between the ranks: any steadily rising or falling relationship, "
    "and less swayed by outliers.",
}


def correlation_color(r: float) -> QColor:
    """Blue for negative, white for none, red for positive."""
    if not math.isfinite(r):
        return QColor(235, 235, 235)
    t = min(1.0, abs(r))
    if r >= 0:
        return QColor(255, int(255 - 155 * t), int(255 - 175 * t))
    return QColor(int(255 - 175 * t), int(255 - 125 * t), 255)


class CorrelationTab(QWidget):
    """Pairwise correlations of every number column; double-click a cell for its scatter."""

    def __init__(self, panel: Rows) -> None:
        super().__init__()
        self.panel = panel
        self.result: Correlation | None = None
        self.job = None
        self.method = choice_combo(CORRELATION_METHODS, METHOD_TIPS)
        self.calculate_button = QPushButton("Calculate")
        self.note = QLabel()
        self.grid = QTableWidget(0, 0)
        read_only(self.grid)
        self.grid.horizontalHeader().setDefaultSectionSize(64)
        self.grid.cellDoubleClicked.connect(self._scatter)
        copy = QPushButton("Copy Table")
        copy.setToolTip("Copy the matrix as tab-separated text, for a spreadsheet.")
        copy.clicked.connect(lambda: copy_table(self.grid))
        top = FlowRow()
        top.addWidget(field("Method:", self.method))
        top.addWidget(self.calculate_button)
        top.addWidget(copy)
        self.note.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.addWidget(top)
        layout.addWidget(self.note)
        layout.addWidget(self.grid, 1)
        self.method.currentIndexChanged.connect(lambda _i: self.refresh())
        self.calculate_button.clicked.connect(lambda: self.calculate())

    def state(self) -> dict:
        return {"method": self.method.currentData()}

    def set_state(self, state: dict) -> None:
        self.method.blockSignals(True)
        restore_data(self.method, state.get("method"))
        self.method.blockSignals(False)

    def refresh(self) -> None:
        names = self.panel.number_columns()
        cells = len(self.panel.oids()) * len(names)
        if cells <= AUTO_CORRELATION_CELLS:
            self.calculate(background=False)
        else:
            self.note.setText("The data changed: press Calculate.")

    def calculate(self, *, background: bool = True):
        self.cancel()
        panel = self.panel
        names = panel.number_columns()
        oids = panel.oids()
        columns = [panel.values(n, oids) for n in names]
        method = self.method.currentData()
        if not background:
            self.display(correlation_matrix(names, columns, method))
            return None

        def work(job):
            return correlation_matrix(
                names, columns, method, progress=job.report, cancel=job.cancel_token
            )

        self.job = panel.ctx.run("Calculating correlations…", work, self.display, lane=QUICK)
        return self.job

    def cancel(self) -> None:
        if self.job is not None and self.job.running:
            self.job.cancel()
        self.job = None

    def display(self, result: Correlation) -> None:
        self.result = result
        names = list(result.names)
        grid = self.grid
        grid.setRowCount(len(names))
        grid.setColumnCount(len(names))
        grid.setHorizontalHeaderLabels(names)
        grid.setVerticalHeaderLabels(names)
        for i in range(len(names)):
            for j in range(len(names)):
                r = float(result.r[i, j])
                item = QTableWidgetItem("" if not math.isfinite(r) else f"{r:.2f}")
                item.setBackground(QBrush(correlation_color(r)))
                item.setForeground(QBrush(QColor(20, 20, 20)))
                item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                tip = f"{names[i]} vs {names[j]}\nr = {r:.4f}\nn = {result.n[i, j]:,}"
                item.setToolTip(tip if i == j else f"{tip}\nDouble-click to plot the pair.")
                grid.setItem(i, j, item)
        grid.resizeColumnsToContents()
        self.note.setText("" if names else "No number columns.")

    def _scatter(self, row: int, column: int) -> None:
        if self.result is None or row == column:
            return
        plot = self.panel.ctx.open_tool("scatter")
        plot.set_spec(x=self.result.names[column], y=self.result.names[row])
