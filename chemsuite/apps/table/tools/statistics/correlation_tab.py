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
"""The Correlation tab: pairwise correlations drawn as a heatmap."""

from __future__ import annotations

import math

from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import QCheckBox, QLabel, QPushButton, QVBoxLayout, QWidget

from chemsuite.apps.table.analysis.statistics import (
    CORRELATION_METHODS,
    Correlation,
    correlation_matrix,
)
from chemsuite.ui.shell.jobs import QUICK
from chemsuite.ui.widgets.flow_layout import FlowRow, field

from .common import Rows, choice_combo, restore_data
from .matrix_plot import MatrixPlot

#: Correlations above this many cells (rows × columns) wait for the Calculate button.
AUTO_CORRELATION_CELLS = 2_000_000

METHOD_TIPS = {
    "pearson": "Linear association between the values.",
    "spearman": "Association between the ranks: any steadily rising or falling relationship, "
    "and less swayed by outliers.",
}


def matrix_text(result: Correlation) -> str:
    """The matrix as tab-separated text with headers, r to two decimals (blank: none)."""
    names = list(result.names)
    lines = ["\t".join(["", *names])]
    for i, name in enumerate(names):
        cells = [f"{r:.2f}" if math.isfinite(r) else "" for r in map(float, result.r[i])]
        lines.append("\t".join([name, *cells]))
    return "\n".join(lines)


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
        self.cluster = QCheckBox("Cluster")
        self.cluster.setToolTip(
            "Order the columns so the strongly correlated ones, rising or falling together, "
            "sit next to each other (average linkage on 1 − |r|)"
        )
        self.plot = MatrixPlot()
        self.plot.cellDoubleClicked.connect(self._scatter)
        copy = QPushButton("Copy Table")
        copy.setToolTip("Copy the matrix as tab-separated text, for a spreadsheet.")
        copy.clicked.connect(self.copy)
        top = FlowRow()
        top.addWidget(field("Method:", self.method))
        top.addWidget(self.cluster)
        top.addWidget(self.calculate_button)
        top.addWidget(copy)
        self.note.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.addWidget(top)
        layout.addWidget(self.note)
        layout.addWidget(self.plot, 1)
        self.method.currentIndexChanged.connect(lambda _i: self.refresh())
        self.cluster.toggled.connect(lambda _on: self._draw())
        self.calculate_button.clicked.connect(lambda: self.calculate())

    def state(self) -> dict:
        return {"method": self.method.currentData(), "cluster": self.cluster.isChecked()}

    def set_state(self, state: dict) -> None:
        self.method.blockSignals(True)
        restore_data(self.method, state.get("method"))
        self.method.blockSignals(False)
        self.cluster.blockSignals(True)
        self.cluster.setChecked(state.get("cluster") is True)
        self.cluster.blockSignals(False)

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
        self._draw()
        self.note.setText("" if result.names else "No number columns.")

    def _draw(self) -> None:
        result = self.result
        if result is not None:
            self.plot.set_matrix(result.names, result.r, result.n, cluster=self.cluster.isChecked())

    def copy(self) -> str:
        """The matrix as tab-separated text (also put on the clipboard)."""
        text = matrix_text(self.result) if self.result is not None else ""
        QGuiApplication.clipboard().setText(text)
        return text

    def _scatter(self, row: int, column: int) -> None:
        if self.result is None or row == column:
            return
        plot = self.panel.ctx.open_tool("scatter")
        plot.set_spec(x=self.result.names[column], y=self.result.names[row])
