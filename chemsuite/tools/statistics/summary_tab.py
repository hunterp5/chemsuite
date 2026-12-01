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
"""The Summary tab: one row per number column."""

from __future__ import annotations

from dataclasses import asdict

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.analysis.statistics import SUMMARY_FIELDS, summarize

from .common import Rows, copy_table, number_text, read_only


class SummaryTab(QWidget):
    """N, missing, mean, SD, percentiles, skew and kurtosis for every number column."""

    def __init__(self, panel: Rows) -> None:
        super().__init__()
        self.panel = panel
        self.grid = QTableWidget(0, len(SUMMARY_FIELDS))
        self.grid.setHorizontalHeaderLabels([f[0] for f in SUMMARY_FIELDS])
        for i, (_h, _a, help_text) in enumerate(SUMMARY_FIELDS):
            if help_text:
                self.grid.horizontalHeaderItem(i).setToolTip(help_text)
        read_only(self.grid)
        self.grid.setToolTip("Double-click a column to see its histogram.")
        self.grid.cellDoubleClicked.connect(self._histogram)
        self.note = QLabel()
        copy = QPushButton("Copy Table")
        copy.setToolTip("Copy the table as tab-separated text, for a spreadsheet.")
        copy.clicked.connect(lambda: copy_table(self.grid))
        bottom = QHBoxLayout()
        bottom.addWidget(self.note, 1)
        bottom.addWidget(copy)
        layout = QVBoxLayout(self)
        layout.addWidget(self.grid, 1)
        layout.addLayout(bottom)

    def refresh(self) -> None:
        names = self.panel.number_columns()
        oids = self.panel.oids()
        self.grid.setRowCount(len(names))
        self.grid.setVerticalHeaderLabels(names)
        for row, name in enumerate(names):
            summary = asdict(summarize(name, self.panel.values(name, oids)))
            for col, (_h, attr, _help) in enumerate(SUMMARY_FIELDS):
                item = QTableWidgetItem(number_text(summary[attr]))
                item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.grid.setItem(row, col, item)
        self.grid.resizeColumnsToContents()
        self.note.setText("" if names else "No number columns.")
        self.note.setToolTip(
            "" if names else "Calculate descriptors, or convert a column to numbers."
        )

    def _histogram(self, row: int, _column: int) -> None:
        name = self.grid.verticalHeaderItem(row).text()
        plot = self.panel.ctx.open_tool("histogram")
        plot.set_spec(x=name)
