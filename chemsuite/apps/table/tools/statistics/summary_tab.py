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

from chemsuite.apps.table.statistics.columns import SUMMARY_FIELDS, Summary, summarize
from chemsuite.apps.table.statistics.group_tests import summarize_groups

from .common import Rows, copy_table, number_text, read_only


class SummaryTab(QWidget):
    """N, missing, mean, SD, percentiles, skew and kurtosis for every number column, and for
    each group of rows when the panel groups them."""

    def __init__(self, panel: Rows) -> None:
        super().__init__()
        self.panel = panel
        self.grid = QTableWidget(0, 0)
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

    def _headers(self, grouped: bool) -> None:
        heads = (["Group"] if grouped else []) + [f[0] for f in SUMMARY_FIELDS]
        tips = ([""] if grouped else []) + [f[2] for f in SUMMARY_FIELDS]
        self.grid.setColumnCount(len(heads))
        self.grid.setHorizontalHeaderLabels(heads)
        for i, tip in enumerate(tips):
            self.grid.horizontalHeaderItem(i).setToolTip(tip)

    def refresh(self) -> None:
        names = self.panel.number_columns()
        oids = self.panel.oids()
        groups = self.panel.groups(oids)
        problem = groups.problem if groups is not None else ""
        grouped = groups is not None and not problem
        rows: list[tuple[str, str, Summary]] = []
        for name in names if not problem else []:
            values = self.panel.values(name, oids)
            if grouped:
                found = summarize_groups(name, values, groups.codes, groups.labels)
                rows += [(name, g, s) for g, s in zip(groups.labels, found, strict=True)]
            else:
                rows.append((name, "", summarize(name, values)))
        self._headers(grouped)
        self.grid.setRowCount(len(rows))
        self.grid.setVerticalHeaderLabels([name for name, _g, _s in rows])
        right = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter
        for row, (_name, group, summary) in enumerate(rows):
            fields = asdict(summary)
            cells = [QTableWidgetItem(group)] if grouped else []
            for _h, attr, _help in SUMMARY_FIELDS:
                item = QTableWidgetItem(number_text(fields[attr]))
                item.setTextAlignment(right)
                cells.append(item)
            for col, item in enumerate(cells):
                self.grid.setItem(row, col, item)
        self.grid.resizeColumnsToContents()
        self.note.setText(problem or ("" if names else "No number columns."))
        self.note.setToolTip(
            "" if names else "Calculate descriptors, or convert a column to numbers."
        )

    def _histogram(self, row: int, _column: int) -> None:
        name = self.grid.verticalHeaderItem(row).text()
        plot = self.panel.ctx.open_tool("histogram")
        plot.set_spec(x=name)
