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
"""The Outliers tab: the values of one column that a chosen rule flags."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from PySide6.QtWidgets import (
    QDoubleSpinBox,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.table.model.table.columns import TEXT
from chemsuite.apps.table.statistics.columns import OUTLIER_METHODS, Outliers, find_outliers
from chemsuite.apps.table.statistics.group_tests import find_outliers_by_group
from chemsuite.ui.widgets.flow_layout import FlowRow

from .common import (
    Groups,
    Rows,
    choice_combo,
    column_combo,
    form,
    number_text,
    read_only,
    refill,
    restore_data,
    restore_number,
    restore_text,
)
from .plots import embedded_plot, show_spec, split

MAX_OUTLIERS_LISTED = 1000
ROW_LABEL = "(row number)"

METHOD_TIPS = {
    "iqr": "Values more than k interquartile ranges below Q1 or above Q3 (Tukey 1977).",
    "zscore": "Values more than the threshold standard deviations from the mean. The outliers "
    "themselves widen the SD, so a large one can hide a smaller one.",
    "modified_z": "Like the Z-score, but from the median and the median absolute deviation, "
    "which outliers barely move (Iglewicz and Hoaglin 1993).",
}


@dataclass(frozen=True)
class Found:
    """The outliers found in one column over the panel's rows."""

    column: str
    oids: np.ndarray
    values: np.ndarray
    result: Outliers
    groups: Groups | None


class OutlierTab(QWidget):
    def __init__(self, panel: Rows) -> None:
        super().__init__()
        self.panel = panel
        self.flagged = np.empty(0, dtype=np.int64)
        self.column = column_combo()
        self.method = choice_combo(
            {key: title for key, (title, _label, _default) in OUTLIER_METHODS.items()},
            METHOD_TIPS,
        )
        self.threshold = QDoubleSpinBox()
        self.threshold.setRange(0.1, 100.0)
        self.threshold.setSingleStep(0.5)
        self.label_column = column_combo()
        self.label_column.setToolTip("The text column that names each row in the list.")
        self.description = QLabel()
        self.description.setWordWrap(True)
        self.grid = QTableWidget(0, 2)
        self.grid.setHorizontalHeaderLabels(["Row", "Value"])
        read_only(self.grid)
        self.grid.horizontalHeader().setStretchLastSection(True)
        self.select_button = QPushButton("Select These Rows")
        self.select_button.clicked.connect(self.select_rows)
        self.add_button = QPushButton("Add Flag Column")
        self.add_button.setToolTip(
            'Add "<column> Outlier": yes or no for each row with a number, over the rows chosen.'
        )
        self.add_button.clicked.connect(lambda: self.add_column())
        layout_form = form()
        layout_form.addRow("Column:", self.column)
        layout_form.addRow("Method:", self.method)
        self.threshold_label = QLabel()
        layout_form.addRow(self.threshold_label, self.threshold)
        layout_form.addRow("Label rows by:", self.label_column)
        bottom = FlowRow()  # wraps when the panel is docked narrow
        bottom.addWidget(self.add_button)
        bottom.addWidget(self.select_button)
        results = QWidget()
        inner = QVBoxLayout(results)
        inner.setContentsMargins(0, 0, 0, 0)
        inner.addWidget(self.description)
        inner.addWidget(self.grid, 1)
        inner.addWidget(bottom)
        self.plot = embedded_plot(panel.ctx, panel.grouped_oids, "box")
        layout = QVBoxLayout(self)
        layout.addLayout(layout_form)
        layout.addWidget(split(results, self.plot), 1)
        self.method.currentIndexChanged.connect(self._method_changed)
        for signal in (
            self.column.currentIndexChanged,
            self.threshold.valueChanged,
            self.label_column.currentIndexChanged,
        ):
            signal.connect(lambda *_: self.refresh())
        self._method_changed()

    def fill_columns(self) -> None:
        refill(self.column, self.panel.number_columns())
        table = self.panel.table
        texts = [n for n in table.column_names if table.kind(n) == TEXT]
        refill(self.label_column, texts, blank=ROW_LABEL)
        if self.label_column.currentText() == ROW_LABEL:
            preferred = next((n for n in ("ID", "Name", "Title") if n in texts), None)
            if preferred:
                self.label_column.setCurrentText(preferred)

    def _show_threshold_label(self) -> None:
        _title, label, _default = OUTLIER_METHODS[self.method.currentData()]
        self.threshold_label.setText(f"{label[0].upper()}{label[1:]}:")

    def _method_changed(self, *_args) -> None:
        self._show_threshold_label()
        self.threshold.blockSignals(True)
        self.threshold.setValue(OUTLIER_METHODS[self.method.currentData()][2])
        self.threshold.blockSignals(False)
        self.refresh()

    def state(self) -> dict:
        return {
            "column": self.column.currentText(),
            "method": self.method.currentData(),
            "threshold": self.threshold.value(),
            "label": self.label_column.currentText(),
        }

    def set_state(self, state: dict) -> None:
        widgets = (self.column, self.method, self.threshold, self.label_column)
        for widget in widgets:
            widget.blockSignals(True)
        restore_text(self.column, state.get("column"))
        restore_data(self.method, state.get("method"))
        self._show_threshold_label()
        restore_number(self.threshold, state.get("threshold"))
        restore_text(self.label_column, state.get("label"))
        for widget in widgets:
            widget.blockSignals(False)

    def _find(self) -> Found | str:
        """The outliers among the panel's rows, or the problem that stops the search."""
        name = self.column.currentText()
        if not name:
            return "No number columns."
        panel = self.panel
        oids = panel.oids()
        groups = panel.groups(oids)
        if groups is not None and groups.problem:
            return groups.problem
        values = panel.values(name, oids)
        method, threshold = self.method.currentData(), self.threshold.value()
        if groups is None:
            result = find_outliers(values, method, threshold)
        else:
            result = find_outliers_by_group(values, groups.codes, groups.labels, method, threshold)
        return Found(name, oids, values, result, groups)

    def refresh(self) -> None:
        self.grid.setRowCount(0)
        self.flagged = np.empty(0, dtype=np.int64)
        found = self._find()
        self.plot.setVisible(not isinstance(found, str))
        if isinstance(found, str):
            self.description.setText(found)
            self.select_button.setEnabled(False)
            self.add_button.setEnabled(False)
            return
        values, groups = found.values, found.groups
        if groups is None:
            centers = np.full(len(values), np.nanmedian(values) if len(values) else np.nan)
        else:
            centers = _group_medians(values, groups.codes, len(groups.labels))
        hits = np.flatnonzero(found.result.mask)
        hits = hits[np.argsort(-np.abs(values[hits] - centers[hits]))]  # most extreme first
        self.flagged = found.oids[hits]
        shown = hits[:MAX_OUTLIERS_LISTED]
        label = self.label_column.currentText()
        labels = self.panel.ctx.row_labels(None if label == ROW_LABEL else label, found.oids[shown])
        heads = ["Row", "Value"] + (["Group"] if groups is not None else [])
        self.grid.setColumnCount(len(heads))
        self.grid.setHorizontalHeaderLabels(heads)
        self.grid.setRowCount(len(shown))
        for i, (text, value) in enumerate(zip(labels, values[shown], strict=True)):
            self.grid.setItem(i, 0, QTableWidgetItem(text))
            self.grid.setItem(i, 1, QTableWidgetItem(number_text(float(value), 6)))
            if groups is not None:
                code = int(groups.codes[shown[i]])
                self.grid.setItem(i, 2, QTableWidgetItem(groups.labels[code]))
        more = f" (listing {MAX_OUTLIERS_LISTED:,})" if len(hits) > MAX_OUTLIERS_LISTED else ""
        self.description.setText(f"{found.result.description}\n{len(hits):,} outlier(s){more}")
        self.select_button.setEnabled(len(hits) > 0)
        self.add_button.setEnabled(bool(np.isfinite(values).any()))
        show_spec(
            self.plot, kind="box", x=None if groups is None else groups.column, y=found.column
        )

    def add_column(self) -> dict[str, str]:
        """Add "<column> Outlier" as one undo step: yes or no for each row judged, blank for a
        row without a number (or, when grouped, without a group)."""
        found = self._find()
        if isinstance(found, str):
            return {}
        flags = np.where(found.result.mask, "yes", "no").astype(object)
        flags[~np.isfinite(found.values)] = ""
        if found.groups is not None:
            flags[found.groups.codes < 0] = ""
        ctx = self.panel.ctx
        names = ctx.apply_results(
            {f"{found.column} Outlier": (found.oids, flags.tolist())},
            label=f"Flag outliers in {found.column}",
        )
        ctx.show_message(f"Added {', '.join(names.values())}")
        return names

    def select_rows(self) -> None:
        self.panel.ctx.selection.set(self.flagged.tolist(), "statistics")


def _group_medians(values: np.ndarray, codes: np.ndarray, groups: int) -> np.ndarray:
    """Each value's own group median (NaN for a row in no group)."""
    centers = np.full(len(values), np.nan)
    for g in range(groups):
        member = codes == g
        finite = values[member & np.isfinite(values)]
        if len(finite):
            centers[member] = np.median(finite)
    return centers
