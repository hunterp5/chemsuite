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
"""Widgets and helpers the Statistics tabs share, and the panel interface they rely on."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Protocol

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QSpinBox,
    QTableWidget,
)

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table import Table
from chemsuite.ui.widgets.flow_layout import compact

#: Group by refuses a column with more distinct values than this.
MAX_GROUPS = 40


@dataclass(frozen=True)
class Groups:
    """The rows split by a column's values: *codes* index *labels*, −1 for a blank cell."""

    column: str
    codes: np.ndarray = field(default_factory=lambda: np.empty(0, dtype=np.int64))
    labels: list[str] = field(default_factory=list)
    too_many: bool = False

    @property
    def problem(self) -> str:
        if self.too_many:
            return f"{self.column} has more than {MAX_GROUPS} groups."
        return "" if self.labels else f"{self.column} has no values in these rows."


class Rows(Protocol):
    """What a tab needs from the panel: the context, the rows chosen and their numbers."""

    ctx: ToolContext
    table: Table

    def oids(self) -> np.ndarray: ...

    def grouped_oids(self) -> np.ndarray:
        """The rows in a group (all of them when not grouped)."""
        ...

    def group_column(self) -> str | None:
        """The Group by column, or None."""
        ...

    def groups(self, oids: np.ndarray) -> Groups | None:
        """*oids* split by the Group by column, or None when nothing is chosen."""
        ...

    def values(self, name: str, oids: np.ndarray | None = None) -> np.ndarray: ...

    def number_columns(self) -> list[str]: ...


def number_text(value: float, digits: int = 4) -> str:
    if isinstance(value, int | np.integer):
        return f"{value:,}"
    return "" if not math.isfinite(value) else f"{value:.{digits}g}"


def read_only(table: QTableWidget) -> None:
    table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectItems)
    table.verticalHeader().setDefaultSectionSize(22)


def copy_table(widget: QTableWidget) -> str:
    """The table as tab-separated text with headers (also put on the clipboard)."""
    columns = range(widget.columnCount())
    head = [""] + [widget.horizontalHeaderItem(c).text() for c in columns]
    lines = ["\t".join(head)]
    for r in range(widget.rowCount()):
        label = widget.verticalHeaderItem(r)
        cells = [(widget.item(r, c).text() if widget.item(r, c) else "") for c in columns]
        lines.append("\t".join([label.text() if label else "", *cells]))
    text = "\n".join(lines)
    QGuiApplication.clipboard().setText(text)
    return text


def form() -> QFormLayout:
    """A form whose fields drop below their labels when the panel is docked narrow (Windows'
    wider controls would otherwise set its minimum width)."""
    layout = QFormLayout()
    layout.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
    return layout


def column_combo() -> QComboBox:
    combo = QComboBox()
    compact(combo, chars=10)
    return combo


def choice_combo(choices: dict[str, str], tips: dict[str, str] | None = None) -> QComboBox:
    """A combo of *choices* (key: title), each item with its tooltip from *tips*."""
    combo = QComboBox()
    for key, title in choices.items():
        combo.addItem(title, key)
        if tips and key in tips:
            combo.setItemData(combo.count() - 1, tips[key], Qt.ItemDataRole.ToolTipRole)
    compact(combo, chars=12)
    return combo


def refill(combo: QComboBox, names: list[str], *, blank: str | None = None) -> None:
    """Replace the items, keeping the current choice when it still exists."""
    current = combo.currentText()
    combo.blockSignals(True)
    combo.clear()
    if blank is not None:
        combo.addItem(blank)
    combo.addItems(names)
    if current and combo.findText(current) >= 0:
        combo.setCurrentText(current)
    combo.blockSignals(False)


# -- saving and restoring a tab's choices ------------------------------------------------------
def restore_text(combo: QComboBox, value: object) -> None:
    """Choose the item *value* names, if it is still there (a column may have gone)."""
    if isinstance(value, str) and combo.findText(value) >= 0:
        combo.setCurrentText(value)


def restore_data(combo: QComboBox, value: object) -> None:
    index = combo.findData(value) if isinstance(value, str) else -1
    if index >= 0:
        combo.setCurrentIndex(index)


def restore_number(box: QSpinBox | QDoubleSpinBox, value: object) -> None:
    if not isinstance(value, int | float) or isinstance(value, bool):
        return
    if isinstance(box, QSpinBox):
        box.setValue(int(value))
    else:
        box.setValue(float(value))
