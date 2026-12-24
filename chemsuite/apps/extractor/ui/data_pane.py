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

"""Which compound a structure is, and what the document's tables say of it."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from PySide6.QtCore import QSignalBlocker, QStringListModel, Qt, Signal
from PySide6.QtWidgets import (
    QCompleter,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.extractor.compounds.links import CellKey, Value

#: under this a value read from a picture is marked, to be compared with it
SURE = 0.7


class DataPane(QWidget):
    #: the compound was named by hand; None: as the document has it
    relabeled = Signal(object)
    #: a value was corrected: (its key, the text or None for what was read)
    corrected = Signal(object, object)
    #: a value was picked, to be shown where it is printed
    picked = Signal(object)

    def __init__(self) -> None:
        super().__init__()
        self._suggested = self._label = ""
        self._values: list[Value] = []
        self.label = QLineEdit()
        self.label.setPlaceholderText("None")
        self.label.setToolTip("The compound's number or name in the document. Its data follow it.")
        self._known = QStringListModel(self)
        completer = QCompleter(self._known, self)
        completer.setCaseSensitivity(Qt.CaseSensitivity.CaseInsensitive)
        self.label.setCompleter(completer)
        self.label.editingFinished.connect(self._named)
        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(["Property", "Value"])
        self.table.setToolTip(
            "Click a value to see where it is printed; double-click to correct it"
        )
        self.table.verticalHeader().hide()
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.table.cellChanged.connect(self._changed)
        self.table.currentCellChanged.connect(lambda row, *_: self._pick(row))
        self.table.cellClicked.connect(lambda row, _column: self._pick(row))
        top = QHBoxLayout()
        top.setSpacing(8)
        top.addWidget(QLabel("Compound"))
        top.addWidget(self.label, 1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addLayout(top)
        layout.addWidget(self.table, 1)

    def set_known(self, labels: Sequence[str]) -> None:
        """The compounds in the document's tables."""
        self._known.setStringList(list(labels))

    def show_compound(
        self, label: str, suggested: str, values: list[Value], texts: Mapping[CellKey, str]
    ) -> None:
        """*suggested* is the name the document gives; *texts* are the corrections made."""
        self._label, self._suggested = label, suggested
        if self.label.text() != label:
            self.label.setText(label)
        with QSignalBlocker(self.table):
            if values != self._values:
                self._values = values
                self.table.setRowCount(len(values))
                self.table.setCurrentCell(-1, -1)
            for row, value in enumerate(values):
                self._put(row, value, texts.get(value.key))

    def _put(self, row: int, value: Value, corrected: str | None) -> None:
        head = QTableWidgetItem(value.head)
        head.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
        text = QTableWidgetItem(value.text if corrected is None else corrected)
        said = [f"{value.head}: {text.text()}" if value.head else text.text(), value.title]
        if corrected is not None:
            said.append(f"Corrected from {value.text}")
        elif value.sure < SURE:
            head.setText(f"⚠ {value.head}")
            said.append("Read from a picture with low confidence")
        for column, item in enumerate((head, text)):
            item.setToolTip("\n".join(filter(None, said)))
            self.table.setItem(row, column, item)

    def _named(self) -> None:
        text = " ".join(self.label.text().split())
        if text != self._label:
            self._label = text  # leaving the field tells it again
            self.relabeled.emit(None if text == self._suggested else text)

    def _changed(self, row: int, _column: int) -> None:
        value, text = self._values[row], self.table.item(row, 1).text().strip()
        self.corrected.emit(value.key, None if text == value.text else text)

    def _pick(self, row: int) -> None:
        if 0 <= row < len(self._values):
            self.picked.emit(self._values[row])
