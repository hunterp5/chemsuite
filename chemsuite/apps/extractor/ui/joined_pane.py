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


"""One joined compound: its scaffold's picture, what stands at each position, its data, and the
whole structure. It is corrected in what it is made of."""

from __future__ import annotations

from collections.abc import Callable, Sequence

from PySide6.QtCore import QSignalBlocker, QSize, Qt, Signal
from PySide6.QtWidgets import (
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.extractor.compounds.join import Part
from chemsuite.apps.extractor.recognize.found import Structure
from chemsuite.apps.extractor.workspace.assembly import Compound
from chemsuite.apps.extractor.workspace.review import State
from chemsuite.ui.shell.warning_label import WarningLabel

from .data_pane import DataPane
from .detail import PictureLabel
from .joined_list import picture_of

SCAFFOLD = "Scaffold"
#: the drawing of the whole, in pixels
WHOLE = QSize(1100, 760)


class JoinedPane(QWidget):
    accepted = Signal()
    rejected = Signal()
    cleared = Signal()
    #: a drawing in it is to be shown among the structures (its row there)
    opened = Signal(int)
    #: a part was picked, to be shown where it is printed: (the part, or None for the scaffold)
    picked = Signal(object)
    #: what a cell says was corrected: (its key, the text or None for what was read)
    corrected = Signal(object, object)

    def __init__(self) -> None:
        super().__init__()
        self._one: Compound | None = None
        self._rows: list[Part | None] = []  # None: the scaffold
        self._smiles: str | None = None
        self.scaffold = PictureLabel()
        self.scaffold.setToolTip("The scaffold, as it is in the document")
        self.parts = QTableWidget(0, 2)
        self.parts.setHorizontalHeaderLabels(["Position", "Group"])
        self.parts.setToolTip("Click a part to see where it is printed; double-click to correct it")
        self.parts.verticalHeader().hide()
        self.parts.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.parts.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.parts.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.parts.cellChanged.connect(self._changed)
        self.parts.cellClicked.connect(lambda row, _column: self.picked.emit(self._rows[row]))
        self.parts.cellDoubleClicked.connect(lambda row, _column: self._open(row))
        self.data = DataPane()
        self.data.label.setReadOnly(True)
        self.data.label.setToolTip("The compound's number or name in the table")
        self.accept_button = QPushButton("Accept")
        self.accept_button.setToolTip(
            "Accept the compound, and go on (A). Its scaffold and drawn parts come first."
        )
        self.reject_button = QPushButton("Reject")
        self.reject_button.setToolTip("Leave this out, and go on (R)")
        for button, sign in ((self.accept_button, self.accepted),
                             (self.reject_button, self.rejected)):  # fmt: skip
            button.setCheckable(True)
            button.clicked.connect(lambda on, sign=sign: (sign if on else self.cleared).emit())
        self.problems = WarningLabel()
        self.whole = PictureLabel()
        self.whole.setToolTip("The compound, put together from its scaffold and parts")
        top = QHBoxLayout()
        top.setSpacing(8)
        for widget in (self.scaffold, self.parts, self.data):
            top.addWidget(widget, 1)
        buttons = QHBoxLayout()
        buttons.setSpacing(8)
        buttons.addWidget(self.accept_button)
        buttons.addWidget(self.reject_button)
        buttons.addWidget(self.problems, 1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(8)
        layout.addLayout(top, 2)
        layout.addLayout(buttons)
        layout.addWidget(self.whole, 3)

    def show_compound(
        self,
        one: Compound | None,
        structures: Sequence[Structure],
        state_of: Callable[[int], State],
    ) -> None:
        """*state_of* gives the review of one of *structures*."""
        self._one = one
        self.setEnabled(one is not None)
        joined = None if one is None else one.joined
        base = None if joined is None else joined.scaffold
        self.scaffold.show_png(b"" if base is None else structures[base].picture)
        smiles = "" if joined is None else joined.smiles
        if smiles != self._smiles:
            self._smiles = smiles
            self.whole.show_png(picture_of(smiles, WHOLE, 3.0))
        self.accept_button.setChecked(one is not None and one.state is State.ACCEPTED)
        self.reject_button.setChecked(one is not None and one.state is State.REJECTED)
        self.problems.setText("" if one is None else ", ".join(one.notes))
        self._rows = [] if joined is None else [*([] if base is None else [None]), *joined.parts]
        with QSignalBlocker(self.parts):
            self.parts.setRowCount(len(self._rows))
            for row, part in enumerate(self._rows):
                drawn = base if part is None else part.drawn
                head = QTableWidgetItem(SCAFFOLD if part is None else part.head)
                head.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
                text = QTableWidgetItem(part.text if part is not None else "")
                if drawn is not None:
                    text = QTableWidgetItem(state_of(drawn).value.capitalize())
                    text.setFlags(head.flags())
                    text.setToolTip("It is drawn. Double-click to go to its drawing.")
                elif part is not None and part.text != part.cell.text:
                    text.setToolTip(f"Corrected from {part.cell.text}")
                self.parts.setItem(row, 0, head)
                self.parts.setItem(row, 1, text)

    def _open(self, row: int) -> None:
        part = self._rows[row]
        drawn = self._one.joined.scaffold if part is None else part.drawn
        if drawn is not None:
            self.opened.emit(drawn)

    def _changed(self, row: int, _column: int) -> None:
        part, text = self._rows[row], self.parts.item(row, 1).text().strip()
        if part is not None and part.drawn is None:
            self.corrected.emit(part.key, None if text == part.cell.text else text)
