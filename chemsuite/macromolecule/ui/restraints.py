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

"""The Restraints pane: what holds each protein's atoms when it is simulated (MD_PLAN, D3).

The restraints are the document's (:class:`~chemsuite.macromolecule.workspace.md_restraints.
MdRestraints`), so the pane redraws whenever they change, and a force constant, target or
tolerance changed here is written straight back. Adding one needs the viewer's selection and
measurements, so the pane is told who to ask (*add*, with the kind) and how to name a
restraint's atoms (*describe*); it knows nothing of the session or the tools.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QDoubleSpinBox,
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.macromolecule.simulate.restraints import FREEZE_K, MOST_K, TITLES
from chemsuite.macromolecule.workspace.md_restraints import (
    DISTANCE,
    FREEZE,
    HOLD,
    MdRestraints,
    Restraint,
)

#: the tool that reopens this panel with the document
TOOL_ID = "protein-restraints"
HEADERS = ("Protein", "Kind", "Atoms", "Force (kcal/mol/Å²)", "Target (Å)", "Tolerance (Å)")
K_COLUMN, TARGET_COLUMN, TOLERANCE_COLUMN = 3, 4, 5
#: a restraint's key is held in its row's first cell, under this role
KEY = Qt.ItemDataRole.UserRole
#: the longest distance a restraint holds two atoms at (Å)
LONGEST = 50.0


def _spin(low: float, high: float, value: float, tip: str) -> QDoubleSpinBox:
    box = QDoubleSpinBox()
    box.setRange(low, high)
    box.setDecimals(1)
    box.setSingleStep(0.5)
    box.setValue(value)
    box.setKeyboardTracking(False)  # one change when typing ends, not one per digit
    box.setFrame(False)
    box.setToolTip(tip)
    return box


class RestraintsPanel(ToolPanel):
    """Every restraint kept for MD, oldest first: what it holds and how hard."""

    tool_id = TOOL_ID

    def __init__(
        self,
        restraints: MdRestraints,
        add: Callable[[str], None] | None = None,
        describe: Callable[[Restraint], str] | None = None,
    ) -> None:
        super().__init__()
        self.restraints = restraints
        self._add = add
        self._describe = describe
        self._writing = False  # a change made here: the table already shows it
        self._disconnect = restraints.changed.connect(lambda _key: self.fill())

        self.table = QTableWidget(0, len(HEADERS))
        self.table.setHorizontalHeaderLabels(list(HEADERS))
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.table.itemSelectionChanged.connect(self._update)

        self.hold = QPushButton("Hold Selection")
        self.hold.setToolTip("Hold the selected heavy atoms where they start, with a force "
                             "constant of your own, for the whole of every run of their "
                             "protein.")  # fmt: skip
        self.hold.clicked.connect(lambda: self.add(HOLD))
        self.freeze = QPushButton("Freeze Selection")
        self.freeze.setToolTip(f"Hold the selected heavy atoms as firmly as a run allows "
                               f"({FREEZE_K:g} kcal/mol/Å²): they move a few hundredths of an "
                               "ångström.")  # fmt: skip
        self.freeze.clicked.connect(lambda: self.add(FREEZE))
        self.distance = QPushButton("Restrain Distance")
        self.distance.setToolTip("Hold two atoms at a distance: the two selected, or else the "
                                 "last distance measured. The target starts at their distance "
                                 "in the structure.")  # fmt: skip
        self.distance.clicked.connect(lambda: self.add(DISTANCE))
        self.remove = QPushButton("Remove")
        self.remove.setToolTip("Remove the chosen restraints; runs made already keep theirs.")
        self.remove.clicked.connect(self.remove_chosen)
        buttons = QHBoxLayout()
        for button in (self.hold, self.freeze, self.distance):
            buttons.addWidget(button)
        buttons.addStretch(1)
        buttons.addWidget(self.remove)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addWidget(self.table, 1)
        layout.addLayout(buttons)
        self.fill()

    # -- contents -----------------------------------------------------------------------------
    def fill(self) -> None:
        if self._writing:
            return
        chosen = set(self.chosen())
        self.table.blockSignals(True)
        self.table.clearContents()
        self.table.setRowCount(0)
        for restraint in self.restraints:
            self._row(restraint)
        for row in range(self.table.rowCount()):
            if self.table.item(row, 0).data(KEY) in chosen:
                self.table.selectRow(row)
        self.table.blockSignals(False)
        self._update()
        self.titleChanged.emit(self.title())

    def _row(self, restraint: Restraint) -> None:
        row = self.table.rowCount()
        self.table.insertRow(row)
        atoms = self._describe(restraint) if self._describe is not None else ""
        cells = (restraint.protein, TITLES.get(restraint.kind, restraint.kind), atoms)
        for column, text in enumerate(cells):
            item = QTableWidgetItem(text)
            item.setToolTip(text)
            self.table.setItem(row, column, item)
        self.table.item(row, 0).setData(KEY, restraint.key)
        key = restraint.key
        frozen = restraint.kind == FREEZE
        k = _spin(0.1, MOST_K, FREEZE_K if frozen else restraint.k,
                  "How hard the atoms are held: the energy is ½k(Δr)², Δr how far each has "
                  "moved (a distance: how far beyond the tolerance it is).")  # fmt: skip
        k.setEnabled(not frozen)
        k.valueChanged.connect(lambda value, key=key: self.edit(key, k=value))
        self.table.setCellWidget(row, K_COLUMN, k)
        if restraint.kind != DISTANCE:
            for column in (TARGET_COLUMN, TOLERANCE_COLUMN):
                self.table.setItem(row, column, QTableWidgetItem("—"))
            return
        target = _spin(0.1, LONGEST, restraint.target, "The distance the two atoms are held at.")
        target.valueChanged.connect(lambda value, key=key: self.edit(key, target=value))
        self.table.setCellWidget(row, TARGET_COLUMN, target)
        slack = _spin(
            0.0,
            LONGEST,
            restraint.tolerance,
            "How far from the target the distance may go with no force at all.",
        )
        slack.valueChanged.connect(lambda value, key=key: self.edit(key, tolerance=value))
        self.table.setCellWidget(row, TOLERANCE_COLUMN, slack)

    def chosen(self) -> list[str]:
        """The keys of the restraints chosen in the table."""
        rows = sorted({index.row() for index in self.table.selectionModel().selectedRows()})
        keys = [self.table.item(row, 0).data(KEY) for row in rows]
        return [key for key in keys if isinstance(key, str)]

    def _update(self) -> None:
        able = self._add is not None
        for button in (self.hold, self.freeze, self.distance):
            button.setEnabled(able)
        self.remove.setEnabled(bool(self.chosen()))

    def title(self) -> str:
        count = len(self.restraints)
        return f"Restraints · {count}" if count else "Restraints"

    # -- changes ------------------------------------------------------------------------------
    def add(self, kind: str) -> None:
        if self._add is not None:
            self._add(kind)

    def edit(self, key: str, **changes: float) -> bool:
        """Change a restraint's constant, target or tolerance."""
        restraint = self.restraints.get(key)
        if restraint is None:
            return False
        self._writing = True
        try:
            return self.restraints.put(replace(restraint, **changes))
        finally:
            self._writing = False

    def remove_chosen(self) -> None:
        for key in self.chosen():
            self.restraints.remove(key)

    def state(self) -> dict:
        return {}

    def close_panel(self) -> None:
        self._disconnect()
        self._add = self._describe = None
