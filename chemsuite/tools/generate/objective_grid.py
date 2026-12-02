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
"""What a campaign optimizes for: one row per endpoint, with its desirability curve.

The grid is the MPO dialog's (``tools/mpo/dialog.py``) with one difference, and it is the whole
difference between scoring a table and scoring a generated molecule: the first cell does not pick
a **column**, because a molecule REINVENT has just invented is in no table. It picks what to
*compute* — a descriptor, a saved model, a permeability model, an alert set — and the curves,
weights and the mean that follow are the same code the table's MPO column uses
(:class:`chemsuite.analysis.mpo.Desirability`).

Only endpoints that can be computed from a bare SMILES in milliseconds are offered
(:func:`chemsuite.generate.objective.choices_for`), so the dialog's ⚠ is a last resort rather than
the usual way to find out that a descriptor needs a conformer or a pKa prediction.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QVBoxLayout,
    QWidget,
)

from chemsuite.analysis.mpo import SHAPES, Desirability
from chemsuite.generate.objective import (
    ALERTS,
    DESCRIPTOR,
    MODEL,
    PERMEABILITY,
    Endpoint,
    Objective,
    ObjectiveError,
    choices_for,
)
from chemsuite.qsar.model import SUFFIX

HEADERS = ("Property", "Shape", "Low", "High", "Target", "Width", "Weight", "Step")
PROPERTY, SHAPE, LOW, HIGH, TARGET, WIDTH, WEIGHT, HARD = range(len(HEADERS))
#: the kinds offered, in the order a chemist reaches for them
KINDS = (
    (DESCRIPTOR, "Descriptor"),
    (MODEL, "Model"),
    (PERMEABILITY, "Permeability"),
    (ALERTS, "Alerts"),
)
MODEL_FILTER = f"chemsuite models (*{SUFFIX})"
TIPS = {
    LOW: "Higher is better: 0 here. Lower is better: 1 here. Range: the lower limit.",
    HIGH: "Higher is better: 1 here. Lower is better: 0 here. Range: the upper limit.",
    TARGET: "Range: the best value (blank: the middle). Bell curve: the center.",
    WIDTH: "Bell curve: the spread (one standard deviation).",
    WEIGHT: "How much this endpoint counts (0 ignores it).",
    HARD: "A step instead of a slope: 1 on the good side of the limit, 0 elsewhere.",
}


def _spin(value: float = 0.0, *, minimum: float = -1e9) -> QDoubleSpinBox:
    spin = QDoubleSpinBox()
    spin.setRange(minimum, 1e9)
    spin.setDecimals(3)
    spin.setValue(value)
    spin.setButtonSymbols(QDoubleSpinBox.ButtonSymbols.NoButtons)
    return spin


class PropertyCell(QWidget):
    """What one endpoint is computed from: a kind, and either a choice or a model file."""

    changed = Signal()

    def __init__(self) -> None:
        super().__init__()
        self.kind = QComboBox()
        for key, title in KINDS:
            self.kind.addItem(title, key)
        self.choice = QComboBox()
        self.file = QPushButton("Choose…")
        self.file.setAutoDefault(False)
        self.file.setToolTip(f"A model saved as a {SUFFIX} file")
        self._path = ""

        box = QHBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)
        box.addWidget(self.kind, 1)
        box.addWidget(self.choice, 2)
        box.addWidget(self.file, 2)
        self.kind.currentIndexChanged.connect(self._follow_kind)
        self.choice.currentIndexChanged.connect(lambda _i: self.changed.emit())
        self.file.clicked.connect(self._browse)
        self._follow_kind()

    # -- what it holds -----------------------------------------------------------------------
    def kind_key(self) -> str:
        return str(self.kind.currentData())

    def key(self) -> str:
        """What the endpoint is computed from: a catalog key, or a model's path."""
        if self.kind_key() == MODEL:
            return self._path
        return str(self.choice.currentData() or "")

    def title(self) -> str:
        """What to call it in the table and in REINVENT's config."""
        if self.kind_key() == MODEL:
            return Path(self._path).stem if self._path else ""
        return self.choice.currentText()

    def set_endpoint(self, item: Endpoint) -> None:
        self.kind.setCurrentIndex(max(0, self.kind.findData(item.kind)))
        self._follow_kind()
        if item.kind == MODEL:
            self._set_path(item.key)
            return
        found = self.choice.findData(item.key)
        if found < 0:  # an endpoint whose property this install does not have: shown, flagged
            self.choice.addItem(item.name or item.key, item.key)
            found = self.choice.count() - 1
        self.choice.setCurrentIndex(found)

    # -- behavior ----------------------------------------------------------------------------
    def _follow_kind(self) -> None:
        kind = self.kind_key()
        is_model = kind == MODEL
        self.choice.setVisible(not is_model)
        self.file.setVisible(is_model)
        if not is_model:
            self.choice.clear()
            for key, title in choices_for(kind):
                self.choice.addItem(title, key)
        self.changed.emit()

    def _browse(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Choose Model", "", MODEL_FILTER)
        if path:
            self._set_path(path)

    def _set_path(self, path: str) -> None:
        self._path = str(path)
        name = Path(self._path).name
        self.file.setText(name or "Choose…")
        self.file.setToolTip(self._path or f"A model saved as a {SUFFIX} file")
        self.changed.emit()


class ObjectiveGrid(QWidget):
    """One row per endpoint, and how they combine."""

    changed = Signal()

    def __init__(self) -> None:
        super().__init__()
        self.grid = QTableWidget(0, len(HEADERS))
        self.grid.setHorizontalHeaderLabels(HEADERS)
        self.grid.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.grid.verticalHeader().hide()
        self.grid.setMinimumSize(880, 170)
        header = self.grid.horizontalHeader()
        widths = {SHAPE: 230, LOW: 84, HIGH: 84, TARGET: 84, WIDTH: 84, WEIGHT: 70, HARD: 44}
        for column, width in widths.items():
            header.setSectionResizeMode(column, QHeaderView.ResizeMode.Fixed)
            self.grid.setColumnWidth(column, width)
        header.setSectionResizeMode(PROPERTY, QHeaderView.ResizeMode.Stretch)
        for column, tip in TIPS.items():
            self.grid.horizontalHeaderItem(column).setToolTip(tip)

        add = QPushButton("Add Endpoint")
        add.setToolTip("Add a row for another endpoint")
        remove = QPushButton("Remove")
        remove.setToolTip("Remove the chosen rows (or the last one)")
        load = QPushButton("Load…")
        load.setToolTip("Load a saved objective")
        save = QPushButton("Save…")
        save.setToolTip("Save these endpoints as an objective to reuse")
        for button in (add, remove, load, save):
            button.setAutoDefault(False)
        bar = QHBoxLayout()
        bar.setContentsMargins(0, 0, 0, 0)
        bar.setSpacing(6)
        for button in (add, remove):
            bar.addWidget(button)
        bar.addStretch(1)
        for button in (load, save):
            bar.addWidget(button)

        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(6)
        box.addWidget(self.grid)
        box.addLayout(bar)
        add.clicked.connect(lambda: self.add_endpoint())
        remove.clicked.connect(self.remove_selected)
        load.clicked.connect(self.load_dialog)
        save.clicked.connect(self.save_dialog)

    # -- rows --------------------------------------------------------------------------------
    def add_endpoint(self, item: Endpoint | None = None) -> int:
        row = self.grid.rowCount()
        self.grid.insertRow(row)
        prop = PropertyCell()
        shape = QComboBox()
        for key, title in SHAPES.items():
            shape.addItem(title, key)
        target = QLineEdit()
        target.setPlaceholderText("middle")
        hard = QCheckBox()
        holder = QWidget()  # center the check box in its cell
        box = QHBoxLayout(holder)
        box.setContentsMargins(0, 0, 0, 0)
        box.addWidget(hard, alignment=Qt.AlignmentFlag.AlignCenter)
        widgets = {
            PROPERTY: prop,
            SHAPE: shape,
            LOW: _spin(),
            HIGH: _spin(1.0),
            TARGET: target,
            WIDTH: _spin(1.0, minimum=0.0),
            WEIGHT: _spin(1.0, minimum=0.0),
            HARD: holder,
        }
        for column, widget in widgets.items():
            self.grid.setCellWidget(row, column, widget)
        prop.changed.connect(self._update)
        shape.currentIndexChanged.connect(lambda _i: self._update())
        target.textChanged.connect(lambda _t: self._update())
        hard.toggled.connect(lambda _on: self._update())
        for column in (LOW, HIGH, WIDTH, WEIGHT):
            widgets[column].valueChanged.connect(lambda _v: self._update())
        if item is not None:
            self._set_row(row, item)
        self._update()
        return row

    def remove_selected(self) -> None:
        rows = sorted({index.row() for index in self.grid.selectedIndexes()}, reverse=True)
        if not rows and self.grid.rowCount():
            rows = [self.grid.rowCount() - 1]
        for row in rows:
            self.grid.removeRow(row)
        self._update()

    def _widget(self, row: int, column: int):
        widget = self.grid.cellWidget(row, column)
        return widget.findChild(QCheckBox) if column == HARD else widget

    def _set_row(self, row: int, item: Endpoint) -> None:
        self._widget(row, PROPERTY).set_endpoint(item)
        curve = item.desirability
        shape = self._widget(row, SHAPE)
        shape.setCurrentIndex(max(0, shape.findData(curve.shape)))
        self._widget(row, LOW).setValue(curve.low)
        self._widget(row, HIGH).setValue(curve.high)
        self._widget(row, TARGET).setText("" if curve.target is None else f"{curve.target:g}")
        self._widget(row, WIDTH).setValue(curve.width)
        self._widget(row, WEIGHT).setValue(curve.weight)
        self._widget(row, HARD).setChecked(curve.hard)

    # -- the objective -----------------------------------------------------------------------
    def endpoints(self) -> list[Endpoint]:
        """The rows as endpoints; raises ValueError with a message for the chemist."""
        found: list[Endpoint] = []
        for row in range(self.grid.rowCount()):
            prop = self._widget(row, PROPERTY)
            if not prop.key():
                raise ValueError(f"Row {row + 1}: choose what to score.")
            text = self._widget(row, TARGET).text().strip()
            try:
                target = float(text) if text else None
            except ValueError:
                raise ValueError(f"Row {row + 1}: the target must be a number.") from None
            curve = Desirability(
                column=prop.title(),
                shape=self._widget(row, SHAPE).currentData(),
                low=self._widget(row, LOW).value(),
                high=self._widget(row, HIGH).value(),
                target=target,
                width=self._widget(row, WIDTH).value(),
                weight=self._widget(row, WEIGHT).value(),
                hard=self._widget(row, HARD).isChecked(),
            )
            found.append(Endpoint(prop.kind_key(), prop.key(), curve))
        return found

    def objective(self, method: str = "geometric") -> Objective:
        """The whole objective; raises ValueError with a message for the chemist."""
        found = self.endpoints()
        if not found:
            raise ValueError("Add at least one endpoint to optimize for.")
        if not any(item.desirability.weight > 0 for item in found):
            raise ValueError("At least one endpoint needs a weight above 0.")
        try:
            return Objective(tuple(found), method)
        except ObjectiveError as err:
            raise ValueError(str(err)) from err

    def set_objective(self, objective: Objective) -> None:
        self.grid.setRowCount(0)
        for item in objective.endpoints:
            self.add_endpoint(item)
        self._update()

    def problem(self) -> str:
        """Why this objective cannot be run, or ``""`` — the dialog's ⚠."""
        try:
            objective = self.objective()
        except ValueError as err:
            return str(err)
        return objective.problem()

    # -- behavior ----------------------------------------------------------------------------
    def _update(self) -> None:
        for row in range(self.grid.rowCount()):
            shape = self._widget(row, SHAPE).currentData()
            bell = shape == "gaussian"
            for column in (LOW, HIGH, HARD):
                self._widget(row, column).setEnabled(not bell)
            self._widget(row, TARGET).setEnabled(shape in ("target", "gaussian"))
            self._widget(row, WIDTH).setEnabled(bell)
        self.changed.emit()

    def load_dialog(self) -> None:
        from PySide6.QtWidgets import QMessageBox

        path, _ = QFileDialog.getOpenFileName(self, "Load Objective", "", "Objectives (*.json)")
        if not path:
            return
        try:
            self.set_objective(Objective.from_json(Path(path).read_text(encoding="utf-8")))
        except (OSError, ObjectiveError) as err:
            QMessageBox.warning(self, "Load Objective", str(err))

    def save_dialog(self) -> None:
        from PySide6.QtWidgets import QMessageBox

        try:
            objective = self.objective()
        except ValueError as err:
            QMessageBox.warning(self, "Save Objective", str(err))
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save Objective", "", "Objectives (*.json)")
        if path:
            Path(path if path.endswith(".json") else path + ".json").write_text(
                objective.to_json(), encoding="utf-8"
            )
