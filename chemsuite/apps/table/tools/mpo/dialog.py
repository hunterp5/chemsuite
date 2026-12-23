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
"""The MPO dialog: one row per property, each with a desirability shape and weight."""

from __future__ import annotations

import json
from collections.abc import Mapping
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt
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
    QWidget,
)

from chemsuite.apps.table.column_math.mpo import (
    COMBINE,
    SHAPES,
    SIGMOIDS,
    STEEPNESS,
    Desirability,
    MpoProfile,
)
from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import NumberColumn
from chemsuite.apps.table.plotdata.data import number_columns, numbers
from chemsuite.apps.table.widgets.curve_view import CurveView
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import Field, RowsChoice, ToolDialog, ask

HEADERS = ("Column", "Shape", "Low", "High", "Target", "Width", "Steepness", "Weight", "Step")
COLUMN, SHAPE, LOW, HIGH, TARGET, WIDTH, STEEP, WEIGHT, HARD = range(len(HEADERS))
DEFAULT_OUTPUT = "MPO Score"
FILE_FILTER = "MPO profiles (*.json)"

_last: MpoProfile | None = None  # remembered for the session
_last_output = DEFAULT_OUTPUT


def _spin(value: float = 0.0, *, minimum: float = -1e9, maximum: float = 1e9) -> QDoubleSpinBox:
    spin = QDoubleSpinBox()
    spin.setRange(minimum, maximum)
    spin.setDecimals(3)
    spin.setValue(value)
    spin.setButtonSymbols(QDoubleSpinBox.ButtonSymbols.NoButtons)
    return spin


def profile_columns(values: dict) -> list[str]:
    return [spec["column"] for spec in values["properties"]]


def rename_profile(values: dict, names: Mapping[str, str]) -> dict:
    properties = [
        {**spec, "column": names.get(spec["column"], spec["column"])}
        for spec in values["properties"]
    ]
    return {**values, "properties": properties}


class MpoDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "MPO Score", guide="mpo-score")
        self.ctx = ctx
        self.columns = number_columns(ctx.table)
        self._shown = -1  # the row the curve panel is editing

        stage = self.workbench()
        inputs = self.section("Input")
        self.rows = inputs.row("Rows", RowsChoice(ctx))

        self.grid = QTableWidget(0, len(HEADERS))
        self.grid.setHorizontalHeaderLabels(HEADERS)
        self.grid.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.grid.verticalHeader().hide()
        self.grid.setMinimumSize(710, 200)
        header = self.grid.horizontalHeader()
        # Cell widgets do not size their columns: give each a fixed width.
        widths = {
            SHAPE: 134,
            LOW: 68,
            HIGH: 68,
            TARGET: 68,
            WIDTH: 68,
            STEEP: 80,
            WEIGHT: 66,
            HARD: 48,
        }
        for col, width in widths.items():
            header.setSectionResizeMode(col, QHeaderView.ResizeMode.Fixed)
            self.grid.setColumnWidth(col, width)
        header.setSectionResizeMode(COLUMN, QHeaderView.ResizeMode.Stretch)
        tips = {
            LOW: "Maximize and the rising S-curve: 0 here. Minimize: 1 here. Range: the lower "
            "limit.",
            HIGH: "Maximize and the rising S-curve: 1 here. Minimize: 0 here. Range: the upper "
            "limit.",
            TARGET: "Range: the best value (blank: the middle). Bell curve: the center.",
            WIDTH: "Bell curve: the spread (one standard deviation).",
            STEEP: "S-curves: how sharp the edge is. Above 1 approaches a step, below 1 "
            "softens it.",
            WEIGHT: "How much this property counts (0 ignores it).",
            HARD: "A step instead of a slope: 1 on the good side of the limit, 0 elsewhere.",
        }
        for column, tip in tips.items():
            self.grid.horizontalHeaderItem(column).setToolTip(tip)
        stage.addWidget(self.grid, 1)
        add = QPushButton("Add Property")
        add.setToolTip("Add a row for another property")
        remove = QPushButton("Remove")
        remove.setToolTip("Remove the chosen rows (or the last one)")
        load = QPushButton("Load…")
        load.setToolTip("Load a saved profile")
        save = QPushButton("Save…")
        save.setToolTip("Save these properties as a profile to reuse")
        for button in (add, remove, load, save):
            button.setAutoDefault(False)
        bar = QWidget()
        row_buttons = QHBoxLayout(bar)
        row_buttons.setContentsMargins(0, 0, 0, 0)
        row_buttons.setSpacing(6)
        for button in (add, remove):
            row_buttons.addWidget(button)
        row_buttons.addStretch(1)
        for button in (load, save):
            row_buttons.addWidget(button)
        stage.addWidget(bar)
        self.curve = CurveView()
        self.curve.setMinimumHeight(180)
        stage.addWidget(self.curve, 1)

        method = self.section("Method")
        self.method = QComboBox()
        for key, title in COMBINE.items():
            self.method.addItem(title, key)
        method.row(
            "Combine with",
            self.method,
            help="Geometric: one property scoring 0 makes the whole score 0. "
            "Arithmetic: a good property can make up for a poor one.",
        )
        self.skip_missing = QCheckBox("Score on the other properties")
        method.row(
            "Missing values",
            self.skip_missing,
            help="Rows missing a property are scored on the others (otherwise not scored).",
        )

        output = self.section("Output")
        self.output = QLineEdit(_last_output)
        output.row("Column name", self.output)
        self.per_property = QCheckBox("A column per property")
        output.row(
            "Desirability",
            self.per_property,
            help="Also add each property's desirability (0 to 1) as its own column.",
        )

        self.recordable(
            rows=self.rows,
            profile=Field(self._profile_values, self._set_values, profile_columns, rename_profile),
            output=self.output,
            per_property=self.per_property,
        )
        add.clicked.connect(lambda: self.add_property())
        remove.clicked.connect(self.remove_selected)
        load.clicked.connect(self.load_dialog)
        save.clicked.connect(self.save_dialog)
        self.rows.changed.connect(lambda *_: self.refresh())
        self.grid.currentCellChanged.connect(lambda *_: self._show_curve())
        self.curve.curveChanged.connect(self._curve_dragged)
        if _last is not None:
            self.set_profile(_last)
        self._update()

    # -- rows ---------------------------------------------------------------------------------
    def add_property(self, spec: Desirability | None = None) -> int:
        row = self.grid.rowCount()
        self.grid.insertRow(row)
        column = QComboBox()
        column.addItems(self.columns)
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
            COLUMN: column,
            SHAPE: shape,
            LOW: _spin(),
            HIGH: _spin(1.0),
            TARGET: target,
            WIDTH: _spin(1.0, minimum=0.0),
            STEEP: _spin(1.0, minimum=STEEPNESS[0], maximum=STEEPNESS[1]),
            WEIGHT: _spin(1.0, minimum=0.0),
            HARD: holder,
        }
        for col, widget in widgets.items():
            self.grid.setCellWidget(row, col, widget)
        hard.toggled.connect(lambda _on: self._update())
        for col in (LOW, HIGH, WIDTH, STEEP, WEIGHT):
            widgets[col].valueChanged.connect(lambda _v: self._update())
        target.textChanged.connect(lambda _t: self._update())
        shape.currentIndexChanged.connect(lambda _i: self._update())
        if spec is None:
            used = {self._widget(r, COLUMN).currentText() for r in range(row)}
            name = next((c for c in self.columns if c not in used), "")
            if name:
                column.setCurrentText(name)
                self._default_range(row)
            column.currentIndexChanged.connect(
                lambda _i, w=column: self._default_range(self._row_of(w))
            )
        else:
            self._set_row(row, spec)
            column.currentIndexChanged.connect(
                lambda _i, w=column: self._default_range(self._row_of(w))
            )
        self._update()
        return row

    def _row_of(self, widget: QWidget) -> int:
        for row in range(self.grid.rowCount()):
            if self.grid.cellWidget(row, COLUMN) is widget:
                return row
        return -1

    def _widget(self, row: int, col: int):
        widget = self.grid.cellWidget(row, col)
        return widget.findChild(QCheckBox) if col == HARD else widget

    def _row_ready(self, row: int) -> bool:
        """Whether every cell of *row* is in place.

        A row is built, and torn down, one cell at a time, and the grid names a current cell in
        the middle of both — so the curve panel is asked for a row that is only half there.
        """
        if row < 0 or row >= self.grid.rowCount():
            return False
        return all(
            self.grid.cellWidget(row, col) is not None for col in range(self.grid.columnCount())
        )

    def _default_range(self, row: int) -> None:
        """Start from the column's 10th to 90th percentile, a sensible first guess."""
        if row < 0:
            return
        name = self._widget(row, COLUMN).currentText()
        values = numbers(self.ctx.table, name, self.ctx.table.oids)
        values = values[np.isfinite(values)]
        if not len(values):
            return
        low, high = np.percentile(values, [10, 90])
        if high == low:
            high = low + 1
        self._widget(row, LOW).setValue(float(low))
        self._widget(row, HIGH).setValue(float(high))
        self._widget(row, WIDTH).setValue(float(max(np.std(values), 1e-3)))

    def _set_row(self, row: int, spec: Desirability) -> None:
        column = self._widget(row, COLUMN)
        if column.findText(spec.column) < 0:
            column.addItem(spec.column)  # a profile from another table: shown, flagged below
        column.setCurrentText(spec.column)
        self._widget(row, WEIGHT).setValue(spec.weight)
        self._write_curve(row, spec)

    def _write_curve(self, row: int, spec: Desirability) -> None:
        """*spec*'s shape into the row's own widgets, without each one asking for a redraw."""
        shape = self._widget(row, SHAPE)
        target = self._widget(row, TARGET)
        for widget in (shape, target, self._widget(row, HARD)):
            widget.blockSignals(True)
        for col in (LOW, HIGH, WIDTH, STEEP):
            self._widget(row, col).blockSignals(True)
        try:
            shape.setCurrentIndex(max(0, shape.findData(spec.shape)))
            self._widget(row, LOW).setValue(spec.low)
            self._widget(row, HIGH).setValue(spec.high)
            target.setText("" if spec.target is None else f"{spec.target:.12g}")
            self._widget(row, WIDTH).setValue(spec.width)
            self._widget(row, STEEP).setValue(spec.steepness)
            self._widget(row, HARD).setChecked(spec.hard)
        finally:
            for widget in (shape, target, self._widget(row, HARD)):
                widget.blockSignals(False)
            for col in (LOW, HIGH, WIDTH, STEEP):
                self._widget(row, col).blockSignals(False)

    def _row_curve(self, row: int) -> Desirability:
        """One row's desirability; raises ValueError with a message for the user."""
        text = self._widget(row, TARGET).text().strip()
        try:
            target = float(text) if text else None
        except ValueError:
            raise ValueError(f"Row {row + 1}: the target must be a number.") from None
        return Desirability(
            column=self._widget(row, COLUMN).currentText(),
            shape=self._widget(row, SHAPE).currentData(),
            low=self._widget(row, LOW).value(),
            high=self._widget(row, HIGH).value(),
            target=target,
            width=self._widget(row, WIDTH).value(),
            weight=self._widget(row, WEIGHT).value(),
            hard=self._widget(row, HARD).isChecked(),
            steepness=self._widget(row, STEEP).value(),
        )

    # -- the curve ----------------------------------------------------------------------------
    def _show_curve(self) -> None:
        """Draw the current row's curve over its column's values."""
        if self.curve.is_dragging():  # the view already shows what is being dragged
            return
        row = self.grid.currentRow()
        if not self._row_ready(row):
            row = 0 if self._row_ready(0) else -1
        if row < 0:
            self.curve.setEnabled(False)
            return
        try:
            spec = self._row_curve(row)
        except ValueError:
            return  # a half-typed target: keep the last good curve until it is a number
        self.curve.setEnabled(True)
        self._shown = row
        values = (
            numbers(self.ctx.table, spec.column, self.rows.oids())
            if spec.column in self.columns
            else None
        )
        self.curve.set_values(values)
        self.curve.set_curve(spec)

    def _curve_dragged(self, spec: Desirability) -> None:
        """A handle moved: the row the curve came from takes the new numbers."""
        if 0 <= self._shown < self.grid.rowCount():
            self._write_curve(self._shown, spec)
            self._update()

    def remove_selected(self) -> None:
        rows = sorted({i.row() for i in self.grid.selectedIndexes()}, reverse=True)
        if not rows and self.grid.rowCount():
            rows = [self.grid.rowCount() - 1]
        for row in rows:
            self.grid.removeRow(row)
        self._update()

    # -- the profile --------------------------------------------------------------------------
    def profile(self) -> MpoProfile:
        """The scheme as entered; raises ValueError with a message for the user."""
        specs = [self._row_curve(row) for row in range(self.grid.rowCount())]
        if not specs:
            raise ValueError("Add at least one property.")
        if not any(s.weight > 0 for s in specs):
            raise ValueError("At least one property needs a weight above 0.")
        missing = sorted({s.column for s in specs} - set(self.columns))
        if missing:
            raise ValueError(f"Not number columns in this table: {', '.join(missing)}.")
        return MpoProfile(tuple(specs), self.method.currentData(), self.skip_missing.isChecked())

    def set_profile(self, profile: MpoProfile) -> None:
        self.grid.setRowCount(0)
        for spec in profile.properties:
            self.add_property(spec)
        self.method.setCurrentIndex(max(0, self.method.findData(profile.method)))
        self.skip_missing.setChecked(profile.skip_missing)
        self._update()

    def _profile_values(self) -> dict:
        """The profile as a macro keeps it."""
        return json.loads(self.profile().to_json())

    def _set_values(self, values: dict) -> None:
        self.set_profile(MpoProfile.from_json(json.dumps(values)))

    def _update(self) -> None:
        for row in range(self.grid.rowCount()):
            shape = self._widget(row, SHAPE).currentData()
            bell = shape == "gaussian"
            curvy = shape in SIGMOIDS
            for col in (LOW, HIGH):
                self._widget(row, col).setEnabled(not bell)
            self._widget(row, HARD).setEnabled(not bell and not curvy)
            self._widget(row, TARGET).setEnabled(shape in ("target", "gaussian"))
            self._widget(row, WIDTH).setEnabled(bell)
            self._widget(row, STEEP).setEnabled(curvy)
        self._show_curve()
        self.refresh()

    def problem(self) -> str:
        try:
            self.profile()
        except ValueError as err:
            return str(err)
        return ""

    def verb(self) -> str:
        return f"Score {len(self.rows.oids()):,} Rows"

    def load_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Load MPO Profile", "", FILE_FILTER)
        if path:
            try:
                self.set_profile(MpoProfile.from_json(Path(path).read_text(encoding="utf-8")))
            except (OSError, ValueError) as err:
                ask.tell(self, "Load MPO Profile", "The profile was not loaded.", detail=str(err))

    def save_dialog(self) -> None:
        try:
            profile = self.profile()
        except ValueError as err:
            ask.tell(self, "Save MPO Profile", "The profile was not saved.", detail=str(err))
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save MPO Profile", "", FILE_FILTER)
        if path:
            Path(path if path.endswith(".json") else path + ".json").write_text(
                profile.to_json(), encoding="utf-8"
            )

    # -- scoring ------------------------------------------------------------------------------
    def run(self):
        profile = self.profile()
        self.score(profile, self._name())

    def _name(self) -> str:
        return self.output.text().strip() or DEFAULT_OUTPUT

    def keep_settings(self) -> None:
        global _last, _last_output
        _last, _last_output = self.profile(), self._name()

    def score(self, profile: MpoProfile, name: str = DEFAULT_OUTPUT) -> dict[str, str]:
        ctx = self.ctx
        oids = self.rows.oids()
        values = {s.column: numbers(ctx.table, s.column, oids) for s in profile.properties}
        overall, parts = profile.score(values)
        results = {name: (oids, NumberColumn.from_floats(overall, 3))}
        if self.per_property.isChecked():
            for spec, part in zip(profile.properties, parts, strict=True):
                results[f"{name}: {spec.column}"] = (oids, NumberColumn.from_floats(part, 3))
        names = ctx.apply_results(results, label="MPO score")
        scored = int(np.isfinite(overall).sum())
        ctx.show_message(f"Scored {scored:,} of {plural(len(oids), 'row')} in “{names[name]}”")
        return names
