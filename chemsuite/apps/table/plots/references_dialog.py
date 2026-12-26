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
"""The Reference Lines dialog: a row for each line or band marked on a plot."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from PySide6.QtCore import Signal
from PySide6.QtGui import QColor, QIcon, QPixmap
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLineEdit,
    QPushButton,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.plotdata.references import (
    COLORS,
    LONGEST_NOTE,
    MOST,
    Reference,
    references,
)
from chemsuite.apps.table.plotdata.style import parse_range

from .dialog_button import DialogButton, SettingsDialog
from .spec import OBSPRED

NAMES = {"x": "X", "y": "Y", "right": "Right Y"}
LINE, BAND = "line", "band"


def can_reference(kind: str, axes: Mapping[str, bool]) -> dict[str, bool]:
    """The axes of *kind* a line can be drawn at: those holding numbers. *axes*: the ones the
    user can set, and whether each holds numbers."""
    if kind == OBSPRED or kind in GUIDES:
        return {"x": True, "y": True}
    return {axis: True for axis, numbers in axes.items() if numbers}


class ReferenceRow(QWidget):
    edited = Signal()
    removed = Signal()

    def __init__(self, reference: Reference | None, axes: Sequence[str]) -> None:
        super().__init__()
        self.axis, self.shape, self.color = QComboBox(), QComboBox(), QComboBox()
        self.low, self.high, self.note = QLineEdit(), QLineEdit(), QLineEdit()
        for key, title in ((LINE, "Line"), (BAND, "Band")):
            self.shape.addItem(title, key)
        for key, (title, rgb) in COLORS.items():
            swatch = QPixmap(12, 12)
            swatch.fill(QColor(*rgb))
            self.color.addItem(QIcon(swatch), title, key)
        self.remove = QToolButton()
        self.remove.setText("✕")
        self.remove.setAutoRaise(True)
        for widget, tip in (
            (self.axis, "The axis it is drawn at a value of"),
            (self.shape, "A line at one value, or a band between two"),
            (self.low, "The value, as the axis labels it (on a log axis, not its log)"),
            (self.high, "Where the band ends"),
            (self.note, "Text written beside it, inside the plot"),
            (self.color, "Its color"),
            (self.remove, "Remove it"),
        ):
            widget.setToolTip(tip)
        self.high.setPlaceholderText("To")
        self.note.setPlaceholderText("Note")
        self.note.setMaxLength(LONGEST_NOTE)
        self.low.setFixedWidth(72)
        self.high.setFixedWidth(72)
        self.note.setMinimumWidth(160)
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(8)
        for widget in (
            self.axis, self.shape, self.low, self.high, self.note, self.color, self.remove,
        ):  # fmt: skip
            row.addWidget(widget)
        self.offer(axes, reference.axis if reference else "y" if "y" in axes else axes[0])
        if reference is not None:
            self.low.setText(f"{reference.low:g}")
            self.high.setText("" if reference.high is None else f"{reference.high:g}")
            self.shape.setCurrentIndex(int(reference.high is not None))
            self.note.setText(reference.note)
            self.color.setCurrentIndex(self.color.findData(reference.color))
        self._shape_changed()
        self.shape.currentIndexChanged.connect(self._shape_changed)
        for combo in (self.axis, self.shape, self.color):
            combo.currentIndexChanged.connect(self.edited)
        for edit in (self.low, self.high, self.note):
            edit.textEdited.connect(self.edited)
        self.remove.clicked.connect(self.removed)

    def offer(self, axes: Sequence[str], current: str | None = None) -> None:
        """List *axes*, and the one this row is on even if the plot does not have it now."""
        current = current or self.axis.currentData()
        self.axis.blockSignals(True)
        self.axis.clear()
        for key, title in NAMES.items():
            if key in axes or key == current:
                self.axis.addItem(title, key)
        self.axis.setCurrentIndex(self.axis.findData(current))
        self.axis.blockSignals(False)

    def _shape_changed(self) -> None:
        band = self.shape.currentData() == BAND
        self.high.setEnabled(band)
        self.low.setPlaceholderText("From" if band else "Value")

    def problem(self, logs: Mapping[str, bool]) -> str:
        band = self.shape.currentData() == BAND
        for edit in (self.low, self.high) if band else (self.low,):
            if edit.text().strip() and parse_range(edit.text()) is None:
                return f"“{edit.text().strip()}” is not a number"
        low, high = parse_range(self.low.text()), parse_range(self.high.text())
        if band and low is not None and high is not None and low >= high:
            return "A band must start below its end"
        end = high if band else low
        if logs.get(self.axis.currentData()) and end is not None and end <= 0:
            return "A log axis has only values above zero"
        return ""

    def value(self) -> Reference | None:
        """What the row describes (None: its values are not all there yet)."""
        band = self.shape.currentData() == BAND
        low = parse_range(self.low.text())
        high = parse_range(self.high.text()) if band else None
        if low is None or (band and high is None):
            return None
        note = self.note.text().strip()
        return Reference(self.axis.currentData(), low, high, note, self.color.currentData())


class ReferencesDialog(SettingsDialog):
    def __init__(
        self,
        parent: QWidget,
        found: Sequence[Reference],
        axes: Mapping[str, bool],
        logs: Mapping[str, bool],
    ) -> None:
        super().__init__(parent, "Reference Lines", guide="plot-settings")
        self.axes, self.logs = list(axes), dict(logs)
        self.rows: list[ReferenceRow] = []
        holder = QWidget()
        self._list = QVBoxLayout(holder)
        self._list.setContentsMargins(0, 0, 0, 0)
        self._list.setSpacing(6)
        section = self.section("")
        section.wide(holder)
        self.add = QPushButton("Add")
        self.add.setAutoDefault(False)
        self.add.setToolTip("Add a line or a band")
        self.add.clicked.connect(lambda: self.add_row())
        line = QHBoxLayout()
        line.addWidget(self.add)
        line.addStretch(1)
        buttons = QWidget()
        line.setContentsMargins(0, 0, 0, 0)
        buttons.setLayout(line)
        section.wide(buttons)
        for reference in found:
            self.add_row(reference)
        if not found:
            self.add_row()
        self.refresh()

    def add_row(self, reference: Reference | None = None) -> ReferenceRow:
        row = ReferenceRow(reference, self.axes)
        row.edited.connect(self.edited)
        row.removed.connect(lambda: self._remove(row))
        self.rows.append(row)
        self._list.addWidget(row)
        self.add.setEnabled(len(self.rows) < MOST)
        if reference is None:
            row.low.setFocus()
        return row

    def _remove(self, row: ReferenceRow) -> None:
        self.rows.remove(row)
        self._list.removeWidget(row)
        row.hide()
        row.deleteLater()
        self.add.setEnabled(True)
        self.edited()

    def offer(self, axes: Mapping[str, bool], logs: Mapping[str, bool]) -> None:
        self.axes, self.logs = list(axes), dict(logs)
        for row in self.rows:
            row.offer(self.axes)
        self.refresh()

    def references(self) -> tuple[Reference, ...]:
        found = (row.value() for row in self.rows)
        return tuple(reference for reference in found if reference is not None)

    def problem(self) -> str:
        return next((p for row in self.rows if (p := row.problem(self.logs))), "")


class ReferencesButton(DialogButton):
    """Reference Lines ▸ Edit…, and the lines and bands of the plot."""

    def __init__(self) -> None:
        super().__init__("Edit…")
        self.setToolTip("Mark values or ranges on the axes with a line or a band, and a note")
        self._found: tuple[Reference, ...] = ()
        self._axes: dict[str, bool] = {}
        self._logs: dict[str, bool] = {}

    def offer(self, axes: Mapping[str, bool], logs: Mapping[str, bool]) -> None:
        """Follow the plot: the axes that hold numbers, and which of them are logarithmic."""
        self._axes, self._logs = dict(axes), dict(logs)
        if not axes:
            self.close_dialog()
        elif isinstance(self.dialog, ReferencesDialog):
            self.dialog.offer(axes, logs)

    def value(self) -> tuple[Reference, ...]:
        """Those on the axes the plot has."""
        return tuple(r for r in self._found if r.axis in self._axes)

    def state(self) -> list[dict]:
        return [reference.state() for reference in self._found]

    def set_state(self, state: object) -> None:
        self._found = references(state)
        if isinstance(self.dialog, ReferencesDialog) and self._found != self.dialog.references():
            self.close_dialog()

    def make_dialog(self, parent: QWidget) -> ReferencesDialog:
        dialog = ReferencesDialog(parent, self._found, self._axes, self._logs)
        before = self._found
        dialog.changed.connect(lambda: self._take(dialog.references()))
        dialog.rejected.connect(lambda: self._take(before))
        return dialog

    def _take(self, found: tuple[Reference, ...]) -> None:
        if found != self._found:
            self._found = found
            self.changed.emit()
