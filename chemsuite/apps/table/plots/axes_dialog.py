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
"""The Axes dialog of a 2D plot: each axis's range, direction and numbers."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace

from PySide6.QtWidgets import QCheckBox, QComboBox, QWidget

from chemsuite.apps.table.plotdata.axis_range import NUMBERS, PLAIN, AxisLook

from .dialog_button import DialogButton, SettingsDialog
from .scale_controls import RangeEdit
from .spec import LOG_AXES, SET_AXES

AXES = {"x": "X Axis", "y": "Y Axis", "right": "Right Y Axis"}
NAMES = {"x": "X", "y": "Y", "right": "Right Y"}


@dataclass(frozen=True)
class Offered:
    """What the plot's axes let the user choose now."""

    numbers: Mapping[str, bool] = field(default_factory=dict)  # each axis: holds numbers
    logs: Mapping[str, bool] = field(default_factory=dict)


@dataclass(frozen=True)
class AxisFields:
    range: RangeEdit
    reverse: QCheckBox
    numbers: QComboBox

    def look(self) -> AxisLook:
        low, high = self.range.value()
        return AxisLook(low, high, self.reverse.isChecked(), self.numbers.currentData())

    def show(self, look: AxisLook) -> None:
        self.range.set_value((look.low, look.high))
        self.reverse.setChecked(look.reverse)
        self.numbers.setCurrentIndex(self.numbers.findData(look.numbers))


class AxesDialog(SettingsDialog):
    def __init__(self, parent: QWidget, looks: Mapping[str, AxisLook], offered: Offered) -> None:
        super().__init__(parent, "Axes", guide="plot-settings")
        self.offered = offered
        self.fields: dict[str, AxisFields] = {}
        self.parts = {}
        for key, title in AXES.items():
            section = self.parts[key] = self.section(title)
            fields = self.fields[key] = AxisFields(
                RangeEdit("this axis"), QCheckBox("Reversed"), QComboBox()
            )
            for name, shown in NUMBERS.items():
                fields.numbers.addItem(shown, name)
            section.row(
                "Range",
                fields.range,
                help="What the axis runs between when the view is reset; on a log axis, the "
                "values themselves. Auto follows the data",
            )
            section.row(
                "Direction",
                fields.reverse,
                help="Run the axis from its highest value to its lowest",
            )
            section.row(
                "Numbers",
                fields.numbers,
                help="How the axis writes its numbers. Percent writes 0.25 as 25%",
            )
            fields.show(looks[key])
            for edit in (fields.range.low, fields.range.high):
                edit.textEdited.connect(self.edited)
            fields.range.changed.connect(self.edited)
            fields.reverse.toggled.connect(self.edited)
            fields.numbers.currentIndexChanged.connect(self.edited)
        self.offer(offered)

    def offer(self, offered: Offered) -> None:
        """Show the settings the plot's axes have now."""
        self.offered = offered
        for key, section in self.parts.items():
            fields, numbers = self.fields[key], offered.numbers.get(key)
            section.setVisible(numbers is not None)
            section.set_row_visible(fields.range, bool(numbers))
            section.set_row_visible(fields.numbers, bool(numbers))
            section.set_row_visible(fields.reverse, key != "right")  # the left axis's
        self.refresh()

    def looks(self) -> dict[str, AxisLook]:
        return {key: fields.look() for key, fields in self.fields.items()}

    def problem(self) -> str:
        for key, look in self.looks().items():
            problem = look.problem(self.offered.logs.get(key, False))
            if problem and self.offered.numbers.get(key):
                return f"{NAMES[key]}: {problem}"
        return ""


class AxesButton(DialogButton):
    """Axes…, and the axes' settings."""

    def __init__(self) -> None:
        super().__init__("Edit…")
        self.setToolTip("The range, direction and numbers of the plot's axes")
        self._looks = dict.fromkeys(AXES, PLAIN)
        self._offered = Offered()

    def offer(self, kind: str, *, x_numbers: bool, right: bool, logs: tuple[bool, bool]) -> None:
        """Follow the plot: its *kind*, and whether X holds numbers, the right axis is used and
        each axis is logarithmic."""
        if kind not in SET_AXES:
            self._offered = Offered()
            self.close_dialog()
            return
        x, y = SET_AXES[kind]
        numbers = {"x": x and x_numbers, "y": y, **({"right": True} if right else {})}
        can_log = LOG_AXES.get(kind, (kind == "dose", False))
        log_x, log_y = can_log[0] and logs[0], can_log[1] and logs[1]
        self._offered = Offered(numbers, {"x": log_x, "y": log_y, "right": log_y})
        if isinstance(self.dialog, AxesDialog):
            self.dialog.offer(self._offered)

    def looks(self) -> dict[str, AxisLook]:
        """The settings as :class:`~.spec.PlotSpec` takes them; those not offered are plain."""
        found = {}
        for key, look in self._looks.items():
            numbers = self._offered.numbers.get(key)
            if numbers is None:
                look = PLAIN
            elif not numbers:
                look = AxisLook(reverse=look.reverse)
            found[f"{key}_axis"] = replace(look, reverse=False) if key == "right" else look
        return found

    def state(self) -> dict:
        return {key: look.state() for key, look in self._looks.items()}

    def set_state(self, state: object) -> None:
        """Put back what :meth:`state` gave; an axis not in it keeps its settings."""
        if isinstance(state, Mapping):
            for key in AXES:
                if key in state:
                    self._looks[key] = AxisLook.from_state(state[key])
            if isinstance(self.dialog, AxesDialog) and self._looks != self.dialog.looks():
                self.close_dialog()

    def make_dialog(self, parent: QWidget) -> AxesDialog:
        dialog = AxesDialog(parent, self._looks, self._offered)
        before = dict(self._looks)
        dialog.changed.connect(lambda: self._take(dialog.looks()))
        dialog.rejected.connect(lambda: self._take(before))
        return dialog

    def _take(self, looks: dict[str, AxisLook]) -> None:
        if looks != self._looks:
            self._looks = dict(looks)
            self.changed.emit()
