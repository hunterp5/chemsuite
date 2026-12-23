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
"""A step's files, and the other settings of Append, Merge and Export: what Manage Macros changes
without the file at hand."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace

from PySide6.QtWidgets import QCheckBox, QComboBox, QWidget

from chemsuite.apps.table.macros.files import (
    EXPORT,
    MERGE,
    FileQuestion,
    file_name,
    files_of,
    with_files,
    writes,
)
from chemsuite.apps.table.macros.model import Step
from chemsuite.apps.table.model.save import EXPORT_DELIMITERS
from chemsuite.ui.widgets.dialogs import Captured, Field, ToolDialog

from .file_field import FileField

ROWS = (("All", "all"), ("Visible", "visible"), ("Selected", "selected"))


class StepFilesDialog(ToolDialog):
    """The files of *step*, each a path or asked for on every run; *save* gets the changed step."""

    def __init__(self, parent: QWidget, step: Step, save: Callable[[Step], object]) -> None:
        super().__init__(parent, step.title, guide="macros")
        self.step = step
        self.files: dict[str, FileField] = {}
        self.ask: dict[str, QCheckBox] = {}
        section = self.section("Files")
        paths = files_of(step)
        for key, path in paths.items():
            label = "File" if len(paths) == 1 else key.replace("_", " ").capitalize()
            field = FileField(FileQuestion(0, key, step.title, path, writes(step)))
            ask = QCheckBox("Ask each time")
            field.textChanged.connect(lambda _t: self.refresh())
            ask.toggled.connect(field.setDisabled)
            ask.toggled.connect(field.button.setDisabled)
            ask.toggled.connect(lambda _on: self.refresh())
            ask.setChecked(not field.path())
            section.row(label, field.with_button())
            section.row("", ask, help="Choose the file whenever the macro runs.")
            self.files[key], self.ask[key] = field, ask
        settings = self._other_settings()
        self.recordable(
            **{key: Field(lambda k=key: self.path(k), lambda _value: None) for key in paths},
            **settings,
        )
        for key, widget in settings.items():
            if isinstance(widget, QCheckBox):
                widget.setChecked(step.settings.get(key) is True)
            else:
                widget.setCurrentIndex(max(0, widget.findData(step.settings.get(key))))
        self.edit_step(lambda found: save(self._changed(found)))

    def _other_settings(self) -> dict[str, QComboBox | QCheckBox]:
        found: dict[str, QComboBox | QCheckBox] = {}
        if self.step.kind == EXPORT:
            section = self.section("Output")
            found["rows"] = section.row("Rows", _choice(ROWS))
            if "delimiter" in self.step.settings:
                found["delimiter"] = section.row("Delimiter", _choice(EXPORT_DELIMITERS))
            if "header" in self.step.settings:
                found["header"] = section.row("Header", QCheckBox("Write column names"))
        elif self.step.kind == MERGE:
            section = self.section("Method")
            values = _choice((("Replace them", True), ("Keep them, fill blanks", False)))
            found["replace"] = section.row("Values in the table", values)
            add = QCheckBox("Add them as new rows")
            found["add_unmatched"] = section.row("Rows with no match", add)
        return found

    def path(self, key: str) -> str:
        """The path to keep: only the file's name when it is asked for."""
        field = self.files[key]
        if not self.ask[key].isChecked():
            return field.path()
        name = file_name(field.path())
        fits = name and name.lower().endswith(field.question.suffix)
        return name if fits else file_name(field.question.path)

    def problem(self) -> str:
        for key, field in self.files.items():
            if not self.ask[key].isChecked() and field.problem():
                return field.problem()
        return ""

    def _changed(self, found: Captured) -> Step:
        rest = {key: value for key, value in found.settings.items() if key not in self.files}
        step = replace(self.step, settings={**self.step.settings, **rest})
        return with_files(step, {key: found.settings[key] for key in self.files})


def _choice(items) -> QComboBox:
    box = QComboBox()
    for title, value in items:
        box.addItem(title, value)
    return box


__all__ = ["StepFilesDialog"]
