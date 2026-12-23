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
"""What a macro asks before it runs: which of this table's columns stand for the ones it needs,
and the files it reads and writes."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFileDialog,
    QLineEdit,
    QPushButton,
    QWidget,
)

from chemsuite.apps.table.macros.columns import needed
from chemsuite.apps.table.macros.files import FileQuestion, answered, file_name
from chemsuite.apps.table.macros.model import ANY, Macro
from chemsuite.apps.table.model.table import Table
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import ToolDialog, inline


def missing(macro: Macro, table: Table) -> dict[str, str]:
    """``{column: kind}`` the macro needs and *table* does not have as that kind."""
    return {
        name: kind
        for name, kind in needed(macro.steps).items()
        if name not in table or kind not in (ANY, table.kind(name))
    }


def _kind(kind: str) -> str:
    """*kind* before the word "column"."""
    return "" if kind == ANY else f"{kind} "


class RunMacroDialog(ToolDialog):
    """One row for each *wanted* column (name to kind) and for each file in question; *start* gets
    the macro with its files, the columns chosen and the files to replace."""

    def __init__(
        self,
        parent: QWidget,
        macro: Macro,
        wanted: Mapping[str, str],
        table: Table,
        files: Sequence[FileQuestion],
        start: Callable[[Macro, dict[str, str], set[Path]], object],
    ) -> None:
        super().__init__(parent, f"Run {macro.name}", guide="macros")
        self.macro = macro
        self.wanted = dict(wanted)
        self._start = start
        self.boxes: dict[str, QComboBox] = {}
        if wanted:
            self._ask_columns(table)
        self.files = {question: QLineEdit() for question in files}
        self.replace = QCheckBox("Replace files that exist")
        if files:
            self._ask_files()
        self.refresh()

    def _ask_columns(self, table: Table) -> None:
        section = self.section("Columns")
        for name, kind in self.wanted.items():
            box = QComboBox()
            box.setPlaceholderText("Choose a column")
            box.addItems([n for n in table.column_names if kind in (ANY, table.kind(n))])
            box.setCurrentIndex(-1)  # never a guess: the wrong column would run without a word
            box.currentIndexChanged.connect(lambda _i: self.refresh())
            section.row(name, box, help=f"The {_kind(kind)}column to use for “{name}”.")
            self.boxes[name] = box

    def _ask_files(self) -> None:
        section = self.section("Files")
        for question, field in self.files.items():
            known = Path(question.path).is_absolute()
            field.setText(question.path if known else "")
            field.setPlaceholderText(file_name(question.path) or "Choose a file")
            field.textChanged.connect(lambda _t: self.refresh())
            browse = QPushButton("Browse…")
            browse.setAutoDefault(False)
            browse.clicked.connect(lambda _c=False, q=question: self.browse(q))
            does = "write" if question.writes else "read"
            section.row(
                f"{question.step + 1}. {question.title}",
                inline(field, browse, stretch=0),
                help=f"The file for this step to {does}.",
            )
        if any(question.writes for question in self.files):
            section.row(
                "Existing files",
                self.replace,
                help="Without this, a file that exists is never written over.",
            )
            self.replace.toggled.connect(lambda _on: self.refresh())

    def browse(self, question: FileQuestion) -> None:
        field = self.files[question]
        start = field.text() or file_name(question.path)
        if not question.writes:
            path, _ = QFileDialog.getOpenFileName(self, question.title, start)
        else:
            path, _ = QFileDialog.getSaveFileName(
                self,
                question.title,
                start,
                f"*{question.suffix}",
                options=QFileDialog.Option.DontConfirmOverwrite,  # the check box asks
            )
        if path:
            typed = question.suffix and not path.lower().endswith(question.suffix)
            field.setText(f"{path}{question.suffix}" if typed else path)

    def _replaced(self) -> set[Path]:
        paths = {Path(f.text().strip()) for q, f in self.files.items() if q.writes}
        return {path for path in paths if path.exists()}

    def problem(self) -> str:
        for name, box in self.boxes.items():
            if not box.count():
                kind = _kind(self.wanted[name])
                return f"“{name}” needs a {kind}column, and this table has none."
        if any(box.currentIndex() < 0 for box in self.boxes.values()):
            return "Choose a column for each."
        for question, field in self.files.items():
            problem = question.problem(field.text().strip())
            if problem:
                return problem
        existing = sorted(path.name for path in self._replaced())
        if existing and not self.replace.isChecked():
            verb = "exists" if len(existing) == 1 else "exist"
            return f"{' and '.join(existing)} already {verb}."
        return ""

    def verb(self) -> str:
        return f"Run {plural(sum(step.enabled for step in self.macro.steps), 'Step')}"

    def run(self):
        chosen = {(q.step, q.key): field.text().strip() for q, field in self.files.items()}
        names = {name: box.currentText() for name, box in self.boxes.items()}
        self._start(answered(self.macro, chosen), names, self._replaced())


__all__ = ["RunMacroDialog", "missing"]
