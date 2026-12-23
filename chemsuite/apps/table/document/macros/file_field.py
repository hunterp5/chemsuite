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
"""The field for one file of a macro's step."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import QFileDialog, QLineEdit, QPushButton, QWidget

from chemsuite.apps.table.macros.files import FileQuestion, file_name
from chemsuite.ui.widgets.dialogs import inline


class FileField(QLineEdit):
    """A path, typed or chosen; empty while only the file's name is known."""

    def __init__(self, question: FileQuestion) -> None:
        super().__init__()
        self.question = question
        self.setText(question.path if Path(question.path).is_absolute() else "")
        self.setPlaceholderText(file_name(question.path) or "Choose a file")
        self.button = QPushButton("Browse…")
        self.button.setAutoDefault(False)
        self.button.clicked.connect(lambda _c=False: self.browse())

    def with_button(self) -> QWidget:
        return inline(self, self.button, stretch=0)

    def path(self) -> str:
        return self.text().strip()

    def problem(self) -> str:
        return self.question.problem(self.path())

    def browse(self) -> None:
        question = self.question
        start = self.path() or file_name(question.path)
        if not question.writes:
            path, _ = QFileDialog.getOpenFileName(self, question.title, start)
        else:
            path, _ = QFileDialog.getSaveFileName(
                self,
                question.title,
                start,
                f"*{question.suffix}",
                options=QFileDialog.Option.DontConfirmOverwrite,  # the run dialog asks
            )
        if path:
            typed = question.suffix and not path.lower().endswith(question.suffix)
            self.setText(f"{path}{question.suffix}" if typed else path)


__all__ = ["FileField"]
