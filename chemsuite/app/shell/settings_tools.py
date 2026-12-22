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
"""The Settings window's External page: where the programs an application runs are."""

from __future__ import annotations

import os
from collections.abc import Collection
from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from chemsuite.core import external_tools as et

if TYPE_CHECKING:
    from .settings_dialog import SettingsDialog

LOCK = "🔒 "
LOCKED_TIP = "Set by your IT department (machine policy)"
NETWORK_OFF_TIP = "Downloads are turned off by your IT department (machine policy)."


def page_form(page: QWidget, width: int | None = 440) -> QFormLayout:
    """A page's rows, laid out as the tool dialogs' are, at most *width* wide."""
    body = QWidget()
    if width is not None:
        body.setMaximumWidth(width)
    across = QHBoxLayout(page)
    across.setContentsMargins(20, 20, 20, 20)
    across.addWidget(body, 1)
    if width is not None:
        across.addStretch()
    form = QFormLayout(body)
    form.setContentsMargins(0, 0, 0, 0)
    form.setLabelAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
    form.setHorizontalSpacing(12)
    form.setVerticalSpacing(8)
    return form


class ToolsPage(QWidget):
    """The External page: the paths of the programs *external* (ids of ``external_tools``). An
    application whose programs need a test or a button of their own has a subclass."""

    def __init__(self, dialog: SettingsDialog, external: Collection[str]) -> None:
        super().__init__()
        self.dialog = dialog
        self.edits: dict[str, QLineEdit] = {}
        self.results: dict[str, QLabel] = {}
        form = page_form(self, width=None)
        for tool in et.visible_tools():
            if tool.id not in external:
                continue
            edit = QLineEdit(dialog.user.tool_paths.get(tool.id, ""))
            found = et.resolve(tool.id, type(dialog.user)()) if tool.names else None
            edit.setPlaceholderText(f"Found: {found}" if found else "Not found")
            edit.setToolTip(tool.help)
            browse = QPushButton("Browse…")
            browse.clicked.connect(lambda _c=False, t=tool: self.browse(t))
            test = QPushButton("Test")
            test.clicked.connect(lambda _c=False, t=tool: self.test(t.id))
            result = QLabel()
            result.setWordWrap(True)
            result.hide()  # shown once Test has something to say
            row = QHBoxLayout()
            row.setSpacing(8)
            row.addWidget(edit, 1)
            extra = self.button(tool.id)
            if extra is not None:
                row.addWidget(extra)
            row.addWidget(browse)
            row.addWidget(test)
            box = QVBoxLayout()
            box.addLayout(row)
            box.addWidget(result)
            label = QLabel(tool.title + ":")
            label.setToolTip(tool.help)
            form.addRow(label, box)
            if dialog.lock(edit, f"tool_paths.{tool.id}"):
                browse.setEnabled(False)
                label.setText(LOCK + label.text())
            edit.textChanged.connect(lambda text, t=tool.id: self._store(t, text))
            self.edits[tool.id] = edit
            self.results[tool.id] = result

    def _store(self, tool_id: str, text: str) -> None:
        if text.strip():
            self.dialog.user.tool_paths[tool_id] = text.strip()
        else:
            self.dialog.user.tool_paths.pop(tool_id, None)

    def browse(self, tool: et.ExternalTool) -> None:
        start = self.edits[tool.id].text() or os.path.expanduser("~")
        if tool.kind == "folder":
            path = QFileDialog.getExistingDirectory(self, tool.title, start)
        else:
            path, _ = QFileDialog.getOpenFileName(self, tool.title, start)
        if path:
            self.edits[tool.id].setText(path)

    def test(self, tool_id: str) -> tuple[bool, str]:
        ok, message = self.probe(tool_id)
        self.results[tool_id].setText(("✓ " if ok else "✗ ") + message)
        self.results[tool_id].show()
        return ok, message

    # -- for an application's own programs --------------------------------------------------------
    def button(self, tool_id: str) -> QPushButton | None:
        """A button of the program's own, before Browse…."""
        return None

    def probe(self, tool_id: str) -> tuple[bool, str]:
        """What Test says of the program: ``(ok, message)``."""
        path = self.edits[tool_id].text().strip() or et.resolve(tool_id, self.dialog.user) or ""
        return et.test_tool(tool_id, path) if path else (False, "Not found.")

    def reset(self) -> None:
        for tool_id, edit in self.edits.items():
            if edit.isEnabled():
                edit.clear()
                self.dialog.user.tool_paths.pop(tool_id, None)
