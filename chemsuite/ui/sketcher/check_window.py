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

"""Structure ▸ Check Structure…: what is probably wrong with the drawing, beside the drawing.
Choosing a line selects its atoms, and the button on it repairs it where that is safe."""

from __future__ import annotations

from PySide6.QtCore import QSize, Qt, QTimer
from PySide6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.chem.sketch import checks
from chemsuite.ui.shell.look import control_height
from chemsuite.ui.sketcher.canvas import SketchCanvas

NOTHING = "No problems found."


class CheckWindow(QDialog):
    """Stays open while drawing goes on, and checks again after every edit."""

    def __init__(self, parent: QWidget | None, canvas: SketchCanvas) -> None:
        super().__init__(parent)
        self.setWindowTitle("Check Structure")
        self.setModal(False)
        self.canvas = canvas
        self.findings: list[checks.Finding] = []
        self.list = QTreeWidget()
        self.list.setColumnCount(2)
        self.list.setHeaderHidden(True)
        self.list.setRootIsDecorated(False)
        self.list.setWordWrap(True)
        # given the focus by the window, a list chooses its first line; a click lets the keys in
        self.list.setFocusPolicy(Qt.FocusPolicy.ClickFocus)
        header = self.list.header()
        header.setStretchLastSection(False)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.addWidget(self.list)
        self.resize(460, 280)
        # after the edit is done, once however many there were
        self._later = QTimer(self)
        self._later.setSingleShot(True)
        self._later.setInterval(0)
        self._later.timeout.connect(self.refresh)
        canvas.edited.connect(self._edited)
        self.list.itemClicked.connect(lambda item, _column: self.show_atoms(item))
        self.list.currentItemChanged.connect(lambda item, _old: self.show_atoms(item))

    def _edited(self) -> None:
        if self.isVisible():
            self._later.start()

    def showEvent(self, event) -> None:
        self.refresh()
        super().showEvent(event)

    def refresh(self) -> None:
        canvas = self.canvas
        self.findings = checks.find(canvas.sketch, canvas.report, canvas.wedge_problems)
        self.list.blockSignals(True)  # filling it is not choosing a line
        self.list.clear()
        for i, finding in enumerate(self.findings):
            item = QTreeWidgetItem([finding.text])
            item.setData(0, Qt.ItemDataRole.UserRole, i)
            item.setToolTip(0, finding.text)
            self.list.addTopLevelItem(item)
            if finding.fix is not None:
                button = QPushButton(finding.verb)
                button.setAutoDefault(False)
                button.clicked.connect(lambda _on=False, f=finding: self.fix(f))
                holder = QWidget()
                line = QHBoxLayout(holder)
                line.setContentsMargins(8, 3, 4, 3)
                line.addWidget(button)
                self.list.setItemWidget(item, 1, holder)
            item.setSizeHint(1, QSize(0, control_height() + 6))
        if not self.findings:
            item = QTreeWidgetItem([NOTHING])
            item.setFlags(Qt.ItemFlag.ItemIsEnabled)
            self.list.addTopLevelItem(item)
        self.list.blockSignals(False)

    def show_atoms(self, item: QTreeWidgetItem | None) -> None:
        index = item.data(0, Qt.ItemDataRole.UserRole) if item is not None else None
        if index is not None:
            self.canvas.select_atoms(self.findings[index].atoms)

    def fix(self, finding: checks.Finding) -> None:
        if finding.fix is not None:
            self.canvas.clear_selection()
            self.canvas.set_stereo(f"{finding.verb} (Check Structure)", finding.fix)
