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
"""Folding parts of the workbench: a section that folds down to its header (More Options), and
a side column that folds to a strip at the window's edge (the Structures list)."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QSizePolicy, QToolButton, QVBoxLayout, QWidget


class FoldingSection(QWidget):
    """A header that folds the section, over ``body``, whose layout ``inside`` takes the
    section's contents."""

    def __init__(self, title: str = "", tip: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.header = QToolButton()
        self.header.setAutoRaise(True)
        self.header.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.header.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.header.setText(title)
        self.header.setToolTip(tip)
        self.header.clicked.connect(lambda: self.unfold(not self.unfolded()))

        self.body = QWidget()
        self.inside = QVBoxLayout(self.body)
        self.inside.setContentsMargins(0, 0, 0, 0)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)
        layout.addWidget(self.header)
        layout.addWidget(self.body, 1)
        self.unfold(True)

    def unfolded(self) -> bool:
        return not self.body.isHidden()

    def unfold(self, on: bool) -> None:
        """Show the body (*on*) or only the header."""
        self.body.setVisible(on)
        self.header.setArrowType(Qt.ArrowType.DownArrow if on else Qt.ArrowType.RightArrow)
        if not on:  # folded, the section is only as tall as its header
            self.setMaximumHeight(self.header.sizeHint().height() + 8)
        else:
            self.setMaximumHeight(16_777_215)


class SideColumn(QWidget):
    """A column at the left of the workbench: a header with its title over its contents, that
    folds to a strip as wide as its arrow, leaving the rest of the width to what is beside it."""

    folding = Signal(bool)  # about to fold (True) or open
    folded = Signal(bool)

    def __init__(self, title: str, tip: str, contents: QWidget) -> None:
        super().__init__()
        self._title = title
        self._tip = tip
        self.contents = contents
        self.header = QToolButton()
        self.header.setAutoRaise(True)
        self.header.clicked.connect(lambda: self.fold(not self.is_folded()))
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)
        layout.addWidget(self.header)
        layout.addWidget(contents, 1)
        layout.addStretch(0)  # folded, the arrow stays at the top
        self._draw(False)

    def is_folded(self) -> bool:
        return self.contents.isHidden()

    def fold(self, on: bool) -> None:
        """Fold to the strip (*on*), or show the column again."""
        if on != self.is_folded():
            self.folding.emit(on)
            self._draw(on)
            self.folded.emit(on)

    def _draw(self, folded: bool) -> None:
        self.contents.setVisible(not folded)
        self.header.setText("" if folded else self._title)
        self.header.setToolTip(f"Show {self._title}" if folded else self._tip)
        self.header.setArrowType(Qt.ArrowType.RightArrow if folded else Qt.ArrowType.LeftArrow)
        self.header.setToolButtonStyle(
            Qt.ToolButtonStyle.ToolButtonIconOnly
            if folded
            else Qt.ToolButtonStyle.ToolButtonTextBesideIcon
        )
        across = QSizePolicy.Policy.Fixed if folded else QSizePolicy.Policy.Expanding
        self.header.setSizePolicy(across, QSizePolicy.Policy.Fixed)
        self.setMaximumWidth(self.header.sizeHint().width() + 8 if folded else 16_777_215)
