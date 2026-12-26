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

"""The periodic table, opened from the button under the elements: one click picks the element
to draw with."""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QDialog, QGridLayout, QToolButton, QWidget

from chemsuite.chem.sketch import periodic_table
from chemsuite.ui.shell.look import is_dark
from chemsuite.ui.sketcher.painting import element_color
from chemsuite.ui.sketcher.toolbar import BUTTON, BUTTON_STYLE


class PeriodicTable(QDialog):
    """Emits :attr:`chosen` with the symbol clicked and closes. *current* is shown pressed."""

    chosen = Signal(str)

    def __init__(self, parent: QWidget | None = None, current: str = "") -> None:
        super().__init__(parent)
        self.setWindowTitle("Periodic Table")
        self.buttons: dict[str, QToolButton] = {}
        grid = QGridLayout(self)
        grid.setContentsMargins(12, 12, 12, 12)
        grid.setSpacing(2)
        grid.setRowMinimumHeight(min(periodic_table.F_BLOCK.values()) - 1, 8)  # above the f-block
        grid.setSizeConstraint(QGridLayout.SizeConstraint.SetFixedSize)
        dark = is_dark(self.palette())
        for element in periodic_table.elements():
            button = QToolButton()
            button.setText(element.symbol)
            button.setToolTip(f"{element.name} · {element.number} · {element.weight:g}")
            button.setCheckable(True)
            button.setChecked(element.symbol == current)
            button.setAutoRaise(True)
            button.setFixedSize(BUTTON, BUTTON)
            plain = element.symbol in ("C", "H")
            ink = "palette(button-text)" if plain else element_color(element.symbol, dark).name()
            button.setStyleSheet(
                f"QToolButton {{ color: {ink}; }} {BUTTON_STYLE}"
                " QToolButton:checked { color: palette(highlighted-text); }"
            )
            button.clicked.connect(lambda _on=False, s=element.symbol: self.pick(s))
            grid.addWidget(button, element.row, element.column)
            self.buttons[element.symbol] = button
        if current in self.buttons:
            self.buttons[current].setFocus()

    def pick(self, symbol: str) -> None:
        self.accept()
        self.chosen.emit(symbol)
