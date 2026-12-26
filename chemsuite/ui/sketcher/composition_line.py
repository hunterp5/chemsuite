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

"""The line under the drawing: formula, molecular weight and exact mass of the selection, or of
the whole drawing. Clicking a value copies it."""

from __future__ import annotations

import re

from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication, QMouseEvent
from PySide6.QtWidgets import QHBoxLayout, QLabel, QSizePolicy, QToolTip, QWidget

from chemsuite.chem.sketch import composition
from chemsuite.ui.sketcher.canvas import SketchCanvas


def formula_html(formula: str) -> str:
    """C2H6N+ with its counts lowered and its charge raised."""
    body, charge = re.fullmatch(r"(.*?)([+-]\d*)?", formula).groups()
    if charge:  # RDKit writes +2, chemists 2+
        charge = f"<sup>{charge[1:]}{'+' if charge[0] == '+' else '−'}</sup>"
    return re.sub(r"(\d+)", r"<sub>\1</sub>", body) + (charge or "")


class _Value(QLabel):
    """A value that is copied when it is clicked."""

    def __init__(self) -> None:
        super().__init__()
        self.value = ""
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setTextFormat(Qt.TextFormat.RichText)

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        inside = self.rect().contains(event.position().toPoint())
        if event.button() == Qt.MouseButton.LeftButton and inside and self.value:
            QGuiApplication.clipboard().setText(self.value)
            QToolTip.showText(event.globalPosition().toPoint(), f"Copied {self.value}", self)


class CompositionLine(QWidget):
    """Follows *canvas*. The line keeps its height when it is empty, so the drawing stays put."""

    def __init__(self, canvas: SketchCanvas) -> None:
        super().__init__()
        self.canvas = canvas
        self.formula, self.weight, self.exact = _Value(), _Value(), _Value()
        self.values = (self.formula, self.weight, self.exact)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(20)
        for value in self.values:
            layout.addWidget(value)
        layout.addStretch(1)
        self.setFixedHeight(self.fontMetrics().height() + 8)
        # a long formula is cut off rather than widening the window
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        canvas.changed.connect(self.refresh)
        canvas.selection_changed.connect(self.refresh)
        self.refresh()

    def refresh(self) -> None:
        canvas = self.canvas
        found = composition.of(canvas.sketch, canvas.report, canvas.selected_atoms or None)
        for value in self.values:
            value.setVisible(found is not None)
            value.value = ""
        if found is None:
            return
        whose = "the selection" if canvas.selected_atoms else "the drawing"
        self._show(self.formula, "", found.formula, f"Formula of {whose}")
        self._show(self.weight, "MW ", f"{found.weight:.2f}", f"Molecular weight of {whose}")
        self._show(self.exact, "Exact Mass ", f"{found.exact:.4f}", f"Exact mass of {whose}")

    @staticmethod
    def _show(label: _Value, title: str, value: str, tip: str) -> None:
        label.value = value
        label.setText(title + (value if title else formula_html(value)))
        label.setToolTip(f"{tip}; click to copy")
