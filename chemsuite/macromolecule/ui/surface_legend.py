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
"""What the chosen surface's colors mean: a gradient with its ends named, or a swatch for each
class. Clicking a color asks for another."""

from __future__ import annotations

from PySide6.QtCore import QEvent, QRectF, QSize, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QIcon,
    QLinearGradient,
    QPainter,
    QPaintEvent,
    QPen,
    QPixmap,
    QShowEvent,
)
from PySide6.QtWidgets import (
    QFrame,
    QGridLayout,
    QScrollArea,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from chemsuite.macromolecule.look.legend import RGB, Entry, Legend

#: px: a swatch, the gradient's height, and the most the classes take before they scroll
SWATCH, BAR, TALLEST = 14, 12, 132
COLUMNS = 2
#: where a gradient's low, middle and high colors go under it
_SIDES = (Qt.AlignmentFlag.AlignLeft, Qt.AlignmentFlag.AlignHCenter, Qt.AlignmentFlag.AlignRight)


class SurfaceLegend(QWidget):
    #: a color was clicked: its key in the legend
    picked = Signal(str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._inside: QWidget | None = None
        self.legend = Legend()
        self.buttons: dict[str, QToolButton] = {}
        self.bar = _Bar()
        self._scroll = QScrollArea()
        self._scroll.setFrameShape(QFrame.Shape.NoFrame)
        self._scroll.setWidgetResizable(True)
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._scroll.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        layout.addWidget(self.bar)
        layout.addWidget(self._scroll)
        self.set_legend(self.legend)

    def set_legend(self, legend: Legend) -> None:
        """Show *legend*. The buttons are kept while its entries are the same ones: Qt may be
        inside the one just clicked."""
        named = [(e.key, e.title) for e in legend.entries]
        if self._inside is None or legend.ramp != self.legend.ramp or named != [
            (e.key, e.title) for e in self.legend.entries
        ]:  # fmt: skip
            self._rebuild(legend)
        self.legend = legend
        for entry in legend.entries:
            button = self.buttons[entry.key]
            button.setIcon(self._swatch(entry.rgb))
            button.setToolTip(f"{legend.unit}\nClick to change the color".strip())
        self.bar.set_entries(legend.entries if legend.ramp else ())
        self.bar.setToolTip(legend.unit)
        self.bar.setVisible(legend.ramp)
        self.setVisible(bool(legend.entries))

    def _rebuild(self, legend: Legend) -> None:
        old = self._scroll.takeWidget()
        if old is not None:
            old.hide()
            old.deleteLater()
        self.buttons = {}
        self._inside = inside = QWidget()
        grid = QGridLayout(inside)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setSpacing(0)
        if legend.ramp:
            for n, (entry, side) in enumerate(zip(legend.entries, _SIDES, strict=True)):
                grid.addWidget(self._button(entry), 0, n, side)
            grid.setColumnStretch(0, 1)
            grid.setColumnStretch(2, 1)
        else:
            for n, entry in enumerate(legend.entries):
                grid.addWidget(self._button(entry), n // COLUMNS, n % COLUMNS,
                               Qt.AlignmentFlag.AlignLeft)  # fmt: skip
            grid.setColumnStretch(COLUMNS - 1, 1)
        self._scroll.setWidget(inside)
        self._fit()

    def _fit(self) -> None:
        """As tall as the buttons are, up to TALLEST: only then do they scroll."""
        if self._inside is None:
            return
        height = self._inside.sizeHint().height()
        policy = Qt.ScrollBarPolicy
        self._scroll.setVerticalScrollBarPolicy(
            policy.ScrollBarAsNeeded if height > TALLEST else policy.ScrollBarAlwaysOff
        )
        self._scroll.setFixedHeight(min(height, TALLEST))

    def showEvent(self, event: QShowEvent) -> None:
        super().showEvent(event)
        self._fit()  # the style has its say on the buttons' size only now

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() in (QEvent.Type.StyleChange, QEvent.Type.FontChange):
            self._fit()

    def _button(self, entry: Entry) -> QToolButton:
        button = QToolButton()
        button.setAutoRaise(True)
        button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        button.setIconSize(QSize(SWATCH, SWATCH))
        button.setText(entry.title.replace("&", "&&"))
        button.clicked.connect(lambda _checked=False, key=entry.key: self.picked.emit(key))
        self.buttons[entry.key] = button
        return button

    def _swatch(self, rgb: RGB) -> QIcon:
        ratio = self.devicePixelRatioF()
        pixmap = QPixmap(round(SWATCH * ratio), round(SWATCH * ratio))
        pixmap.setDevicePixelRatio(ratio)
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        painter.setPen(QPen(self.palette().mid().color(), 1))
        painter.setBrush(QColor.fromRgbF(*rgb))
        painter.drawRect(QRectF(0.5, 0.5, SWATCH - 1, SWATCH - 1))
        painter.end()
        return QIcon(pixmap)


class _Bar(QWidget):
    """The gradient, edged so that its white shows on a white window."""

    def __init__(self) -> None:
        super().__init__()
        self._entries: tuple[Entry, ...] = ()
        self.setFixedHeight(BAR)

    def set_entries(self, entries: tuple[Entry, ...]) -> None:
        self._entries = entries
        self.update()

    def paintEvent(self, _event: QPaintEvent) -> None:
        if not self._entries:
            return
        gradient = QLinearGradient(0, 0, self.width(), 0)
        for n, entry in enumerate(self._entries):
            gradient.setColorAt(n / (len(self._entries) - 1), QColor.fromRgbF(*entry.rgb))
        painter = QPainter(self)
        painter.setPen(QPen(self.palette().mid().color(), 1))
        painter.setBrush(gradient)
        painter.drawRect(QRectF(0.5, 0.5, self.width() - 1, self.height() - 1))
