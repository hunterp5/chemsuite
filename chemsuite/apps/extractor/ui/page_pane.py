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

"""The article's pages, or the patent's drawings, with a box on each structure."""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Callable

import numpy as np
from PySide6.QtCore import QRectF, QSignalBlocker, Qt, Signal
from PySide6.QtGui import QColor, QImage, QPainter, QPalette, QPen, QPixmap
from PySide6.QtWidgets import (
    QGraphicsItem,
    QGraphicsScene,
    QGraphicsView,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.extractor.pages.source import PDF
from chemsuite.apps.extractor.pages.words import Box
from chemsuite.apps.extractor.workspace.review import UNTOUCHED, Contents, State, key_of

from .colors import state_color

#: pages kept drawn (25 MB each at 300 dpi)
KEPT = 6
MOST_ZOOM = 2.0
#: gives a place's picture and how many places there are: (place, then(picture, places))
Draw = Callable[[int, Callable[[np.ndarray, int], None]], None]


class _Page(QGraphicsItem):
    """The page's picture. Shrunk on the screen it is averaged, or its thin lines would drop out."""

    def __init__(self, picture: QPixmap) -> None:
        super().__init__()
        self._picture = picture
        self._shrunk: QPixmap | None = None

    def boundingRect(self) -> QRectF:
        return QRectF(self._picture.rect())

    def paint(self, painter: QPainter, _option, _widget=None) -> None:
        scale = painter.deviceTransform().m11()
        shown = self._picture
        if scale < 1:
            wide = max(1, round(self._picture.width() * scale))
            if self._shrunk is None or self._shrunk.width() != wide:
                self._shrunk = self._picture.scaledToWidth(
                    wide, Qt.TransformationMode.SmoothTransformation
                )
            shown = self._shrunk
        painter.drawPixmap(self.boundingRect(), shown, QRectF(shown.rect()))


class _Box(QGraphicsItem):
    def __init__(self, row: int, area: QRectF, state: State) -> None:
        super().__init__()
        self.row, self.area, self.state = row, area, state
        self.current = False
        self.setCursor(Qt.CursorShape.PointingHandCursor)

    def boundingRect(self) -> QRectF:
        return self.area.adjusted(-20, -20, 20, 20)

    def paint(self, painter: QPainter, _option, _widget=None) -> None:
        color = state_color(self.state)
        pen = QPen(color, 3 if self.current else 1.5)
        pen.setCosmetic(True)
        painter.setPen(pen)
        tint = QColor(color)
        tint.setAlpha(40 if self.current else 0)
        painter.setBrush(tint)
        painter.drawRect(self.area)


class _Mark(QGraphicsItem):
    """Where a value is printed."""

    def __init__(self, area: QRectF, color: QColor) -> None:
        super().__init__()
        self.area, self.color = area, color
        self.setZValue(2)

    def boundingRect(self) -> QRectF:
        return self.area.adjusted(-20, -20, 20, 20)

    def paint(self, painter: QPainter, _option, _widget=None) -> None:
        pen = QPen(self.color, 3)
        pen.setCosmetic(True)
        tint = QColor(self.color)
        tint.setAlpha(60)
        painter.setPen(pen)
        painter.setBrush(tint)
        painter.drawRect(self.area)


class _View(QGraphicsView):
    picked = Signal(int)

    def __init__(self) -> None:
        super().__init__()
        self.setScene(QGraphicsScene(self))
        self.setFrameShape(QGraphicsView.Shape.NoFrame)
        self.setBackgroundRole(QPalette.ColorRole.Window)  # around the white page
        self.viewport().setBackgroundRole(QPalette.ColorRole.Window)
        self.setDragMode(QGraphicsView.DragMode.ScrollHandDrag)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setRenderHints(
            QPainter.RenderHint.Antialiasing | QPainter.RenderHint.SmoothPixmapTransform
        )
        self.fitted = True  # until it is zoomed by hand

    def fit(self) -> None:
        """The whole width of the page."""
        self.fitted = True
        wide = self.scene().sceneRect().width()
        if wide:
            scale = (self.viewport().width() - 2) / wide
            self.resetTransform()
            self.scale(scale, scale)

    def zoom(self, by: float) -> None:
        now = self.transform().m11()
        wide = max(self.scene().sceneRect().width(), 1)
        least = min(self.viewport().width() / wide / 2, MOST_ZOOM)
        wanted = min(max(now * by, least), MOST_ZOOM)
        self.fitted = False
        self.scale(wanted / now, wanted / now)

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        if self.fitted:
            self.fit()

    def wheelEvent(self, event) -> None:
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            self.zoom(1.0015 ** event.angleDelta().y())
            event.accept()
            return
        super().wheelEvent(event)

    def mousePressEvent(self, event) -> None:
        for item in self.items(event.position().toPoint()):
            if isinstance(item, _Box):
                self.picked.emit(item.row)
                event.accept()
                return
        super().mousePressEvent(event)

    def mouseDoubleClickEvent(self, _event) -> None:
        self.fit()


class PagePane(QWidget):
    #: a structure's box was clicked (its row in the document)
    picked = Signal(int)

    def __init__(self, draw: Draw) -> None:
        super().__init__()
        self._draw = draw
        self._contents = Contents()
        self._kept: OrderedDict[int, QPixmap] = OrderedDict()
        self._row = -1
        self._marked: tuple[int, Box] | None = None  # a value: its page and where it is there
        self.place = 0
        self.places = 0
        self.view = _View()
        self.view.setToolTip("Ctrl+scroll zooms; double-click fits the width")
        self.view.picked.connect(self.picked)
        self.back = QPushButton("‹")
        self.forward = QPushButton("›")
        for button, by, tip in ((self.back, -1, "Previous page"), (self.forward, 1, "Next page")):
            button.setFixedWidth(32)
            button.setToolTip(tip)
            button.clicked.connect(lambda _=False, by=by: self.turn_to(self.place + by))
        self.kind = QLabel("Page")
        self.number = QSpinBox()
        self.number.setKeyboardTracking(False)
        self.number.valueChanged.connect(lambda number: self.turn_to(number - 1))
        self.count = QLabel()
        bar = QHBoxLayout()
        bar.setContentsMargins(8, 8, 8, 4)
        bar.addWidget(self.back)
        bar.addStretch()
        for widget in (self.kind, self.number, self.count):
            bar.addWidget(widget)
        bar.addStretch()
        bar.addWidget(self.forward)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addLayout(bar)
        layout.addWidget(self.view, 1)

    def show(self, contents: Contents) -> None:
        source, self._contents = self._contents.source, contents
        if contents.source is source:
            self._put_boxes()
            return
        self._kept.clear()
        self.view.scene().clear()
        self.view.fitted = True
        self.place = self.places = 0
        self._row = -1
        self._marked = None
        self.kind.setText(
            "Page" if contents.source is None or contents.source.kind == PDF else "Drawing"
        )
        self._bar()

    def go_to(self, row: int) -> None:
        """Show the structure at *row* where it stands."""
        if row == self._row:
            return
        self._row, self._marked = row, None
        if row < 0:
            self._put_boxes()
            return
        self._show_place(self._contents.findings.structures[row].place)

    def come_back(self, row: int) -> None:
        """Show the structure again after a value or another page was looked at."""
        self._row = -1
        self.go_to(row)

    def point_at(self, place: int, box: Box) -> None:
        self._marked = (place, box)
        self._show_place(place)

    def turn_to(self, place: int) -> None:
        if 0 <= place < self.places and place != self.place:
            self._show_place(place)

    def _show_place(self, place: int) -> None:
        if place != self.place or not self.view.scene().items():
            self.place = place
            self.view.scene().clear()
            if place in self._kept:
                self._put_page()
            elif self._contents.source is not None:
                self._draw(place, lambda picture, places: self._drawn(place, picture, places))
        self._bar()
        self._put_boxes()

    def _drawn(self, place: int, picture: np.ndarray, places: int) -> None:
        self.places = places
        high, wide = picture.shape[:2]
        image = QImage(picture.tobytes(), wide, high, 3 * wide, QImage.Format.Format_RGB888)
        self._kept[place] = QPixmap.fromImage(image)
        while len(self._kept) > KEPT:
            self._kept.popitem(last=False)
        if place == self.place:
            self._put_page()
            self._put_boxes()
        self._bar()

    def _put_page(self) -> None:
        scene = self.view.scene()
        scene.clear()
        page = _Page(self._kept[self.place])
        self._kept.move_to_end(self.place)
        scene.addItem(page)
        scene.setSceneRect(page.boundingRect())
        if self.view.fitted:
            self.view.fit()

    def _put_boxes(self) -> None:
        scene = self.view.scene()
        for item in scene.items():
            if isinstance(item, _Box | _Mark):
                scene.removeItem(item)
        if not scene.items():
            return  # its page is still being drawn
        for row, one in enumerate(self._contents.findings.structures):
            if one.place != self.place:
                continue
            top, left, low, right = one.box
            state = self._contents.reviews.get(key_of(one), UNTOUCHED).state
            box = _Box(row, QRectF(left, top, right - left, low - top).adjusted(-8, -8, 8, 8),
                       state)  # fmt: skip
            scene.addItem(box)
            if row == self._row:
                box.current = True
                box.setZValue(1)
                if self._marked is None:
                    self.view.ensureVisible(box, 30, 30)
        if self._marked is not None and self._marked[0] == self.place:
            top, left, low, right = self._marked[1]
            mark = _Mark(QRectF(left, top, right - left, low - top).adjusted(-10, -10, 10, 10),
                         self.palette().color(QPalette.ColorRole.Highlight))  # fmt: skip
            scene.addItem(mark)
            self.view.ensureVisible(mark, 60, 60)

    def _bar(self) -> None:
        with QSignalBlocker(self.number):
            self.number.setRange(1, max(self.places, self.place + 1))
            self.number.setValue(self.place + 1)
        self.count.setText(f"of {self.places}" if self.places else "")
        self.back.setEnabled(self.place > 0)
        self.forward.setEnabled(self.place + 1 < self.places)
