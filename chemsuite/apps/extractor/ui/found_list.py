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

"""The structures found so far: each drawing as it was cut out, and what it was read as."""

from __future__ import annotations

from PySide6.QtCore import QAbstractListModel, QModelIndex, QSize, Qt
from PySide6.QtGui import QIcon, QPainter, QPixmap
from PySide6.QtWidgets import QListView

from chemsuite.apps.extractor.pages.source import PDF
from chemsuite.apps.extractor.recognize.found import Findings, Structure

PICTURE = QSize(240, 130)
#: pictures kept drawn; the rest are drawn again when they are scrolled to
KEPT = 400


class FoundModel(QAbstractListModel):
    def __init__(self) -> None:
        super().__init__()
        self._found = Findings()
        self._place = "Page"
        self._icons: dict[int, QIcon] = {}

    def show(self, found: Findings, kind: str) -> None:
        if found is self._found:
            return
        self.beginResetModel()
        self._found = found
        self._place = "Page" if kind == PDF else "Drawing"
        self._icons.clear()
        self.endResetModel()

    def rowCount(self, parent: QModelIndex | None = None) -> int:
        return 0 if parent is not None and parent.isValid() else len(self._found.structures)

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> object:
        if not index.isValid():
            return None
        one = self._found.structures[index.row()]
        if role == Qt.ItemDataRole.DisplayRole:
            return self._text(one)
        if role == Qt.ItemDataRole.ToolTipRole:  # the list cuts long SMILES short
            return self._text(one)
        if role == Qt.ItemDataRole.SizeHintRole:  # as wide as the list, whatever the text
            return QSize(PICTURE.width(), PICTURE.height() + 8)
        if role == Qt.ItemDataRole.DecorationRole:
            return self._icon(index.row(), one)
        return None

    def _text(self, one: Structure) -> str:
        lines = [f"{self._place} {one.place + 1}"]
        if one.reading is None:
            lines.append("Not read yet")
        else:
            lines.append(one.reading.smiles or "Could not be read")
        if one.filed:
            lines.append(f"Patent’s file: {one.filed}")
        return "\n".join(lines)

    def _icon(self, row: int, one: Structure) -> QIcon:
        if row not in self._icons:
            if len(self._icons) >= KEPT:
                self._icons.clear()
            self._icons[row] = QIcon(_card(one.picture))
        return self._icons[row]


def _card(data: bytes) -> QPixmap:
    """The drawing in the middle of a white card, all of them one size (twice what is shown, for
    sharp screens)."""
    card = QPixmap(2 * PICTURE)
    card.fill(Qt.GlobalColor.white)  # the paper it was drawn on, in the dark theme too
    picture = QPixmap()
    picture.loadFromData(data, "PNG")
    room = 2 * PICTURE - QSize(16, 16)
    if picture.width() > room.width() or picture.height() > room.height():
        picture = picture.scaled(room, Qt.AspectRatioMode.KeepAspectRatio,
                                 Qt.TransformationMode.SmoothTransformation)  # fmt: skip
    painter = QPainter(card)
    painter.drawPixmap((card.width() - picture.width()) // 2,
                       (card.height() - picture.height()) // 2, picture)  # fmt: skip
    painter.end()
    return card


class FoundList(QListView):
    def __init__(self) -> None:
        super().__init__()
        self.found = FoundModel()
        self.setModel(self.found)
        self.setIconSize(PICTURE)
        self.setSpacing(4)
        self.setUniformItemSizes(True)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollMode(QListView.ScrollMode.ScrollPerPixel)
        self.setFrameShape(QListView.Shape.NoFrame)
