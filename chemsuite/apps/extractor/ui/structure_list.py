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

"""The structures found: each drawing as it was cut out, what it is, and why to look at it."""

from __future__ import annotations

from PySide6.QtCore import (
    QAbstractListModel,
    QItemSelectionModel,
    QModelIndex,
    QSize,
    QSortFilterProxyModel,
    Qt,
    Signal,
)
from PySide6.QtGui import QColor, QIcon, QPainter, QPen, QPixmap
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QListView, QVBoxLayout, QWidget

from chemsuite.apps.extractor.compounds.links import Links
from chemsuite.apps.extractor.pages.source import PDF
from chemsuite.apps.extractor.recognize.found import Structure
from chemsuite.apps.extractor.workspace.review import (
    UNTOUCHED,
    WORST_FIRST,
    Contents,
    Flag,
    Review,
    State,
    drawing_of,
    flags_of,
    key_of,
    smiles_of,
)

from .colors import state_color

PICTURE = QSize(150, 92)
#: pictures and SMILES kept; the rest are made again when they are scrolled to
KEPT = 400

ALL, UNREVIEWED, FLAGGED, ACCEPTED, REJECTED = (
    "All",
    "Unreviewed",
    "Flagged",
    "Accepted",
    "Rejected",
)
UNNAMED = "No Compound"
_STATES = {UNREVIEWED: State.UNREVIEWED, ACCEPTED: State.ACCEPTED, REJECTED: State.REJECTED}
IN_ORDER, WORST = "Document Order", "Worst First"


class StructureModel(QAbstractListModel):
    def __init__(self) -> None:
        super().__init__()
        self.contents = Contents()
        self.links = Links(self.contents.findings)
        self._flags: dict[int, tuple[Flag, ...]] = {}
        self._cards: dict[int, QPixmap] = {}
        self._smiles: dict[int, str] = {}

    def show(self, contents: Contents) -> None:
        before = self.contents
        if contents.findings is not before.findings:
            self.beginResetModel()
            self.contents = contents
            self.links = Links(contents.findings)
            for kept in (self._flags, self._cards, self._smiles):
                kept.clear()
            self.endResetModel()
            return
        self.contents = contents
        if contents.reviews is before.reviews:
            return
        for row, one in enumerate(contents.findings.structures):
            key = key_of(one)
            if contents.reviews.get(key, UNTOUCHED) != before.reviews.get(key, UNTOUCHED):
                self._flags.pop(row, None)
                self._smiles.pop(row, None)
                index = self.index(row)
                self.dataChanged.emit(index, index)

    def structure(self, row: int) -> Structure:
        return self.contents.findings.structures[row]

    def review(self, row: int) -> Review:
        return self.contents.reviews.get(key_of(self.structure(row)), UNTOUCHED)

    def label(self, row: int) -> str:
        """Which compound it is: as a person said, or else as the document seems to."""
        said = self.review(row).label
        return self.links.name(row) if said is None else said

    def raised(self, row: int) -> tuple[Flag, ...]:
        if row not in self._flags:
            self._flags[row] = flags_of(self.structure(row), self.review(row))
        return self._flags[row]

    def row_of(self, key: object) -> int | None:
        rows = (i for i, one in enumerate(self.contents.findings.structures) if key_of(one) == key)
        return next(rows, None)

    def rowCount(self, parent: QModelIndex | None = None) -> int:
        inside = parent is not None and parent.isValid()
        return 0 if inside else len(self.contents.findings.structures)

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> object:
        if not index.isValid():
            return None
        row = index.row()
        if role in (Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.ToolTipRole):
            return self._text(row)
        if role == Qt.ItemDataRole.SizeHintRole:  # as wide as the list, whatever the text
            return QSize(PICTURE.width(), PICTURE.height() + 8)
        if role == Qt.ItemDataRole.DecorationRole:
            return QIcon(self._card(row))
        return None

    def _text(self, row: int) -> str:
        one, review = self.structure(row), self.review(row)
        source = self.contents.source
        page = "Page" if source is None or source.kind == PDF else "Drawing"
        called = self.label(row) or self.links.part(row)
        lines = [f"{called} · {page} {one.place + 1}" if called else f"{page} {one.place + 1}"]
        if review.state is not State.UNREVIEWED:
            lines[0] += f" · {review.state.value.capitalize()}"
        elif flags := self.raised(row):
            lines.append("⚠ " + ", ".join(flag.value for flag in flags))
        if one.reading is None and review.drawing is None:
            lines.append("Not read yet")
        else:
            lines.append(self._smiles_at(row, one, review) or "No structure")
        return "\n".join(lines)

    def _smiles_at(self, row: int, one: Structure, review: Review) -> str:
        if row not in self._smiles:
            make_room(self._smiles)
            self._smiles[row] = smiles_of(drawing_of(one, review))
        return self._smiles[row]

    def _card(self, row: int) -> QPixmap:
        if row not in self._cards:
            make_room(self._cards)
            self._cards[row] = card(self.structure(row).picture, 2 * PICTURE)
        return badged(self._cards[row], self.review(row).state)


def make_room(kept: dict) -> None:
    if len(kept) >= KEPT:
        kept.clear()


def badged(plain: QPixmap, state: State) -> QPixmap:
    """The card *plain* with what a person made of it."""
    if state is State.UNREVIEWED:
        return plain
    marked = QPixmap(plain)
    painter = QPainter(marked)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    if state is State.REJECTED:
        painter.fillRect(marked.rect(), QColor(255, 255, 255, 170))
    _badge(painter, state, marked.width())
    painter.end()
    return marked


def _badge(painter: QPainter, state: State, wide: int) -> None:
    """A tick or a cross in the card's corner."""
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(state_color(state))
    painter.drawEllipse(wide - 42, 8, 34, 34)
    painter.setPen(QPen(Qt.GlobalColor.white, 4, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
    if state is State.ACCEPTED:
        painter.drawLine(wide - 33, 26, wide - 27, 32)
        painter.drawLine(wide - 27, 32, wide - 17, 19)
    else:
        painter.drawLine(wide - 31, 19, wide - 19, 31)
        painter.drawLine(wide - 31, 31, wide - 19, 19)


def card(data: bytes, size: QSize) -> QPixmap:
    """The drawing in the middle of a white card, on the paper's color in the dark theme too."""
    made = QPixmap(size)
    made.fill(Qt.GlobalColor.white)
    picture = QPixmap()
    picture.loadFromData(data, "PNG")
    room = size - QSize(16, 16)
    if picture.width() > room.width() or picture.height() > room.height():
        picture = picture.scaled(room, Qt.AspectRatioMode.KeepAspectRatio,
                                 Qt.TransformationMode.SmoothTransformation)  # fmt: skip
    painter = QPainter(made)
    painter.drawPixmap((made.width() - picture.width()) // 2,
                       (made.height() - picture.height()) // 2, picture)  # fmt: skip
    painter.end()
    return made


class _Shown(QSortFilterProxyModel):
    """The structures asked for, in the order asked for."""

    def __init__(self, model: StructureModel) -> None:
        super().__init__()
        self.found = model
        self.only, self.order = ALL, IN_ORDER
        self.setSourceModel(model)
        self.sort(0)

    def filterAcceptsRow(self, row: int, _parent: QModelIndex) -> bool:
        if self.only == ALL:
            return True
        state = self.found.review(row).state
        if self.only == UNNAMED:
            named = self.found.label(row) or self.found.links.part(row)
            return state is not State.REJECTED and not named
        if self.only == FLAGGED:
            return state is State.UNREVIEWED and bool(self.found.raised(row))
        return state is _STATES[self.only]

    def lessThan(self, left: QModelIndex, right: QModelIndex) -> bool:
        return self._rank(left.row()) < self._rank(right.row())

    def _rank(self, row: int) -> tuple[int, int]:
        if self.order == IN_ORDER:
            return 0, row
        flags = self.found.raised(row)
        return (WORST_FIRST[flags[0]] if flags else len(WORST_FIRST)), row


class CardView(QListView):
    """A list of cards; A, R and E act on what is selected in it."""

    pressed_key = Signal(str)

    def __init__(self) -> None:
        super().__init__()
        self.setSelectionMode(QListView.SelectionMode.ExtendedSelection)
        self.setIconSize(PICTURE)
        self.setSpacing(2)
        self.setUniformItemSizes(True)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollMode(QListView.ScrollMode.ScrollPerPixel)
        self.setFrameShape(QListView.Shape.NoFrame)

    def keyPressEvent(self, event) -> None:
        letter = event.text().upper()
        if letter in ("A", "R", "E") and event.modifiers() == Qt.KeyboardModifier.NoModifier:
            self.pressed_key.emit(letter)
            return
        super().keyPressEvent(event)


class StructureList(QWidget):
    #: another structure is the current one (its row in the document, -1 for none)
    current_changed = Signal(int)
    letter = Signal(str)
    clicked = Signal(int)

    def __init__(self) -> None:
        super().__init__()
        self.found = StructureModel()
        self.shown = _Shown(self.found)
        self.only = QComboBox()
        self.only.addItems([ALL, UNREVIEWED, FLAGGED, UNNAMED, ACCEPTED, REJECTED])
        self.only.setToolTip("Which structures to list")
        self.order = QComboBox()
        self.order.addItems([IN_ORDER, WORST])
        self.order.setToolTip("Worst First puts the structures most in need of a look on top")
        self.view = CardView()
        self.view.setModel(self.shown)
        self.view.pressed_key.connect(self.letter)
        self.view.clicked.connect(lambda _index: self.clicked.emit(self.row))
        self.view.selectionModel().currentChanged.connect(lambda *_: self._tell())
        self.only.currentTextChanged.connect(self._show_only)
        self.order.currentTextChanged.connect(self._put_in_order)
        top = QHBoxLayout()
        top.setContentsMargins(8, 8, 8, 4)
        top.addWidget(self.only, 1)
        top.addWidget(self.order, 1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addLayout(top)
        layout.addWidget(self.view, 1)

    @property
    def row(self) -> int:
        """The current structure's row in the document, -1 for none."""
        return self.shown.mapToSource(self.view.currentIndex()).row()

    def show(self, contents: Contents) -> None:
        was = self.row
        key = key_of(self.found.structure(was)) if was >= 0 else None
        self.found.show(contents)
        if self.row < 0 and self.shown.rowCount():
            row = self.found.row_of(key) if key is not None else None
            if row is None or not self.go_to(row):
                self.view.setCurrentIndex(self.shown.index(0, 0))
        self._tell()

    def selected(self) -> list[int]:
        """The rows selected, in the document's order; the current one when none is."""
        rows = sorted(self.shown.mapToSource(i).row() for i in self.view.selectedIndexes())
        return rows or ([self.row] if self.row >= 0 else [])

    def go_to(self, row: int) -> bool:
        """Make *row* the current one; False when it is not listed."""
        index = self.shown.mapFromSource(self.found.index(row))
        if not index.isValid():
            return False
        self.view.selectionModel().setCurrentIndex(
            index, QItemSelectionModel.SelectionFlag.ClearAndSelect
        )
        self.view.scrollTo(index)
        return True

    def reveal(self, row: int) -> None:
        """The same, listing all of them if it is not among those listed."""
        if not self.go_to(row):
            self.only.setCurrentText(ALL)
            self.go_to(row)

    def step(self, by: int) -> None:
        at = self.view.currentIndex().row() + by
        if 0 <= at < self.shown.rowCount():
            self.go_to(self.shown.mapToSource(self.shown.index(at, 0)).row())

    def next_open(self, but: list[int]) -> int | None:
        """The next unreviewed one down the list and round to its top, not one of *but*."""
        count, here = self.shown.rowCount(), max(self.view.currentIndex().row(), 0)
        for step in range(count):
            row = self.shown.mapToSource(self.shown.index((here + step) % count, 0)).row()
            if row not in but and self.found.review(row).state is State.UNREVIEWED:
                return row
        return None

    def _show_only(self, which: str) -> None:
        self.shown.only = which
        self._list_again()

    def _put_in_order(self, order: str) -> None:
        self.shown.order = order
        self._list_again()

    def _list_again(self) -> None:
        was = self.row
        self.shown.invalidate()
        if (was < 0 or not self.go_to(was)) and self.shown.rowCount():
            self.view.setCurrentIndex(self.shown.index(0, 0))
        self._tell()

    def _tell(self) -> None:
        self.current_changed.emit(self.row)
