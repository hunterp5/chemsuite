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


"""The compounds put together from scaffolds and tables: each as a drawing of the whole."""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import (
    QAbstractListModel,
    QItemSelectionModel,
    QModelIndex,
    QSize,
    QSortFilterProxyModel,
    Qt,
    Signal,
)
from PySide6.QtGui import QIcon, QPixmap
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QVBoxLayout, QWidget
from rdkit import Chem

from chemsuite.apps.extractor.compounds.join import RowKey
from chemsuite.apps.extractor.pages.source import PDF
from chemsuite.apps.extractor.workspace.assembly import Compound
from chemsuite.apps.extractor.workspace.review import State
from chemsuite.chem import depict

from .structure_list import (
    ACCEPTED,
    ALL,
    PICTURE,
    REJECTED,
    UNREVIEWED,
    CardView,
    badged,
    card,
    make_room,
)

#: the drawing on a card, in pixels
DRAWN = QSize(284, 168)
FLAGGED, APART = "Flagged", "Not Joined"
_STATES = {UNREVIEWED: State.UNREVIEWED, ACCEPTED: State.ACCEPTED, REJECTED: State.REJECTED}


def picture_of(smiles: str, size: QSize, scale: float) -> bytes:
    """A PNG of the structure; b"" for none."""
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return b"" if mol is None else depict.render_png(mol, size.width(), size.height(), scale=scale)


class JoinedModel(QAbstractListModel):
    def __init__(self) -> None:
        super().__init__()
        self.compounds: list[Compound] = []
        self._place = "Page"
        self._cards: dict[str, QPixmap] = {}

    def show(self, compounds: list[Compound], kind: str) -> None:
        """*kind* is the document's: a page or a table is where a compound is from."""
        self._place = "Page" if kind == PDF else "Table"
        if [one.joined.key for one in compounds] != [one.joined.key for one in self.compounds]:
            self.beginResetModel()
            self.compounds = compounds
            self.endResetModel()
            return
        before, self.compounds = self.compounds, compounds
        for row, (old, new) in enumerate(zip(before, compounds, strict=True)):
            if old != new:
                index = self.index(row)
                self.dataChanged.emit(index, index)

    def row_of(self, key: object) -> int | None:
        rows = (i for i, one in enumerate(self.compounds) if one.joined.key == key)
        return next(rows, None)

    def rowCount(self, parent: QModelIndex | None = None) -> int:
        inside = parent is not None and parent.isValid()
        return 0 if inside else len(self.compounds)

    def data(self, index: QModelIndex, role: int = Qt.ItemDataRole.DisplayRole) -> object:
        if not index.isValid():
            return None
        one = self.compounds[index.row()]
        if role in (Qt.ItemDataRole.DisplayRole, Qt.ItemDataRole.ToolTipRole):
            return self._text(one)
        if role == Qt.ItemDataRole.SizeHintRole:
            return QSize(PICTURE.width(), PICTURE.height() + 8)
        if role == Qt.ItemDataRole.DecorationRole:
            return QIcon(self._card(one))
        return None

    def _text(self, one: Compound) -> str:
        lines = [f"{one.joined.label} · {self._place} {one.joined.key.place + 1}"]
        if one.state is not State.UNREVIEWED:
            lines[0] += f" · {one.state.value.capitalize()}"
        if one.notes and one.state is State.UNREVIEWED:
            lines.append("⚠ " + ", ".join(one.notes))
        if one.joined.smiles:
            lines.append(one.joined.smiles)
        return "\n".join(lines)

    def _card(self, one: Compound) -> QPixmap:
        smiles = one.joined.smiles
        if smiles not in self._cards:
            make_room(self._cards)
            self._cards[smiles] = card(picture_of(smiles, DRAWN, 1.0), 2 * PICTURE)
        return badged(self._cards[smiles], one.state)


class _Shown(QSortFilterProxyModel):
    def __init__(self, model: JoinedModel) -> None:
        super().__init__()
        self.found = model
        self.only = ALL
        self.setSourceModel(model)

    def filterAcceptsRow(self, row: int, _parent: QModelIndex) -> bool:
        one = self.found.compounds[row]
        if self.only == ALL:
            return True
        if self.only == APART:
            return not one.joined.smiles
        if self.only == FLAGGED:
            return one.state is State.UNREVIEWED and bool(one.joined.smiles and one.notes)
        return one.state is _STATES[self.only]


class JoinedList(QWidget):
    #: another compound is the current one (its row, -1 for none)
    current_changed = Signal(int)
    letter = Signal(str)

    def __init__(self) -> None:
        super().__init__()
        self.found = JoinedModel()
        self.shown = _Shown(self.found)
        self.only = QComboBox()
        self.only.addItems([ALL, UNREVIEWED, FLAGGED, APART, ACCEPTED, REJECTED])
        self.only.setToolTip("Which compounds to list")
        self.view = CardView()
        self.view.setModel(self.shown)
        self.view.pressed_key.connect(self.letter)
        self.view.selectionModel().currentChanged.connect(lambda *_: self._tell())
        self.only.currentTextChanged.connect(self._show_only)
        layout = QVBoxLayout(self)
        top = QHBoxLayout()
        top.setContentsMargins(8, 8, 8, 4)
        top.addWidget(self.only)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addLayout(top)
        layout.addWidget(self.view, 1)

    @property
    def row(self) -> int:
        return self.shown.mapToSource(self.view.currentIndex()).row()

    @property
    def current(self) -> Compound | None:
        return self.found.compounds[self.row] if self.row >= 0 else None

    def show(self, compounds: list[Compound], kind: str) -> None:
        key = self.current.joined.key if self.current else None
        self.found.show(compounds, kind)
        if self.row < 0 and self.shown.rowCount():
            row = None if key is None else self.found.row_of(key)
            if row is None or not self.go_to(row):
                self.view.setCurrentIndex(self.shown.index(0, 0))
        self._tell()

    def selected(self) -> list[Compound]:
        rows = sorted(self.shown.mapToSource(i).row() for i in self.view.selectedIndexes())
        rows = rows or ([self.row] if self.row >= 0 else [])
        return [self.found.compounds[row] for row in rows]

    def go_to(self, row: int) -> bool:
        index = self.shown.mapFromSource(self.found.index(row))
        if not index.isValid():
            return False
        self.view.selectionModel().setCurrentIndex(
            index, QItemSelectionModel.SelectionFlag.ClearAndSelect
        )
        self.view.scrollTo(index)
        return True

    def reveal(self, key: RowKey) -> None:
        row = self.found.row_of(key)
        if row is not None and not self.go_to(row):
            self.only.setCurrentText(ALL)
            self.go_to(row)

    def step(self, by: int) -> None:
        at = self.view.currentIndex().row() + by
        if 0 <= at < self.shown.rowCount():
            self.go_to(self.shown.mapToSource(self.shown.index(at, 0)).row())

    def next_open(self, but: Sequence[RowKey]) -> RowKey | None:
        """The next one to review down the list and round to its top, not one of *but*."""
        count, here = self.shown.rowCount(), max(self.view.currentIndex().row(), 0)
        for step in range(count):
            row = self.shown.mapToSource(self.shown.index((here + step) % count, 0)).row()
            one = self.found.compounds[row]
            if one.joined.key not in but and one.joined.smiles and one.state is State.UNREVIEWED:
                return one.joined.key
        return None

    def _show_only(self, which: str) -> None:
        was = self.row
        self.shown.only = which
        self.shown.invalidate()
        if (was < 0 or not self.go_to(was)) and self.shown.rowCount():
            self.view.setCurrentIndex(self.shown.index(0, 0))
        self._tell()

    def _tell(self) -> None:
        self.current_changed.emit(self.row)
