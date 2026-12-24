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

"""The page, the list of structures and the current one, side by side, and going through them."""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QSplitter, QStackedWidget, QTabBar, QVBoxLayout, QWidget

from chemsuite.apps.extractor.compounds.join import Part, RowKey
from chemsuite.apps.extractor.compounds.links import Value
from chemsuite.apps.extractor.workspace.assembly import Assembly
from chemsuite.apps.extractor.workspace.document import Document
from chemsuite.apps.extractor.workspace.review import UNTOUCHED, Key, State

from .detail import DetailPane
from .joined_list import JoinedList
from .joined_pane import JoinedPane
from .page_pane import Draw, PagePane
from .structure_list import StructureList

STRUCTURES, JOINED = range(2)


class ReviewView(QSplitter):
    def __init__(self, document: Document, draw: Draw, say: Callable[[str], None]) -> None:
        super().__init__(Qt.Orientation.Horizontal)
        self.document = document
        self._say = say
        self.page = PagePane(draw)
        self.list = StructureList()
        self.detail = DetailPane()
        self.joined = JoinedList()
        self.joined_pane = JoinedPane()
        self._assembly: Assembly | None = None
        self._assembled: object = None  # the findings it is of
        self.tabs = QTabBar()
        self.tabs.setDrawBase(False)
        self.tabs.addTab("Structures")
        self.tabs.addTab("Joined")
        self.tabs.setTabToolTip(JOINED, "Whole compounds, from a scaffold and its table's groups")
        self._lists, self._panes = QStackedWidget(), QStackedWidget()
        for stack, parts in ((self._lists, (self.list, self.joined)),
                             (self._panes, (self.detail, self.joined_pane))):  # fmt: skip
            for part in parts:
                stack.addWidget(part)
        middle = QWidget()
        column = QVBoxLayout(middle)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(0)
        column.addWidget(self.tabs)
        column.addWidget(self._lists, 1)
        for part, share in ((self.page, 5), (middle, 4), (self._panes, 6)):
            self.addWidget(part)
            self.setStretchFactor(self.count() - 1, share)
        self.setChildrenCollapsible(False)
        self.setSizes([500, 380, 600])
        self.tabs.currentChanged.connect(self._turned)
        self.page.picked.connect(self.show_structure)
        self.joined.current_changed.connect(lambda _row: self._show_joined())
        self.joined.letter.connect(self._letter)
        self.joined_pane.accepted.connect(self.accept)
        self.joined_pane.rejected.connect(self.reject)
        self.joined_pane.cleared.connect(self.clear_review)
        self.joined_pane.opened.connect(self.show_structure)
        self.joined_pane.picked.connect(self._show_part)
        for signal in (self.joined_pane.corrected, self.joined_pane.data.corrected):
            signal.connect(document.correct)
        self.joined_pane.data.picked.connect(self._show_value)
        self.list.current_changed.connect(self._show_row)
        self.list.letter.connect(self._letter)
        self.detail.accepted.connect(self.accept)
        self.detail.rejected.connect(self.reject)
        self.detail.cleared.connect(self.clear_review)
        self.detail.redrawn.connect(self._redrawn)
        self.list.clicked.connect(self.page.come_back)
        self.detail.data.relabeled.connect(self._relabeled)
        self.detail.data.corrected.connect(document.correct)
        self.detail.data.picked.connect(self._show_value)
        self.detail.canvas.undo_asked.connect(self.undo)
        self.detail.canvas.redo_asked.connect(self.redo)

    def refresh(self) -> None:
        contents = self.document.contents
        self.page.show(contents)
        self.list.show(contents)
        self.detail.data.set_known(self.list.found.links.labels)
        if contents.findings is not self._assembled:
            self._assembled = contents.findings
            self._assembly = Assembly(contents, self.list.found.links)
        compounds = self._assembly.compounds(contents)
        self.joined.show(compounds, "" if contents.source is None else contents.source.kind)
        self.tabs.setVisible(bool(compounds))
        self.tabs.setTabText(JOINED, f"Joined ({sum(bool(c.joined.smiles) for c in compounds)})")
        if not compounds:
            self.tabs.setCurrentIndex(STRUCTURES)

    @property
    def is_joined(self) -> bool:
        """Whether the joined compounds are listed, not the structures."""
        return self.tabs.currentIndex() == JOINED

    def show_structure(self, row: int) -> None:
        """Show the structure at *row* among the structures."""
        self.tabs.setCurrentIndex(STRUCTURES)
        self.list.reveal(row)

    # -- what the menu and the keys do -----------------------------------------------------------

    def accept(self) -> None:
        if self.is_joined:
            self._accept_joined()
            return
        rows = self.list.selected()
        if len(rows) > 1:  # each is to be looked at
            self._say("Accept structures one at a time")
        elif rows and not self.detail.is_sound():
            self._say("What is drawn is not a molecule: correct it, or reject it")
        else:
            self._settle(rows, State.ACCEPTED)
        self._show_row(self.list.row)  # the button shows the state again, not the click

    def reject(self) -> None:
        if self.is_joined:
            self._settle_joined(State.REJECTED)
            return
        self._settle(self.list.selected(), State.REJECTED)

    def clear_review(self) -> None:
        if self.is_joined:
            chosen = [one.joined for one in self.joined.selected()]
            self.document.settle(chosen, State.UNREVIEWED)
            return
        found = self.list.found
        self.document.set_state([found.structure(r) for r in self.list.selected()],
                                State.UNREVIEWED)  # fmt: skip

    def edit(self) -> None:
        if self.is_joined:  # what there is to correct is its drawings
            one = self.joined.current
            drawn = () if one is None else one.waiting or one.joined.structures
            if not drawn:
                return
            self.show_structure(drawn[0])
        self.detail.canvas.setFocus()

    def go_next(self) -> None:
        (self.joined if self.is_joined else self.list).step(1)

    def go_back(self) -> None:
        (self.joined if self.is_joined else self.list).step(-1)

    def undo(self) -> None:
        if self.detail.canvas.previewing:  # a drag that is not let go yet
            self.detail.canvas.cancel_preview()
            return
        self._reveal(self.document.undo())

    def redo(self) -> None:
        self.detail.canvas.cancel_preview()
        self._reveal(self.document.redo())

    def _accept_joined(self) -> None:
        chosen = self.joined.selected()
        if len(chosen) > 1:
            self._say("Accept compounds one at a time")
        elif chosen and not chosen[0].joined.smiles:
            self._say(f"It is not joined: {chosen[0].joined.problem}")
        elif chosen and chosen[0].waiting:
            self._say("Accept its scaffold and its drawn parts first")
        else:
            self._settle_joined(State.ACCEPTED)
        self._show_joined()

    def _settle_joined(self, state: State) -> None:
        chosen = [one.joined for one in self.joined.selected()]
        if not chosen:
            return
        after = self.joined.next_open([one.key for one in chosen])
        self.document.settle(chosen, state)
        if after is not None:
            self.joined.reveal(after)
        self.joined.view.setFocus()

    def _settle(self, rows: list[int], state: State) -> None:
        """Give *rows* their state and go on to the next one to review."""
        if not rows:
            return
        after = self.list.next_open(rows)
        self.document.set_state([self.list.found.structure(row) for row in rows], state)
        if after is not None:
            self.list.go_to(after)
        self.list.view.setFocus()

    def _reveal(self, key: Key | RowKey | None) -> None:
        if isinstance(key, RowKey):
            self.tabs.setCurrentIndex(JOINED)
            self.joined.reveal(key)
            return
        row = None if key is None else self.list.found.row_of(key)
        if row is not None:
            self.show_structure(row)

    def _redrawn(self, drawing, label: str) -> None:
        if self.list.row >= 0:
            self.document.redraw(self.list.found.structure(self.list.row), drawing, label)

    def _relabeled(self, label: str | None) -> None:
        if self.list.row >= 0:
            self.document.relabel(self.list.found.structure(self.list.row), label)

    def _show_value(self, value: Value) -> None:
        if value.box is not None:
            self.page.point_at(value.place, value.box)

    def _show_part(self, part: Part | None) -> None:
        one = self.joined.current
        if one is None:
            return
        drawn = one.joined.scaffold if part is None else part.drawn
        if part is not None and part.cell.box is not None:
            self.page.point_at(part.key[0], part.cell.box)
        elif drawn is not None:
            self.page.come_back(drawn)

    def _turned(self, tab: int) -> None:
        self._lists.setCurrentIndex(tab)
        self._panes.setCurrentIndex(tab)
        if tab == JOINED:
            self._show_joined()
        else:
            self._show_row(self.list.row)

    def _show_joined(self) -> None:
        if not self.is_joined:
            return
        one, structures = self.joined.current, self.document.findings.structures
        self.joined_pane.show_compound(
            one, structures, lambda at: self.document.review_of(structures[at]).state
        )
        label = "" if one is None else one.joined.label
        self.joined_pane.data.show_compound(label, label, self.list.found.links.values(label),
                                            self.document.texts)  # fmt: skip
        if one is not None and one.joined.scaffold is not None:
            self.page.go_to(one.joined.scaffold)

    def _show_row(self, row: int) -> None:
        if self.is_joined:
            return
        found = self.list.found
        self.page.go_to(row)
        if row < 0:
            self.detail.show_structure(None, UNTOUCHED)
            self.detail.data.show_compound("", "", [], {})
        else:
            self.detail.show_structure(found.structure(row), found.review(row))
            label = found.label(row)
            self.detail.data.show_compound(label, found.links.name(row), found.links.values(label),
                                           self.document.texts)  # fmt: skip

    def _letter(self, letter: str) -> None:
        {"A": self.accept, "R": self.reject, "E": self.edit}[letter]()
