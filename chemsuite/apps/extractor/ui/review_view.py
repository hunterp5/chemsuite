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
from PySide6.QtWidgets import QSplitter

from chemsuite.apps.extractor.compounds.links import Value
from chemsuite.apps.extractor.workspace.document import Document
from chemsuite.apps.extractor.workspace.review import UNTOUCHED, Key, State

from .detail import DetailPane
from .page_pane import Draw, PagePane
from .structure_list import StructureList


class ReviewView(QSplitter):
    def __init__(self, document: Document, draw: Draw, say: Callable[[str], None]) -> None:
        super().__init__(Qt.Orientation.Horizontal)
        self.document = document
        self._say = say
        self.page = PagePane(draw)
        self.list = StructureList()
        self.detail = DetailPane()
        for part, share in ((self.page, 5), (self.list, 4), (self.detail, 6)):
            self.addWidget(part)
            self.setStretchFactor(self.count() - 1, share)
        self.setChildrenCollapsible(False)
        self.setSizes([500, 380, 600])
        self.page.picked.connect(self.list.reveal)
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

    # -- what the menu and the keys do -----------------------------------------------------------

    def accept(self) -> None:
        rows = self.list.selected()
        if len(rows) > 1:  # each is to be looked at
            self._say("Accept structures one at a time")
        elif rows and not self.detail.is_sound():
            self._say("What is drawn is not a molecule: correct it, or reject it")
        else:
            self._settle(rows, State.ACCEPTED)
        self._show_row(self.list.row)  # the button shows the state again, not the click

    def reject(self) -> None:
        self._settle(self.list.selected(), State.REJECTED)

    def clear_review(self) -> None:
        found = self.list.found
        self.document.set_state([found.structure(r) for r in self.list.selected()],
                                State.UNREVIEWED)  # fmt: skip

    def edit(self) -> None:
        self.detail.canvas.setFocus()

    def go_next(self) -> None:
        self.list.step(1)

    def go_back(self) -> None:
        self.list.step(-1)

    def undo(self) -> None:
        if self.detail.canvas.previewing:  # a drag that is not let go yet
            self.detail.canvas.cancel_preview()
            return
        self._reveal(self.document.undo())

    def redo(self) -> None:
        self.detail.canvas.cancel_preview()
        self._reveal(self.document.redo())

    def _settle(self, rows: list[int], state: State) -> None:
        """Give *rows* their state and go on to the next one to review."""
        if not rows:
            return
        after = self.list.next_open(rows)
        self.document.set_state([self.list.found.structure(row) for row in rows], state)
        if after is not None:
            self.list.go_to(after)
        self.list.view.setFocus()

    def _reveal(self, key: Key | None) -> None:
        row = None if key is None else self.list.found.row_of(key)
        if row is not None:
            self.list.reveal(row)

    def _redrawn(self, drawing, label: str) -> None:
        if self.list.row >= 0:
            self.document.redraw(self.list.found.structure(self.list.row), drawing, label)

    def _relabeled(self, label: str | None) -> None:
        if self.list.row >= 0:
            self.document.relabel(self.list.found.structure(self.list.row), label)

    def _show_value(self, value: Value) -> None:
        if value.box is not None:
            self.page.point_at(value.place, value.box)

    def _show_row(self, row: int) -> None:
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
