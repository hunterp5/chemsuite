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
"""The document's pharmacophores, beside the pocket they were worked out in.

Each hypothesis (:class:`~chemsuite.macromolecule.workspace.pharmacophores.Kept`, kept with the
document) is a row with its features under it: the type, the tolerance the sphere is drawn
with, the weight, and what the feature was made from. A row's check box shows or hides it in
the pocket — the whole hypothesis, or one feature of it — and selecting rows lights them up in
3D. The panel changes nothing itself: it is told who to ask (*show*, *show_feature*,
*remove*, *lit*), so it knows nothing of the table, the tools or the engine.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
)

from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.core.wording import plural
from chemsuite.macromolecule.workspace.pharmacophores import Kept
from chemsuite.pharmacophore.model import NAMES, Feature

#: the tool that reopens this panel with the document
TOOL_ID = "protein-pharmacophores"
HEADERS = ("Pharmacophore", "Type", "Tolerance Å", "Weight", "From")
#: a row holds (hypothesis id, feature index), the index :data:`WHOLE` on a hypothesis's own row
ROW = Qt.ItemDataRole.UserRole
#: the exclusion volumes, as the look module numbers them
EXCLUSIONS = -1
WHOLE = -2


class PharmacophorePanel(ToolPanel):
    """The hypotheses kept with the document, their features under them."""

    tool_id = TOOL_ID

    def __init__(
        self,
        kept: Sequence[Kept] = (),
        show: Callable[[str, bool], None] | None = None,
        show_feature: Callable[[str, int, bool], None] | None = None,
        remove: Callable[[str], None] | None = None,
        lit: Callable[[Sequence[tuple[str, int]]], None] | None = None,
    ) -> None:
        super().__init__()
        self.kept: tuple[Kept, ...] = ()
        self._show = show
        self._show_feature = show_feature
        self._remove = remove
        self._lit = lit
        self._filling = False
        self._ticking = False  # Qt is inside a ticked item: the rows already show the change
        self.rows = QTreeWidget()
        self.rows.setHeaderLabels(list(HEADERS))
        self.rows.setUniformRowHeights(True)
        self.rows.setAlternatingRowColors(True)
        self.rows.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        header = self.rows.header()
        header.setStretchLastSection(False)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for column in range(1, len(HEADERS)):
            header.setSectionResizeMode(column, QHeaderView.ResizeMode.ResizeToContents)
        self.rows.itemChanged.connect(self._ticked)
        self.rows.itemSelectionChanged.connect(self._selected)
        self.remove = QPushButton("Remove")
        self.remove.setToolTip("Forget the chosen pharmacophore (what it was built from stays).")
        self.remove.setEnabled(False)
        self.remove.clicked.connect(self.remove_chosen)
        footer = QHBoxLayout()
        footer.addStretch(1)
        footer.addWidget(self.remove)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addWidget(self.rows, 1)
        layout.addLayout(footer)
        self.fill(kept)

    # -- contents -----------------------------------------------------------------------------
    def fill(self, kept: Sequence[Kept]) -> None:
        """List *kept* (the document's pharmacophores, oldest first)."""
        if self._ticking:
            # the store answered a box of ours, which the rows already show: clearing them now
            # would delete the item Qt is still inside
            self.kept = tuple(kept)
            return
        chosen = set(self.chosen())
        self.kept = tuple(kept)
        self._filling = True
        self.rows.clear()
        for one in self.kept:
            counted = plural(len(one.hypothesis.features), "feature")
            where = one.hypothesis.source or one.protein
            parent = _row([one.name, "", "", "", f"{where} · {counted}"],
                          (one.id, WHOLE), one.visible)  # fmt: skip
            for index, feature in enumerate(one.hypothesis.features):
                parent.addChild(
                    _row(
                        [
                            feature.label or f"{NAMES.get(feature.kind, feature.kind)} {index + 1}",
                            _type(feature),
                            f"{feature.tolerance:.1f}",
                            f"{feature.weight:.2f}",
                            feature.origin,
                        ],
                        (one.id, index),
                        one.shows(index),
                    )
                )
            walls = len(one.hypothesis.exclusions)
            if walls:
                texts = [plural(walls, "exclusion volume"), "", "", "", "the receptor"]
                parent.addChild(_row(texts, (one.id, EXCLUSIONS), True, tick=False))
            self.rows.addTopLevelItem(parent)
            parent.setExpanded(len(self.kept) == 1)
        self._filling = False
        self._restore(chosen)
        self.titleChanged.emit(self.title())

    def title(self) -> str:
        if len(self.kept) == 1:
            return f"Pharmacophore: {self.kept[0].name}"
        return f"Pharmacophores · {len(self.kept)}"

    def chosen(self) -> list[tuple[str, int]]:
        """What is selected, as (hypothesis id, feature index) pairs."""
        found = []
        for item in self.rows.selectedItems():
            pair = item.data(0, ROW)
            if isinstance(pair, tuple):
                found.append(pair)
        return found

    def ids(self) -> list[str]:
        """The hypotheses the selection names, each once."""
        return list(dict.fromkeys(id for id, _ in self.chosen()))

    # -- the workbench ------------------------------------------------------------------------
    def _ticked(self, item: QTreeWidgetItem, column: int) -> None:
        if self._filling or column != 0:
            return
        pair = item.data(0, ROW)
        if not isinstance(pair, tuple):
            return
        id, index = pair
        on = item.checkState(0) == Qt.CheckState.Checked
        self._ticking = True
        try:
            if index == WHOLE and self._show is not None:
                self._show(id, on)
            elif index >= 0 and self._show_feature is not None:
                self._show_feature(id, index, on)
        finally:
            self._ticking = False

    def _selected(self) -> None:
        chosen = self.chosen()
        self.remove.setEnabled(bool(chosen) and self._remove is not None)
        if self._lit is not None:
            self._lit([(id, index) for id, index in chosen if index != WHOLE])

    def _restore(self, chosen: set[tuple[str, int]]) -> None:
        """Select again what was selected before the list was filled."""
        if not chosen:
            self._selected()
            return
        for item in self._every_row():
            pair = item.data(0, ROW)
            if isinstance(pair, tuple) and pair in chosen:
                item.setSelected(True)

    def _every_row(self) -> list[QTreeWidgetItem]:
        found = []
        for top in range(self.rows.topLevelItemCount()):
            parent = self.rows.topLevelItem(top)
            found.append(parent)
            found += [parent.child(k) for k in range(parent.childCount())]
        return found

    def remove_chosen(self) -> list[str]:
        """Ask for the chosen pharmacophores to be forgotten (the button)."""
        ids = self.ids()
        if self._remove is not None:
            for id in ids:
                self._remove(id)
        return ids

    def state(self) -> dict:
        return {}

    def close_panel(self) -> None:
        self._show = None
        self._show_feature = None
        self._remove = None
        self._lit = None


def _row(
    texts: Sequence[str], pair: tuple[str, int], on: bool, *, tick: bool = True
) -> QTreeWidgetItem:
    item = QTreeWidgetItem(list(texts))
    item.setData(0, ROW, pair)
    if tick:
        state = Qt.CheckState.Checked if on else Qt.CheckState.Unchecked
        item.setCheckState(0, state)
    return item


def _type(feature: Feature) -> str:
    """A feature's type in words, with a mark when it is directed or optional."""
    out = NAMES.get(feature.kind, feature.kind)
    if feature.direction is not None:
        out += " ▸"
    if feature.optional:
        out += " (optional)"
    return out
