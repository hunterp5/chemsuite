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
"""The Family Regions pane: each chain's family domains and their regions (FAMILY_PLAN, F2).

The regions are the document's (:class:`~chemsuite.macromolecule.workspace.regions.
FamilyRegions`), so the pane redraws whenever they change. A region's box shows its color on the
protein; the boxes are read back from the colors whenever the look changes, so coloring by a
scheme over a region unticks it. Clicking a region selects its residues, double-clicking frames
them. The pane knows nothing of the session or the tools: it is handed what to call.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QIcon, QPixmap
from PySide6.QtWidgets import (
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
)

from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.macromolecule.workspace.regions import FamilyRegions, KeptRegion, Record

#: the tool that reopens this panel with the document
TOOL_ID = "protein-regions"
HEADERS = ("Region", "Residues", "Note")
#: a region row's place, held in its first cell under this role
PLACE = Qt.ItemDataRole.UserRole
WARNING = "⚠ "
SWATCH = 12


@dataclass(frozen=True)
class Place:
    """One region of one domain of one record."""

    record: Record
    domain: int
    region: KeptRegion


@dataclass(frozen=True)
class Calls:
    """What the pane asks of the viewer."""

    search: Callable[[], None]
    select: Callable[[Place], None]
    frame: Callable[[Place], None]
    toggle: Callable[[Place, bool], None]
    showing: Callable[[Place], bool]
    stale: Callable[[Record], bool]
    residues: Callable[[Place], str]  # the region's residues as runs, ``G50–G55``
    #: connects a callback to the look changing; returns what disconnects it
    look_changed: Callable[[Callable[[], None]], Callable[[], None]]


def _swatch(rgb: tuple[int, int, int]) -> QIcon:
    pixmap = QPixmap(SWATCH, SWATCH)
    pixmap.fill(QColor(*rgb))
    return QIcon(pixmap)


def _evalue(value: float) -> str:
    return f"E {value:.0e}".replace("e-0", "e-").replace("e+0", "e+")


class RegionsPanel(ToolPanel):
    """The family regions found in the document's proteins, chain by chain."""

    tool_id = TOOL_ID

    def __init__(self, regions: FamilyRegions, calls: Calls | None = None) -> None:
        super().__init__()
        self.regions = regions
        self._calls = calls
        self._writing = False  # boxes set from the colors: no toggle
        self._disconnect = [regions.changed.connect(lambda _protein: self.fill())]
        if calls is not None:
            self._disconnect.append(calls.look_changed(self.refresh))

        self.tree = QTreeWidget()
        self.tree.setColumnCount(len(HEADERS))
        self.tree.setHeaderLabels(list(HEADERS))
        self.tree.setAlternatingRowColors(True)
        self.tree.setUniformRowHeights(True)
        header = self.tree.header()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        header.setStretchLastSection(True)
        self.tree.itemChanged.connect(self._ticked)
        self.tree.itemClicked.connect(self._clicked)
        self.tree.itemDoubleClicked.connect(self._double_clicked)

        self.search = QPushButton("Search")
        self.search.setToolTip("Look for protein families in every protein's chains and list "
                               "the regions found, in place of the last search's")  # fmt: skip
        self.search.clicked.connect(self._search)
        self.show_all = QPushButton("Show All")
        self.show_all.setToolTip("Color every region found")
        self.show_all.clicked.connect(lambda: self.set_all(True))
        self.hide_all = QPushButton("Hide All")
        self.hide_all.setToolTip("Give every region's residues back the colors they had")
        self.hide_all.clicked.connect(lambda: self.set_all(False))
        buttons = QHBoxLayout()
        buttons.addWidget(self.search)
        buttons.addStretch(1)
        buttons.addWidget(self.show_all)
        buttons.addWidget(self.hide_all)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addWidget(self.tree, 1)
        layout.addLayout(buttons)
        self.fill()

    # -- contents -----------------------------------------------------------------------------
    def fill(self) -> None:
        self._writing = True
        try:
            self.tree.clear()
            for record in self.regions:
                self.tree.addTopLevelItem(self._record_item(record))
            self.tree.expandAll()
        finally:
            self._writing = False
        self._update()
        self.titleChanged.emit(self.title())

    def _record_item(self, record: Record) -> QTreeWidgetItem:
        stale = self._calls is not None and self._calls.stale(record)
        item = QTreeWidgetItem([f"{record.protein} · {record.chain}", "", ""])
        if stale:
            item.setText(2, WARNING + "sequence changed")
            item.setToolTip(2, "The chain's sequence is not the one searched: search again")
        for number, domain in enumerate(record.domains):
            head = QTreeWidgetItem([
                f"{record.title} · {_evalue(domain.evalue)} · {record.numbering} numbering",
                "", WARNING + "; ".join(domain.flags) if domain.flags else "",
            ])  # fmt: skip
            head.setToolTip(0, f"{domain.profile}, {domain.identity:.0%} identical to "
                               f"{record.numbering}, score {domain.score:.0f}")  # fmt: skip
            item.addChild(head)
            for region in domain.regions:
                head.addChild(self._region_item(Place(record, number, region), stale))
        return item

    def _region_item(self, place: Place, stale: bool) -> QTreeWidgetItem:
        region = place.region
        runs = self._calls.residues(place) if self._calls is not None else ""
        note = WARNING + region.note if region.note else ""
        item = QTreeWidgetItem([region.title, runs, note])
        item.setIcon(0, _swatch(region.rgb))
        item.setData(0, PLACE, place)
        item.setToolTip(0, f"{region.title}: click to select its residues, double-click to "
                           "frame them")  # fmt: skip
        flags = item.flags() | Qt.ItemFlag.ItemIsUserCheckable
        if stale or not region.uids:
            flags &= ~Qt.ItemFlag.ItemIsEnabled
        item.setFlags(flags)
        item.setCheckState(0, self._state(place))
        return item

    def _state(self, place: Place) -> Qt.CheckState:
        on = self._calls is not None and bool(place.region.uids) and self._calls.showing(place)
        return Qt.CheckState.Checked if on else Qt.CheckState.Unchecked

    def region_items(self) -> list[QTreeWidgetItem]:
        out = []
        for i in range(self.tree.topLevelItemCount()):
            record = self.tree.topLevelItem(i)
            for d in range(record.childCount()):
                domain = record.child(d)
                out += [domain.child(r) for r in range(domain.childCount())]
        return out

    def refresh(self) -> None:
        """Tick each box from the colors on the protein now."""
        self._writing = True
        try:
            for item in self.region_items():
                place = item.data(0, PLACE)
                if isinstance(place, Place):
                    item.setCheckState(0, self._state(place))
        finally:
            self._writing = False

    def _update(self) -> None:
        able = self._calls is not None
        self.search.setEnabled(able)
        some = able and any(item.flags() & Qt.ItemFlag.ItemIsEnabled
                            for item in self.region_items())  # fmt: skip
        self.show_all.setEnabled(some)
        self.hide_all.setEnabled(some)

    def title(self) -> str:
        domains = sum(len(r.domains) for r in self.regions)
        return f"Family Regions · {domains}" if domains else "Family Regions"

    # -- actions ------------------------------------------------------------------------------
    def _search(self) -> None:
        if self._calls is not None:
            self._calls.search()

    def _ticked(self, item: QTreeWidgetItem, column: int) -> None:
        place = item.data(0, PLACE)
        if self._writing or column != 0 or not isinstance(place, Place) or self._calls is None:
            return
        self._calls.toggle(place, item.checkState(0) == Qt.CheckState.Checked)

    def _clicked(self, item: QTreeWidgetItem, column: int) -> None:
        place = item.data(0, PLACE)
        if isinstance(place, Place) and self._calls is not None and place.region.uids:
            self._calls.select(place)

    def _double_clicked(self, item: QTreeWidgetItem, column: int) -> None:
        place = item.data(0, PLACE)
        if isinstance(place, Place) and self._calls is not None and place.region.uids:
            self._calls.frame(place)

    def set_all(self, on: bool) -> None:
        """Show (outer regions first, so nested ones show over them) or hide (inner first)
        every region that can be."""
        if self._calls is None:
            return
        items = [i for i in self.region_items() if i.flags() & Qt.ItemFlag.ItemIsEnabled]
        for item in items if on else reversed(items):
            place = item.data(0, PLACE)
            if isinstance(place, Place) and self._calls.showing(place) != on:
                self._calls.toggle(place, on)
        self.refresh()

    def state(self) -> dict:
        return {}

    def close_panel(self) -> None:
        for disconnect in self._disconnect:
            disconnect()
        self._disconnect = []
        self._calls = None
