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
"""The Family Regions section, at the foot of the proteins list: each chain's family domains
and their regions (FAMILY_PLAN, F2).

The regions are the document's (:class:`~chemsuite.macromolecule.workspace.regions.
FamilyRegions`), so the section redraws whenever they change, and it shows only while there are
some. Its header folds it. A region's box shows its color on the protein; the boxes are read
back from the colors whenever the look changes, so coloring by a scheme over a region unticks
it. Clicking a region selects its residues, double-clicking frames them. The section knows
nothing of the session or the tools: it is handed what to call.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QIcon, QPixmap
from PySide6.QtWidgets import (
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QSizePolicy,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.macromolecule.workspace.regions import FamilyRegions, KeptRegion, Record

HEADERS = ("Region", "Residues", "Note")
#: a region row's place, held in its first cell under this role
PLACE = Qt.ItemDataRole.UserRole
#: a domain row's (record, domain index), held in its first cell under this role
DOMAIN = Qt.ItemDataRole.UserRole + 1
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
    #: a domain's conformation as shown now (record, domain index): its label and tooltip
    conformation: Callable[[Record, int], tuple[str, str]] = field(
        default=lambda record, domain: ("", "")
    )


def _swatch(rgb: tuple[int, int, int]) -> QIcon:
    pixmap = QPixmap(SWATCH, SWATCH)
    pixmap.fill(QColor(*rgb))
    return QIcon(pixmap)


def _evalue(value: float) -> str:
    return f"E {value:.0e}".replace("e-0", "e-").replace("e+0", "e+")


def outer_first(places: list[Place], on: bool) -> list[Place]:
    """*places* in the order to show them (*on*: larger regions first, so the ones nested in
    them show over them) or to hide them (smaller first)."""
    return sorted(places, key=lambda p: len(p.region.uids), reverse=on)


class RegionsSection(QWidget):
    """The family regions found in the document's proteins, chain by chain, under a header that
    folds them."""

    def __init__(self, regions: FamilyRegions, calls: Calls | None = None,
                 parent: QWidget | None = None) -> None:  # fmt: skip
        super().__init__(parent)
        self.regions = regions
        self._calls = calls
        self._writing = False  # boxes set from the colors: no toggle
        self._disconnect = [regions.changed.connect(lambda _protein: self.fill())]
        if calls is not None:
            self._disconnect.append(calls.look_changed(self.refresh))

        self.header = QToolButton()
        self.header.setAutoRaise(True)
        self.header.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.header.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.header.setToolTip("Protein family domains found in the chains, with their "
                               "landmarks to color and select")  # fmt: skip
        self.header.clicked.connect(lambda: self.unfold(not self.unfolded()))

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

        self.body = QWidget()
        inside = QVBoxLayout(self.body)
        inside.setContentsMargins(0, 0, 0, 0)
        inside.addWidget(self.tree, 1)
        inside.addLayout(buttons)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)
        layout.addWidget(self.header)
        layout.addWidget(self.body, 1)
        self.unfold(True)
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
        self.header.setText(self.title())
        self.setVisible(bool(self.regions))

    def _record_item(self, record: Record) -> QTreeWidgetItem:
        stale = self._calls is not None and self._calls.stale(record)
        item = QTreeWidgetItem([f"{record.protein} · {record.chain}", "", ""])
        if stale:
            item.setText(2, WARNING + "sequence changed")
            item.setToolTip(2, "The chain's sequence is not the one searched: search again")
        for number, domain in enumerate(record.domains):
            head = QTreeWidgetItem(["", "", WARNING + "; ".join(domain.flags)
                                    if domain.flags else ""])  # fmt: skip
            head.setData(0, DOMAIN, (record, number))
            self._name_domain(head, stale)
            item.addChild(head)
            for region in domain.regions:
                head.addChild(self._region_item(Place(record, number, region), stale))
        return item

    def _name_domain(self, head: QTreeWidgetItem, stale: bool) -> None:
        """The domain row's text: family, E-value, numbering and, as shown now, its
        conformation."""
        record, number = head.data(0, DOMAIN)
        domain = record.domains[number]
        text = f"{record.title} · {_evalue(domain.evalue)} · {record.numbering} numbering"
        tip = (f"{domain.profile}, {domain.identity:.0%} identical to {record.numbering}, "
               f"score {domain.score:.0f}")  # fmt: skip
        if self._calls is not None and not stale:
            label, why = self._calls.conformation(record, number)
            if label:
                text += f" · {label}"
            if why:
                tip += "\n" + why
        head.setText(0, text)
        head.setToolTip(0, tip)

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
        """Tick each box from the colors on the protein now, and say each domain's
        conformation as its atoms stand now."""
        self._writing = True
        try:
            for item in self.region_items():
                place = item.data(0, PLACE)
                if isinstance(place, Place):
                    item.setCheckState(0, self._state(place))
            for i in range(self.tree.topLevelItemCount()):
                top = self.tree.topLevelItem(i)
                for d in range(top.childCount()):
                    head = top.child(d)
                    record, _ = head.data(0, DOMAIN)
                    self._name_domain(head, self._calls is not None and self._calls.stale(record))
        finally:
            self._writing = False

    def _update(self) -> None:
        able = self._calls is not None
        self.search.setEnabled(able)
        some = able and any(item.flags() & Qt.ItemFlag.ItemIsEnabled
                            for item in self.region_items())  # fmt: skip
        self.show_all.setEnabled(some)
        self.hide_all.setEnabled(some)

    def unfolded(self) -> bool:
        return not self.body.isHidden()

    def unfold(self, on: bool) -> None:
        """Show the regions (*on*) or only the header."""
        self.body.setVisible(on)
        self.header.setArrowType(Qt.ArrowType.DownArrow if on else Qt.ArrowType.RightArrow)
        if not on:  # folded, the section is only as tall as its header
            self.setMaximumHeight(self.header.sizeHint().height() + 8)
        else:
            self.setMaximumHeight(16_777_215)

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
        places = [item.data(0, PLACE) for item in self.region_items()
                  if item.flags() & Qt.ItemFlag.ItemIsEnabled]  # fmt: skip
        for place in outer_first([p for p in places if isinstance(p, Place)], on):
            if self._calls.showing(place) != on:
                self._calls.toggle(place, on)
        self.refresh()

    def close_section(self) -> None:
        for disconnect in self._disconnect:
            disconnect()
        self._disconnect = []
        self._calls = None
