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
"""Annotations in the Structures list: under each chain its family domains, and under each
domain its regions (FAMILY_PLAN, F2).

The regions are the document's (:class:`~chemsuite.apps.viewer.workspace.regions.
FamilyRegions`). A row's swatch, at its left, says whether its color is on the protein's
ribbon (filled) or not (outlined); clicking it switches the color. It carries no eye and no
activity mark, since it stands for a color rather than for atoms to draw or to calculate on.
The swatches are read back from the ribbon whenever the look changes, so
coloring by a scheme over a region empties its swatch. A domain's swatch stands for all its
regions, half filled when only some show.

:class:`Annotations` fills and draws the rows for the :class:`~.tree.StructureTree` that holds
them, and knows nothing of the tools: it is handed what to call.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
from PySide6.QtCore import QPoint, QRect, QRectF, Qt
from PySide6.QtGui import QColor, QFontMetrics, QIcon, QPainter, QPalette, QPen, QPixmap
from PySide6.QtWidgets import (
    QApplication,
    QMenu,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QTreeWidgetItem,
)

from chemsuite.apps.viewer.workspace.regions import FamilyRegions, KeptDomain, KeptRegion, Record

from . import activity, eyes

if TYPE_CHECKING:
    from .tree import StructureTree

#: a row's place, held in its cell under this role: a region's, or a domain's (no region)
PLACE = Qt.ItemDataRole.UserRole + 10
#: how much of a row's color shows on the ribbon (ALL, SOME or NONE)
SHOWS = Qt.ItemDataRole.UserRole + 11
#: a row's residues, drawn at its right (``G50–G55``)
RESIDUES = Qt.ItemDataRole.UserRole + 12
NONE, SOME, ALL = 0, 1, 2
WARNING = " ⚠"
SWATCH = 12
GAP = 8  # between a row's name and its residues, px
NARROW = 30  # residues with less room than this are left out: the tooltip has them


@dataclass(frozen=True)
class Place:
    """One region of one domain of one record; without a region, the whole domain."""

    record: Record
    domain: int
    region: KeptRegion | None = None

    @property
    def kept(self) -> KeptDomain:
        return self.record.domains[self.domain]

    @property
    def key(self) -> tuple[str, str, str, int, str]:
        """What names this row from one filling of the list to the next."""
        return (self.record.protein, self.record.chain, self.record.family, self.domain,
                self.region.key if self.region is not None else "")  # fmt: skip

    def regions(self) -> list[Place]:
        """A domain's regions that have residues to color."""
        return [Place(self.record, self.domain, r) for r in self.kept.regions if r.uids]


@dataclass(frozen=True)
class Calls:
    """What the rows ask of the viewer."""

    search: Callable[[], object]
    toggle: Callable[[Place, bool], None]
    showing: Callable[[Place], bool]
    stale: Callable[[Record], bool]
    residues: Callable[[Place], str]  # a place's residues as runs, ``G50–G55``
    atoms: Callable[[Place], np.ndarray]  # a place's atoms, a mask over its protein's
    #: connects a callback to the look changing; returns what disconnects it
    look_changed: Callable[[Callable[[], None]], Callable[[], None]]
    #: a domain's conformation as shown now (record, domain index): its label and tooltip
    conformation: Callable[[Record, int], tuple[str, str]] = field(
        default=lambda record, domain: ("", "")
    )


def swatch(rgb: tuple[int, int, int]) -> QIcon:
    pixmap = QPixmap(SWATCH, SWATCH)
    pixmap.fill(QColor(*rgb))
    return QIcon(pixmap)


def switch(color: QColor, shows: int, ratio: float = 1.0) -> QIcon:
    """A swatch that says whether its color is on: filled, half filled or an outline."""
    pixmap = QPixmap(round(SWATCH * ratio), round(SWATCH * ratio))
    pixmap.setDevicePixelRatio(ratio)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    box = QRectF(1, 1, SWATCH - 2, SWATCH - 2)
    if shows:
        painter.save()
        if shows == SOME:
            painter.setClipRect(QRectF(0, 0, SWATCH / 2, SWATCH))
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(color)
        painter.drawRoundedRect(box, 2, 2)
        painter.restore()
    painter.setPen(QPen(color, 1.5))
    painter.drawRoundedRect(box, 2, 2)
    painter.end()
    return QIcon(pixmap)


def outer_first(places: list[Place], on: bool) -> list[Place]:
    """Regions' *places* in the order to show them (*on*: larger ones first, so the ones nested
    in them show over them) or to hide them (smaller first)."""
    return sorted(places, key=lambda p: len(p.region.uids) if p.region else 0, reverse=on)


def _family(title: str) -> str:
    """A family's name as a row says it: ``Protein kinase`` under a protein is ``Kinase``."""
    short = title.removeprefix("Protein ")
    return short[:1].upper() + short[1:]


def _numbered(record: Record, domain: KeptDomain) -> str:
    alike = f"{domain.identity:.0%} identical to {record.reference or record.numbering}"
    if not record.reference:  # the numbering is named after the protein: PKA
        return f"{alike}, whose numbering the regions follow"
    return f"{alike}; the regions follow {record.numbering} numbering"


def _evalue(value: float) -> str:
    return f"E {value:.0e}".replace("e-0", "e-").replace("e+0", "e+")


class Annotations:
    """The domain and region rows of a structures list."""

    def __init__(self, tree: StructureTree, regions: FamilyRegions, calls: Calls) -> None:
        self.tree = tree
        self.regions = regions
        self.calls = calls
        self._busy = False  # several regions are being switched: the rows are read once after
        self._stops = [regions.changed.connect(lambda _protein: tree.reload()),
                       calls.look_changed(self.refresh)]  # fmt: skip

    def close(self) -> None:
        for stop in self._stops:
            stop()
        self._stops = []

    # -- rows ---------------------------------------------------------------------------------
    def fill(self, chain: QTreeWidgetItem, protein: str, label: str) -> None:
        """Put the domains found in *protein*'s chain *label* under its row, *chain*."""
        found = [(record, number, domain) for record in self.regions.in_chain(protein, label)
                 for number, domain in enumerate(record.domains)]  # fmt: skip
        for record, number, domain in sorted(found, key=lambda one: one[2].first):
            stale = self.calls.stale(record)
            head = QTreeWidgetItem()
            place = Place(record, number)
            head.setData(0, PLACE, place)
            head.setData(0, RESIDUES, "" if stale else self.calls.residues(place))
            chain.addChild(head)
            for region in domain.regions:
                head.addChild(self._region(Place(record, number, region), stale))
            self._show(head)
            self._name(head, stale)

    def _region(self, place: Place, stale: bool) -> QTreeWidgetItem:
        region = place.region
        assert region is not None
        runs = self.calls.residues(place)
        item = QTreeWidgetItem([region.title + (WARNING if region.note else "")])
        item.setData(0, PLACE, place)
        item.setData(0, RESIDUES, runs)
        lines = [f"{region.title} {runs}".rstrip(), region.note]
        item.setToolTip(0, "\n".join(line for line in lines if line))
        if stale or not region.uids:
            item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEnabled)
        return item

    def _name(self, head: QTreeWidgetItem, stale: bool) -> None:
        """A domain row's text: its family and, as its atoms stand now, its conformation. The
        rest is in its tooltip."""
        place = head.data(0, PLACE)
        record, domain = place.record, place.kept
        name = _family(record.title)
        tip = [
            f"{record.title} {head.data(0, RESIDUES)}".rstrip(),
            f"{domain.profile}, {_evalue(domain.evalue)}, score {domain.score:.0f}",
            _numbered(record, domain),
        ]
        if stale:
            head.setText(0, f"{name} · sequence changed{WARNING}")
            tip.append("The chain's sequence is not the one searched: search again")
        else:
            label, why = self.calls.conformation(record, place.domain)
            head.setText(0, " · ".join(t for t in (name, label) if t)
                         + (WARNING if domain.flags else ""))  # fmt: skip
            tip += [*domain.flags, why]
        head.setToolTip(0, "\n".join(line for line in tip if line))

    def rows(self) -> list[QTreeWidgetItem]:
        """The domain rows."""
        return [i for i in self.tree.rows() if (p := place_of(i)) is not None and not p.region]

    def refresh(self) -> None:
        """Read each swatch from the colors on the ribbon now, and each domain's conformation
        from its atoms as they stand now."""
        if self._busy:
            return
        with self.tree.filling():
            for head in self.rows():
                self._show(head)
                self._name(head, self.calls.stale(head.data(0, PLACE).record))

    def _show(self, head: QTreeWidgetItem) -> None:
        """A domain row's swatch and its regions'."""
        ratio = self.tree.devicePixelRatioF()
        shown = []
        for k in range(head.childCount()):
            item = head.child(k)
            region = item.data(0, PLACE).region
            on = bool(region.uids) and self.calls.showing(item.data(0, PLACE))
            if region.uids:
                shown.append(on)
            self._put(item, QColor(*region.rgb), ALL if on else NONE, ratio)
        some = ALL if shown and all(shown) else SOME if any(shown) else NONE
        self._put(head, self.tree.palette().color(QPalette.ColorRole.Text), some, ratio)

    @staticmethod
    def _put(item: QTreeWidgetItem, color: QColor, shows: int, ratio: float) -> None:
        item.setData(0, SHOWS, shows)
        item.setIcon(0, switch(color, shows, ratio))

    # -- acting -------------------------------------------------------------------------------
    def usable(self, place: Place) -> bool:
        """Whether *place* has residues to color and select: not in a chain changed since."""
        some = bool(place.region.uids) if place.region is not None else bool(place.regions())
        return some and not self.calls.stale(place.record)

    def press(self, item: QTreeWidgetItem) -> None:
        """*item*'s swatch clicked: its color put on the ribbon, or taken off."""
        self.color(item.data(0, PLACE), item.data(0, SHOWS) != ALL)

    def color(self, place: Place, on: bool) -> None:
        if not self.usable(place):
            return
        self._busy = True
        try:
            for one in outer_first([place] if place.region else place.regions(), on):
                if self.calls.showing(one) != on:
                    self.calls.toggle(one, on)
        finally:
            self._busy = False
        self.refresh()

    def fill_menu(self, menu: QMenu, item: QTreeWidgetItem) -> None:
        place = item.data(0, PLACE)
        on = item.data(0, SHOWS) != ALL
        actions = [
            menu.addAction("Select", lambda: self.tree.select_item(item)),
            menu.addAction("Frame", lambda: self.tree.frame_item(item)),
            menu.addAction("Show Color" if on else "Hide Color", lambda: self.color(place, on)),
        ]
        menu.addSeparator()
        actions.append(menu.addAction("New Residue Group…", lambda: self.tree.group_place(place)))
        for action in actions:
            action.setEnabled(self.usable(place))
        if place.region is None:
            menu.addSeparator()
            menu.addAction("Search Again", self.calls.search)


def place_of(item: QTreeWidgetItem) -> Place | None:
    """The place an annotation's row stands for; None for any other row."""
    place = item.data(0, PLACE)
    return place if isinstance(place, Place) else None


class RowDelegate(QStyledItemDelegate):
    """Draws a row's eye at its right (:mod:`.eyes`) with its activity mark beside it
    (:mod:`.activity`), and an annotation's residues in gray beside its name where there is
    room."""

    def paint(self, painter: QPainter, option: QStyleOptionViewItem, index) -> None:
        super().paint(painter, option, index)
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        behind = index.data(Qt.ItemDataRole.BackgroundRole)
        chosen = behind is not None and behind.style() != Qt.BrushStyle.NoBrush
        state = index.data(eyes.EYE)
        kept = eyes.room() if isinstance(state, int) else 4
        if isinstance(state, int):
            eyes.paint(painter, option.rect, int(state), opt.palette, chosen)
        mark = index.data(activity.ACTIVE)
        if isinstance(mark, int):
            activity.paint(painter, option.rect, int(mark), opt.palette, chosen)
            kept += activity.room()
        residues = index.data(RESIDUES)
        if not residues:
            return
        style = opt.widget.style() if opt.widget is not None else QApplication.style()
        area = style.subElementRect(QStyle.SubElement.SE_ItemViewItemText, opt, opt.widget)
        metrics = QFontMetrics(opt.font)
        left = area.left() + metrics.horizontalAdvance(opt.text) + GAP
        room = QRect(left, option.rect.top(), option.rect.right() - kept - left,
                     option.rect.height())  # fmt: skip
        if room.width() < NARROW:
            return
        painter.save()
        painter.setFont(opt.font)
        painter.setPen(
            opt.palette.color(QPalette.ColorRole.HighlightedText)
            if chosen
            else opt.palette.color(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text)
        )
        painter.drawText(
            room,
            int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter),
            metrics.elidedText(residues, Qt.TextElideMode.ElideRight, room.width()),
        )
        painter.restore()

    def on_eye(self, tree: StructureTree, index, where: QPoint) -> bool:
        """Whether *where* (in the viewport) is on the row's eye, if it has one."""
        return index.data(eyes.EYE) is not None and eyes.at(tree, index, where)

    def on_activity(self, tree: StructureTree, index, where: QPoint) -> bool:
        """Whether *where* (in the viewport) is on the row's activity mark, if it has one."""
        return index.data(activity.ACTIVE) is not None and activity.at(tree, index, where)

    def on_swatch(self, tree: StructureTree, index, where: QPoint) -> bool:
        """Whether *where* (in the viewport) is on the row's swatch, or just beside it."""
        opt = QStyleOptionViewItem()
        tree.initViewItemOption(opt)
        opt.rect = tree.visualRect(index)
        self.initStyleOption(opt, index)
        box = tree.style().subElementRect(QStyle.SubElement.SE_ItemViewItemDecoration, opt, tree)
        return box.adjusted(-3, -3, 3, 3).contains(where)
