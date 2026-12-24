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
"""The Pockets pane: what each protein's last search found, ranked under it.

The pockets are the document's (:mod:`chemsuite.apps.viewer.workspace.pockets`), found once and
never searched again on load. Choosing one looks into it — its lining residues focused, so the
camera frames the pocket, slabs it and fades the rest (``ui/pocket.py``) — and Forget drops a
protein's search. Surface draws the chosen pocket's wall and Dock here… docks into it, both
through the commands layer, as Find… is: a search, a surface and a docking run are each a job
with a dialog or a pane of its own.

A protein edited since its search shows ⚠ and cannot be looked into: the atoms the pockets were
found on are no longer the atoms that are there, and the honest answer is to search again.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
)

from chemsuite.apps.viewer.workspace import focus as focusing
from chemsuite.apps.viewer.workspace.pockets import (
    FoundPockets,
    KeptPocket,
    PocketRecord,
    lining_atoms,
    stale,
)
from chemsuite.apps.viewer.workspace.session import WorkbenchSession
from chemsuite.ui.widgets.panel import ToolPanel

from .pane_layout import fill_pane

#: the tool that reopens this pane with the document
TOOL_ID = "protein-pockets"
HEADERS = ("Pocket", "Drug", "Volume Å³", "Spheres", "Apolar", "Residues")
#: a row's protein id, and the number of the pocket in it (-1 for the protein's own row)
PROTEIN, INDEX = Qt.ItemDataRole.UserRole, Qt.ItemDataRole.UserRole + 1
COLUMN_TIPS = (
    "",
    "How druggable the pocket looks, from 0 to 1: Schmidtke & Barril's published model over "
    "its shape and lining, which calls a pocket druggable at 0.5. It is read against the other "
    "pockets found in the same protein, and a search from before chemsuite scored them shows —",
    "The volume the pocket's alpha spheres enclose, by Monte Carlo",
    "How many alpha spheres line it: what the pockets are ranked by",
    "The share of its alpha spheres with at least three apolar contact atoms",
    "How many residues line it",
)
#: what a protein whose structure changed since its search is marked with
STALE = "⚠ "
#: what a pocket found before chemsuite scored druggability shows in that column
NOT_SCORED = "—"
#: how a cell of numbers sits in its column
NUMBERS = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter


class PocketsPanel(ToolPanel):
    """Every searched protein, its pockets ranked under it."""

    tool_id = TOOL_ID

    def __init__(
        self,
        session: WorkbenchSession,
        pockets: FoundPockets,
        search: Callable[[], object] | None = None,
        surface: Callable[[str, int], object] | None = None,
        dock: Callable[[str, int], object] | None = None,
    ) -> None:
        super().__init__()
        self.session = session
        self.pockets = pockets
        self._search = search
        self._surface = surface
        self._dock = dock
        self._filling = False

        self.rows = QTreeWidget()
        self.rows.setHeaderLabels(list(HEADERS))
        self.rows.setUniformRowHeights(True)
        self.rows.setAlternatingRowColors(True)
        self.rows.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.rows.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        header = self.rows.header()
        header.setStretchLastSection(False)  # the names take the slack, not the last number
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for column in range(1, len(HEADERS)):
            header.setSectionResizeMode(column, QHeaderView.ResizeMode.ResizeToContents)
            self.rows.headerItem().setToolTip(column, COLUMN_TIPS[column])
            self.rows.headerItem().setTextAlignment(column, NUMBERS)
        self.rows.itemSelectionChanged.connect(self._chosen)

        self.find = QPushButton("Find…")
        self.find.setToolTip("Search a protein for the pockets its geometry has")
        self.find.setEnabled(search is not None)
        self.find.clicked.connect(self.search)
        self.surface = QPushButton("Surface")
        self.surface.setToolTip(
            "Draw the wall of the chosen pocket: the part of the protein's surface around it, "
            "which the Surfaces pane then colors like any other"
        )
        self.surface.setEnabled(False)
        self.surface.clicked.connect(self.draw_chosen)
        self.dock = QPushButton("Dock here…")
        self.dock.setToolTip("Dock ligands into the chosen pocket, the search box around it")
        self.dock.setEnabled(False)
        self.dock.clicked.connect(self.dock_at_chosen)
        self.forget = QPushButton("Forget")
        self.forget.setToolTip("Drop what was found in the chosen protein")
        self.forget.setEnabled(False)
        self.forget.clicked.connect(self.forget_chosen)
        footer = QHBoxLayout()
        footer.addWidget(self.find)
        footer.addWidget(self.surface)
        footer.addWidget(self.dock)
        footer.addStretch(1)
        footer.addWidget(self.forget)
        fill_pane(self, self.rows, footer)

        self._stops = [
            pockets.changed.connect(lambda _protein: self.fill()),
            session.proteinsChanged.connect(self.fill),
        ]
        self.fill()

    # -- contents -----------------------------------------------------------------------------
    def records(self) -> list[PocketRecord]:
        """The searches to list: those of the proteins the document still has."""
        found = [r for r in self.pockets if self.session.display(r.protein) is not None]
        return sorted(found, key=lambda r: r.protein)

    def fill(self) -> None:
        """List every search again, keeping what was chosen where it is still there."""
        chosen = self.chosen()
        self._filling = True
        self.rows.clear()
        for record in self.records():
            shown = self.session.display(record.protein)
            old = shown is not None and stale(record, shown.structure)
            name = shown.name if shown is not None else record.protein
            label = f"{STALE if old else ''}{name}"
            top = QTreeWidgetItem([label, *("" for _ in HEADERS[1:])])
            top.setData(0, PROTEIN, record.protein)
            top.setData(0, INDEX, -1)
            top.setToolTip(0, _searched(record, old))
            for index, kept in enumerate(record.found):
                child = QTreeWidgetItem(_cells(kept))
                child.setData(0, PROTEIN, record.protein)
                child.setData(0, INDEX, index)
                child.setDisabled(old)
                for column in range(1, len(HEADERS)):  # a column of numbers reads down its units
                    child.setTextAlignment(column, NUMBERS)
                top.addChild(child)
            self.rows.addTopLevelItem(top)
            top.setExpanded(True)
        self._filling = False
        if chosen is not None:
            self.choose(*chosen)
        self._selection_changed()
        self.titleChanged.emit(self.title())

    def title(self) -> str:
        found = self.records()
        if len(found) == 1:
            return f"Pockets: {len(found[0])} in {found[0].protein}"
        return f"Pockets: {len(found)} proteins" if found else "Pockets"

    # -- what is chosen -------------------------------------------------------------------------
    def chosen(self) -> tuple[str, int] | None:
        """The chosen row's protein and the number of its pocket (-1: the protein itself);
        None when nothing is chosen."""
        items = self.rows.selectedItems()
        if not items:
            return None
        protein, index = items[0].data(0, PROTEIN), items[0].data(0, INDEX)
        return (str(protein), int(index)) if isinstance(protein, str) else None

    def choose(self, protein: str, index: int) -> bool:
        """Choose the pocket *index* of *protein* (-1: its own row); False when there is no
        such row."""
        for item in self.rows.findItems(
            "", Qt.MatchFlag.MatchContains | Qt.MatchFlag.MatchRecursive
        ):
            if (item.data(0, PROTEIN), item.data(0, INDEX)) == (protein, index):
                self.rows.setCurrentItem(item)
                return True
        return False

    def _chosen(self) -> None:
        """A row was chosen: look into the pocket it names."""
        self._selection_changed()
        if self._filling:
            return
        found = self.chosen()
        if found is not None and found[1] >= 0:
            self.look_at(*found)

    def _selection_changed(self) -> None:
        live = self.live_pocket() is not None
        self.forget.setEnabled(self.chosen() is not None)
        self.surface.setEnabled(live and self._surface is not None)
        self.dock.setEnabled(live and self._dock is not None)

    def live_pocket(self) -> tuple[str, int] | None:
        """The chosen pocket, where one is chosen and its protein has not been edited since the
        search: what can be looked into, drawn and docked into. None otherwise."""
        found = self.chosen()
        if found is None or found[1] < 0:
            return None
        protein, index = found
        record = self.pockets.of(protein)
        shown = self.session.display(protein)
        if record is None or shown is None or not 0 <= index < len(record.found):
            return None
        return None if stale(record, shown.structure) else found

    # -- what the buttons and the rows do ---------------------------------------------------------
    def look_at(self, protein: str, index: int) -> bool:
        """Focus the residues lining pocket *index* of *protein*; False when it is not there,
        or its protein has been edited since the search."""
        record = self.pockets.of(protein)
        shown = self.session.display(protein)
        if record is None or shown is None or not 0 <= index < len(record.found):
            return False
        if stale(record, shown.structure):
            return False
        mask = lining_atoms(shown.structure, record.found[index])
        return focusing.on_atoms(self.session, {protein: mask})

    def search(self) -> None:
        """Ask for a search (the Find… button)."""
        if self._search is not None:
            self._search()

    def draw_chosen(self) -> bool:
        """Draw the chosen pocket's wall (the Surface button); False when there is nothing to
        draw or no one to draw it."""
        found = self.live_pocket()
        if found is None or self._surface is None:
            return False
        self._surface(*found)
        return True

    def dock_at_chosen(self) -> bool:
        """Dock into the chosen pocket (the Dock here… button); False when there is no pocket
        to dock into or no one to ask."""
        found = self.live_pocket()
        if found is None or self._dock is None:
            return False
        self._dock(*found)
        return True

    def forget_chosen(self) -> bool:
        """Drop the chosen protein's search (the Forget button)."""
        found = self.chosen()
        return False if found is None else self.pockets.remove(found[0])

    # -- the workbench ------------------------------------------------------------------------
    def state(self) -> dict:
        return {}

    def close_panel(self) -> None:
        for stop in self._stops:
            stop()
        self._stops.clear()
        self._search = self._surface = self._dock = None


def _cells(kept: KeptPocket) -> list[str]:
    """One pocket's row: its name and what it measures."""
    measures = kept.measures
    drug = measures.get("druggability")
    return [
        kept.name,
        NOT_SCORED if drug is None else f"{drug:.2f}",
        f"{measures.get('volume', 0.0):.0f}",
        f"{measures.get('spheres', 0.0):.0f}",
        f"{measures.get('apolar_share', 0.0) * 100:.0f}%",
        f"{measures.get('lining_residues', 0.0):.0f}",
    ]


def _searched(record: PocketRecord, old: bool) -> str:
    """What a protein's row says about its search."""
    when = record.searched.replace("T", " ")[:16]
    said = [f"{len(record)} pockets, searched {when}" if when else f"{len(record)} pockets"]
    if record.options.keep_hetero:
        said.append("cofactors and waters kept")
    if old:
        said.append("this protein has been edited since: search it again")
    return " · ".join(said)
