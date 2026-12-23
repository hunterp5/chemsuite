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
"""The proteins list: each protein, its chains, its ligands, and its ions, waters and
additives.

Every one of those rows carries two controls at its right, which are not the same thing. The
**eye** shows or hides it in the 3D view (:mod:`..workspace.visibility`); the **mark** beside
it includes it in Prepare, Minimize and Dock or leaves it out (:mod:`..workspace.parts`,
:mod:`.activity`), and what is left out is still drawn, its name in gray. Hiding is a look,
saved with the document and no undo step; leaving a part out is an undoable edit.

A structure's two controls are over its parts': hiding it takes them all off the screen and
leaving it out leaves them all out, each part keeping what it held for when the structure comes
back. Both are half when only some of what is under them is on.
A chain searched by Structure ▸ Annotate has its family domains under it, and each domain its
regions (:mod:`.regions`): their swatches, not boxes, put their colors on the ribbon. The
residue groups the user makes (:mod:`.residue_groups`) are after the chains, with a swatch too.
Proteins can be gathered into named groups (``workspace.groups``): a group's controls act on
all of them.

Clicking an entry selects what it stands for (Shift adds, Ctrl or Cmd toggles); a double-click
also frames it in the view (``focusRequested``). A protein's menu renames, duplicates or deletes
the protein (the host's commands) and groups it, with every other protein that has atoms
selected; a group's renames or ungroups it; a part's acts on that part (``partRequested``).
Dragging a protein onto a group, or onto anything in one, moves it into that group; onto a
protein in no group, or onto empty space, takes it out of its group.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import contextmanager

import numpy as np
from PySide6.QtCore import QEvent, QMimeData, QPoint, Qt, QTimer, Signal
from PySide6.QtGui import QBrush, QColor, QDrag, QKeySequence, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QInputDialog,
    QMenu,
    QTreeWidget,
    QTreeWidgetItem,
    QWidget,
)

from chemsuite.apps.viewer.ligands.molecules import GUESSED
from chemsuite.apps.viewer.structure.model import (
    ADDITIVE,
    AMINO,
    GLYCAN,
    ION,
    KIND_NAMES,
    LIGAND,
    NUCLEIC,
    WATER,
    Structure,
)
from chemsuite.apps.viewer.structure.select import chain_title, chain_word, select
from chemsuite.apps.viewer.workspace import groups, parts, visibility
from chemsuite.apps.viewer.workspace.regions import FamilyRegions
from chemsuite.apps.viewer.workspace.session import ADD, SET, TOGGLE

from . import activity, eyes
from .regions import Annotations, Calls, Place, RowDelegate, place_of
from .residue_groups import GroupRows, key_of, new_group
from .session import SessionSignals

_PROTEIN = Qt.ItemDataRole.UserRole
_SELECTS = Qt.ItemDataRole.UserRole + 1
_PART = Qt.ItemDataRole.UserRole + 2  # a part's kind: CHAIN, RESIDUE or GROUP; or FOLDER
_FOLDER_NAME = Qt.ItemDataRole.UserRole + 3  # a group of proteins: its name
#: the kinds of part, and the commands on one (``partRequested``)
CHAIN, RESIDUE, GROUP = "chain", "residue", "group"
#: a family domain found in a chain, or one of its regions
ANNOTATION = "annotation"
#: a named set of residues the user made
RESIDUE_GROUP = "residue group"
#: a group of proteins (GROUP is a protein's ions, waters…)
FOLDER = "folder"
#: a protein dragged in the list: its id
DRAGGED = "application/x-chemsuite-structure"
RENAME, DUPLICATE, DELETE = "rename", "duplicate", "delete"
INDENT = 14  # px a level: a region is three deep in a narrow column
#: what a row's two controls do, as its tooltip: the mark, then the eye
ROW_TIP = f"{activity.TIP}\n{eyes.TIP}"
_GROUPS = ((ION, "Ions", "ion"), (WATER, "Waters", "water"), (ADDITIVE, "Additives", "additive"),
           (GLYCAN, "Glycans", "glycan"))  # fmt: skip


def residue_expression(structure: Structure, residue: int) -> str:
    c = int(structure.chain_of[residue])
    chain = chain_word(str(structure.chain_name[c]), str(structure.chain_segment[c]))
    number = f"{structure.res_seq[residue]}{structure.icode[residue]}"
    return f"{chain} and resi {number} and resn {structure.res_name[residue]}"


def residue_word(structure: Structure, residue: int) -> str:
    """What the menus call a residue: Ligand, Water, Ion or Additive, else Residue (one of a
    chain's, or one sugar of a glycan)."""
    kind = int(structure.res_kind[residue])
    return KIND_NAMES[kind] if kind in (LIGAND, WATER, ION, ADDITIVE) else "Residue"


class StructureTree(QTreeWidget):
    focusRequested = Signal()
    removeRequested = Signal(str)  # a structure's id: Delete… from its menu, or the Delete key
    renameRequested = Signal(str)  # a structure's id: Rename… from its menu
    duplicateRequested = Signal(str)  # a structure's id: Duplicate from its menu
    #: a part's command (RENAME, DUPLICATE, DELETE): protein id, the part's expression, its
    #: name, its kind (CHAIN, RESIDUE, GROUP)
    partRequested = Signal(str, str, str, str, str)

    def __init__(self, signals: SessionSignals, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.session = signals.session
        self._offered: dict[str, bool] = {}  # which of a structure's commands are carried out
        self.setHeaderHidden(True)
        self.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        self.setUniformRowHeights(True)
        self.setExpandsOnDoubleClick(False)
        self.setIndentation(INDENT)
        self._delegate = RowDelegate(self)
        self.setItemDelegate(self._delegate)
        self.annotations: Annotations | None = None  # the family domains found (annotate)
        self.residue_groups = GroupRows(self)
        self._open: dict[tuple, bool] = {}  # chains' and domains' rows opened or closed
        self._swatch_pressed = False  # the press was on a swatch: its release is not a click
        self.setAcceptDrops(True)
        self._pressed: tuple[QPoint, str] | None = None  # where a protein was pressed, its id
        self._filling = False
        self._ticking = False  # applying a protein's check box: the tree already shows it
        self.itemClicked.connect(self._item_clicked)
        self.itemDoubleClicked.connect(self._item_double_clicked)
        self.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.customContextMenuRequested.connect(self._context_menu)
        self._masks: dict[int, np.ndarray] = {}  # id(item) -> the atoms it selects, when asked
        signals.proteinsChanged.connect(self.reload)
        signals.selectionChanged.connect(self.show_selection)
        signals.lookChanged.connect(self.residue_groups.refresh)
        signals.sceneChanged.connect(self.residue_groups.refresh)
        signals.sceneChanged.connect(self.refresh_eyes)
        self.reload()

    def reload(self) -> None:
        if self._ticking:
            # Qt is still inside the ticked item's setData: clearing would delete it under Qt
            return
        listed = {item.data(0, _PROTEIN) for item in self._entries()}
        expanded = {item.data(0, _PROTEIN) for item in self._entries() if item.isExpanded()}
        collapsed = {
            str(item.data(0, _FOLDER_NAME)) for item in self._folders() if not item.isExpanded()
        }
        self._open.update({k: i.isExpanded() for i in self.rows() if (k := _fold_key(i))})
        self._filling = True
        self.clear()
        placed: set[str] = set()
        alone = len(self.session.displays) == 1
        for shown in self.session.displays:
            name = self.session.groups.group_of(shown.id)
            if name is None:
                top = self._entry(shown)
                self.addTopLevelItem(top)
                # one alone opens when it is first listed, and then stays as the user leaves it
                top.setExpanded(shown.id in expanded or (alone and shown.id not in listed))
                continue
            if name in placed:
                continue
            placed.add(name)
            folder = QTreeWidgetItem([name])
            folder.setData(0, _FOLDER_NAME, name)
            folder.setData(0, _PART, FOLDER)
            folder.setToolTip(0, ROW_TIP)
            folder.setFlags(folder.flags() & ~Qt.ItemFlag.ItemIsUserCheckable)
            self.addTopLevelItem(folder)
            for member in groups.present(self.session, name):
                entry = self._entry(self.session.display(member))
                folder.addChild(entry)
                entry.setExpanded(member in expanded)
            self._folder_marks(folder)
            folder.setExpanded(name not in collapsed)
        for item in self.rows():
            if key := _fold_key(item):  # closed until the user opens it
                item.setExpanded(self._open.get(key, False))
        self.residue_groups.reveal()
        self._filling = False
        self._masks = {}
        self.show_selection()

    @contextmanager
    def filling(self) -> Iterator[None]:
        """Rows changed within are written, not ticked."""
        was, self._filling = self._filling, True
        try:
            yield
        finally:
            self._filling = was

    # the family domains found in the chains
    def annotate(self, regions: FamilyRegions, calls: Calls) -> Callable[[], None]:
        """List *regions* under their chains; returns what stops it (when the viewer
        closes)."""
        self.annotations = Annotations(self, regions, calls)
        self.reload()
        return self.annotations.close

    def _entry(self, shown) -> QTreeWidgetItem:
        """A protein's item, with its parts."""
        top = QTreeWidgetItem([shown.name])
        top.setData(0, _PROTEIN, shown.id)
        top.setData(0, _SELECTS, "all")
        top.setData(0, eyes.EYE, visibility.structure_state(self.session, shown.id))
        top.setData(0, activity.ACTIVE,
                    parts.included_state(self.session, shown.id, parts.whole(self.session,
                                                                            shown.id)))  # fmt: skip
        top.setFlags(top.flags() & ~Qt.ItemFlag.ItemIsUserCheckable)  # its own controls
        meta = shown.structure.meta
        facts = [meta.get("title", ""), meta.get("method", "").title(),
                 f"{meta['resolution']} Å" if "resolution" in meta else "",
                 meta.get("credit", ""), ROW_TIP]  # fmt: skip
        top.setToolTip(0, "\n".join(f for f in facts if f))
        self._fill(top, shown.id, shown.structure)
        return top

    def _folder_marks(self, folder: QTreeWidgetItem) -> None:
        """A group's eye, open when all its proteins are drawn and half when some are, and its
        activity mark, read the same way."""
        name = str(folder.data(0, _FOLDER_NAME))
        drawn = [visibility.structure_state(self.session, p) for p in self._members(folder)]
        state = (eyes.ALL if drawn and all(d == eyes.ALL for d in drawn)
                 else eyes.NONE if all(d == eyes.NONE for d in drawn) else eyes.SOME)  # fmt: skip
        folder.setData(0, eyes.EYE, state)
        folder.setData(0, activity.ACTIVE, groups.included_state(self.session, name))

    def rows(self) -> list[QTreeWidgetItem]:
        """Every item: groups, proteins, parts and what is annotated."""
        out: list[QTreeWidgetItem] = []
        stack = [self.topLevelItem(i) for i in reversed(range(self.topLevelItemCount()))]
        while stack:
            item = stack.pop()
            out.append(item)
            stack.extend(item.child(k) for k in reversed(range(item.childCount())))
        return out

    def _entries(self) -> list[QTreeWidgetItem]:
        """The proteins' items."""
        return [item for item in self.rows() if _kind(item) == ""]

    def _folders(self) -> list[QTreeWidgetItem]:
        return [item for item in self.rows() if _kind(item) == FOLDER]

    def entry(self, protein: str) -> QTreeWidgetItem | None:
        """*protein*'s item, in a group or not."""
        return next((i for i in self._entries() if i.data(0, _PROTEIN) == protein), None)

    def folder(self, name: str) -> QTreeWidgetItem | None:
        """The group *name*'s item."""
        return next((i for i in self._folders() if i.data(0, _FOLDER_NAME) == name), None)

    def show_selection(self) -> None:
        """Mark the items whose atoms are all selected (highlighted) or some (bold)."""
        palette = self.palette()
        fill = palette.color(QPalette.ColorRole.Highlight)
        ink = palette.color(QPalette.ColorRole.HighlightedText)
        self._filling = True
        blocked = self.blockSignals(True)
        try:
            for item in self.rows():
                self._mark(item, fill, ink)
        finally:
            self.blockSignals(blocked)
            self._filling = False

    def _mark(self, item: QTreeWidgetItem, fill: QColor, ink: QColor) -> None:
        if _kind(item) == FOLDER:
            members = [self.session.display(p) for p in self._members(item)]
            chosen = np.concatenate([d.selected[d.active] for d in members if d is not None]
                                    or [np.zeros(0, bool)])  # fmt: skip
        else:
            chosen = self._chosen(item)
        some = bool(chosen.any())
        every = some and bool(chosen.all())
        font = item.font(0)
        font.setBold(some and not every)
        item.setFont(0, font)
        item.setBackground(0, QBrush(fill) if every else QBrush())
        left_out = activity.state_of(item) == activity.NONE
        gray = self.palette().color(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text)
        item.setForeground(0, QBrush(ink) if every else QBrush(gray) if left_out else QBrush())

    def _chosen(self, item: QTreeWidgetItem) -> np.ndarray:
        """Of the atoms a protein or part stands for, which are selected."""
        place = place_of(item)
        protein = place.record.protein if place else str(item.data(0, _PROTEIN))
        shown = self.session.display(protein)
        if shown is None or not shown.selected.any():
            return np.zeros(0, bool)
        mask = self._masks.get(id(item))
        if mask is None:
            if key_of(item):
                mask = self.residue_groups.atoms(item)
            elif place is None:
                mask = select(shown.structure, str(item.data(0, _SELECTS))) & shown.active
            else:
                mask = self._annotated(place)
            self._masks[id(item)] = mask
        return shown.selected[mask] if len(mask) else np.zeros(0, bool)

    def _annotated(self, place: Place) -> np.ndarray:
        """The atoms of a domain or region; none where its chain has changed since."""
        if self.annotations is None or not self.annotations.usable(place):
            return np.zeros(0, bool)
        return self.annotations.calls.atoms(place)

    def _members(self, folder: QTreeWidgetItem) -> list[str]:
        return groups.present(self.session, str(folder.data(0, _FOLDER_NAME)))

    def _fill(self, top: QTreeWidgetItem, protein: str, structure: Structure) -> None:
        kinds = structure.res_kind
        # residues modeled at one place (microheterogeneity) count once
        first = structure.altloc_group == np.arange(structure.n_residues)
        for c in range(structure.n_chains):
            span = structure.residues_of(c)
            polymer = int((np.isin(kinds[span], (AMINO, NUCLEIC)) & first[span]).sum())
            if polymer:
                name, segment = str(structure.chain_name[c]), str(structure.chain_segment[c])
                item = self._child(top, protein, f"Chain {chain_title(name, segment)} ({polymer})",
                                   f"{chain_word(name, segment)} and polymer", CHAIN)  # fmt: skip
                if self.annotations is not None:
                    self.annotations.fill(item, protein, structure.chain_label(c))
        self.residue_groups.fill(top, protein, structure)
        asset = self.session.store.assets.get(protein)
        guessed = set(asset.meta.get(GUESSED, "").splitlines()) if asset is not None else set()
        for residue in np.flatnonzero(kinds == LIGAND):
            chain = structure.chain_label(int(structure.chain_of[residue]))
            label = f"{structure.res_name[residue]} {chain}{structure.res_seq[residue]}"
            ligand_id = structure.residue_label(int(residue))
            if ligand_id in guessed:
                label += " ⚠"
                ligand_id += "\nBond orders guessed from the geometry"
            item = self._child(top, protein, label,
                               residue_expression(structure, int(residue)), RESIDUE)  # fmt: skip
            item.setToolTip(0, f"{ligand_id}\n{ROW_TIP}")
        for kind, title, expression in _GROUPS:
            count = int((kinds == kind).sum())
            if count:
                self._child(top, protein, f"{title} ({count})", expression, GROUP)

    def _child(self, top: QTreeWidgetItem, protein: str, text: str, selects: str, kind: str):
        item = QTreeWidgetItem([text])
        item.setData(0, _PROTEIN, protein)
        item.setData(0, _SELECTS, selects)
        item.setData(0, _PART, kind)
        item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsUserCheckable)
        atoms = self._atoms(item)
        item.setData(0, activity.ACTIVE, parts.included_state(self.session, protein, atoms))
        item.setData(0, eyes.EYE, visibility.shown_state(self.session, protein, atoms))
        item.setToolTip(0, ROW_TIP)
        top.addChild(item)
        return item

    def _atoms(self, item: QTreeWidgetItem) -> np.ndarray:
        """The atoms a part stands for, alternate locations and excluded atoms included."""
        return parts.atoms_of(self.session, str(item.data(0, _PROTEIN)),
                              str(item.data(0, _SELECTS)))  # fmt: skip

    # the marks: what a calculation reads
    def press_activity(self, item: QTreeWidgetItem) -> None:
        """*item*'s mark clicked: include what it stands for in calculations, or leave it
        out. Half included, a click includes the rest, as the eye draws the rest."""
        state = activity.state_of(item)
        if state is not None:
            self.set_active(item, state != activity.ALL)

    def set_active(self, item: QTreeWidgetItem, on: bool) -> None:
        """Include what *item* stands for in Prepare, Minimize and Dock (*on*), or leave it
        out: one undoable step, a structure's and a group's covering everything under it."""
        kind = _kind(item)
        protein = str(item.data(0, _PROTEIN))
        if kind == FOLDER:
            groups.set_included(self.session, str(item.data(0, _FOLDER_NAME)), on)
        elif _is_part(item):
            parts.set_included(self.session, protein, self._atoms(item), on, _name(item))
        elif kind == "":
            shown = self.session.display(protein)
            name = shown.name if shown is not None else protein
            parts.set_included(self.session, protein, parts.whole(self.session, protein), on,
                               name)  # fmt: skip

    # the eyes: what is drawn
    def refresh_eyes(self) -> None:
        """Read every row's eye from what the view draws now."""
        with self.filling():
            for item in self.rows():
                if eyes.state_of(item) is None:
                    continue
                if _kind(item) == FOLDER:
                    self._folder_marks(item)
                elif _is_part(item):
                    item.setData(0, eyes.EYE, visibility.shown_state(
                        self.session, str(item.data(0, _PROTEIN)), self._atoms(item)))  # fmt: skip
                else:
                    item.setData(0, eyes.EYE, visibility.structure_state(
                        self.session, str(item.data(0, _PROTEIN))))  # fmt: skip
        self.viewport().update()

    def press_eye(self, item: QTreeWidgetItem) -> None:
        """*item*'s eye clicked: draw what it stands for, or hide it."""
        state = eyes.state_of(item)
        if state is not None:
            self.show_item(item, state != eyes.ALL)

    def show_item(self, item: QTreeWidgetItem, on: bool) -> None:
        """Draw what *item* stands for (*on*) or hide it. Showing a part that was drawn in
        nothing at all draws it as its kind usually is."""
        kind = _kind(item)
        if _is_part(item):
            visibility.set_shown(self.session, str(item.data(0, _PROTEIN)), self._atoms(item), on)
        elif kind in (FOLDER, ""):
            self._ticking = True  # the list is not rebuilt under Qt's feet: the eyes follow
            try:
                if kind == FOLDER:
                    groups.set_visible(self.session, str(item.data(0, _FOLDER_NAME)), on)
                else:
                    visibility.set_structure_shown(self.session, str(item.data(0, _PROTEIN)),
                                                   on)  # fmt: skip
            finally:
                self._ticking = False
        else:
            return
        self.refresh_eyes()

    def _item_clicked(self, item: QTreeWidgetItem, _column: int) -> None:
        modifiers = QApplication.keyboardModifiers()
        if modifiers & Qt.KeyboardModifier.ShiftModifier:
            mode = ADD
        elif modifiers & Qt.KeyboardModifier.ControlModifier:
            mode = TOGGLE
        else:
            mode = SET
        self.select_item(item, mode)

    def select_item(self, item: QTreeWidgetItem, mode: str = SET) -> None:
        if _kind(item) == FOLDER:
            masks = {}
            for member in self._members(item):
                masks.update(self.session.evaluate("all", protein=member))  # shown ones only
            if masks:
                self.session.select(masks, mode)
            return
        place = place_of(item)
        protein = place.record.protein if place else item.data(0, _PROTEIN)
        shown = self.session.display(protein)
        if shown is None or not shown.visible:
            return
        if place is not None or key_of(item):
            mask = self._annotated(place) if place else self.residue_groups.atoms(item)
            if len(mask):
                self.session.select({protein: mask}, mode)
            return
        self.session.select_text(item.data(0, _SELECTS), mode, protein=protein)

    def _item_double_clicked(self, item: QTreeWidgetItem, _column: int) -> None:
        self.frame_item(item)

    def frame_item(self, item: QTreeWidgetItem) -> None:
        """Select what *item* stands for and bring it into view."""
        place = place_of(item)
        if place is not None and not len(self._annotated(place)):
            return  # its chain has changed since: there is nothing to frame
        self.select_item(item, SET)
        self.focusRequested.emit()

    def _context_menu(self, where) -> None:
        item = self.itemAt(where)
        if item is not None:
            self.menu_for(item).exec(self.viewport().mapToGlobal(where))

    def menu_for(self, item: QTreeWidgetItem) -> QMenu:
        """*item*'s menu: a protein's commands, or a part's."""
        protein = str(item.data(0, _PROTEIN))
        menu = QMenu(self)
        if _kind(item) == FOLDER:
            name = str(item.data(0, _FOLDER_NAME))
            self._eye_actions(menu, item)
            menu.addAction("Rename…", lambda: self._rename_group(name))
            menu.addAction("Ungroup", lambda: groups.ungroup(self.session, name))
        elif _kind(item) == ANNOTATION:
            if self.annotations is not None:
                self.annotations.fill_menu(menu, item)
        elif _kind(item) == RESIDUE_GROUP:
            self.residue_groups.fill_menu(menu, item)
        elif _is_part(item):
            self._eye_actions(menu, item)
            group = str(item.data(0, _PART)) == GROUP
            for title, command in (("Rename…", RENAME), ("Duplicate", DUPLICATE),
                                   ("Delete", DELETE)):  # fmt: skip
                action = menu.addAction(title, lambda c=command: self._part(item, c))
                action.setEnabled(command != RENAME or not group)
        else:
            self._eye_actions(menu, item)
            for title, signal in (("Rename…", self.renameRequested),
                                  ("Duplicate", self.duplicateRequested),
                                  ("Delete…", self.removeRequested)):  # fmt: skip
                action = menu.addAction(title, lambda s=signal: s.emit(protein))
                action.setEnabled(self._offered.get(title, False))
            self._group_menu(menu.addMenu("Group"), protein)
        return menu

    def _eye_actions(self, menu: QMenu, item: QTreeWidgetItem) -> None:
        """Show, Hide, Include and Leave Out at the head of a row's menu, so neither control
        is mouse-only."""
        state = eyes.state_of(item)
        if state is not None:
            show = menu.addAction("Show", lambda: self.show_item(item, True))
            show.setEnabled(state != eyes.ALL)
            hide = menu.addAction("Hide", lambda: self.show_item(item, False))
            hide.setEnabled(state != eyes.NONE)
        mark = activity.state_of(item)
        if mark is not None:
            include = menu.addAction("Include", lambda: self.set_active(item, True))
            include.setEnabled(mark != activity.ALL)
            leave = menu.addAction("Leave Out", lambda: self.set_active(item, False))
            leave.setEnabled(mark != activity.NONE)
        if state is not None or mark is not None:
            menu.addSeparator()

    def _group_menu(self, menu: QMenu, protein: str) -> None:
        """A protein's Group menu: into a new group or an existing one, with the other
        proteins that have atoms selected; or out of its group."""
        chosen = self._grouped_with(protein)
        menu.addAction("New Group…", lambda: self._new_group(chosen))
        own = self.session.groups.group_of(protein)
        names = [n for n in self.session.groups.names() if groups.present(self.session, n)]
        if names:
            menu.addSeparator()
        for name in names:
            action = menu.addAction(
                name.replace("&", "&&"), lambda n=name: groups.add(self.session, n, chosen)
            )
            action.setEnabled(name != own or len(chosen) > 1)
        menu.addSeparator()
        leave = menu.addAction("Remove from Group", lambda: groups.remove(self.session, chosen))
        leave.setEnabled(own is not None)

    def _grouped_with(self, protein: str) -> list[str]:
        """*protein* and every other shown protein with atoms selected, in the list's order."""
        return [d.id for d in self.session.displays
                if d.id == protein or (d.visible and d.selected.any())]  # fmt: skip

    def ask_name(self, title: str, text: str) -> str | None:
        """A name typed in a prompt; None when canceled."""
        name, ok = QInputDialog.getText(self, title, "Name:", text=text)
        return name.strip() if ok and name.strip() else None

    def _new_group(self, proteins: list[str]) -> None:
        taken, n = set(self.session.groups.names()), 1
        while f"Group {n}" in taken:
            n += 1
        name = self.ask_name("New Group", f"Group {n}")
        if name is not None:
            groups.make(self.session, name, proteins)

    def _rename_group(self, old: str) -> None:
        name = self.ask_name("Rename Group", old)
        if name is None or name == old:
            return
        folder = self.folder(old)
        folded = folder is not None and not folder.isExpanded()
        name = self.session.groups.free_name(name)
        if groups.rename(self.session, old, name) and folded:
            renamed = self.folder(name)
            if renamed is not None:
                renamed.setExpanded(False)

    def group_place(self, place: Place) -> None:
        """Make a residue group of an annotated region or domain, which stays as it is."""
        shown = self.session.display(place.record.protein)
        if shown is not None:
            residues = np.unique(shown.structure.residue_of[self._annotated(place)])
            name = place.region.title if place.region else place.record.title
            new_group(self, self.session, {shown.id: residues}, name)

    def _part(self, item: QTreeWidgetItem, command: str) -> None:
        self.partRequested.emit(command, str(item.data(0, _PROTEIN)), str(item.data(0, _SELECTS)),
                                _name(item), str(item.data(0, _PART)))  # fmt: skip

    def offer(self, *, rename: bool, duplicate: bool, delete: bool) -> None:
        """Which of a structure's commands its menu offers (the host carries them out)."""
        self._offered = {"Rename…": rename, "Duplicate": duplicate, "Delete…": delete}

    # dragging a protein into a group, or out of one
    def _eye_at(self, event) -> QTreeWidgetItem | None:
        """The row whose eye a left button pressed, if it did."""
        where = event.position().toPoint()
        item = self.itemAt(where)
        if item is None or event.button() != Qt.MouseButton.LeftButton:
            return None
        return item if self._delegate.on_eye(self, self.indexFromItem(item), where) else None

    def _activity_at(self, event) -> QTreeWidgetItem | None:
        """The row whose activity mark a left button pressed, if it did."""
        where = event.position().toPoint()
        item = self.itemAt(where)
        if item is None or event.button() != Qt.MouseButton.LeftButton:
            return None
        index = self.indexFromItem(item)
        return item if self._delegate.on_activity(self, index, where) else None

    def _swatch_at(self, event) -> QTreeWidgetItem | None:
        """The annotation or residue group whose swatch a left button pressed, if it did."""
        where = event.position().toPoint()
        item = self.itemAt(where)
        if item is None or event.button() != Qt.MouseButton.LeftButton:
            return None
        if _kind(item) not in (ANNOTATION, RESIDUE_GROUP) or not self._delegate.on_swatch(
            self, self.indexFromItem(item), where
        ):
            return None
        return item

    def mouseDoubleClickEvent(self, event) -> None:
        if (self._swatch_at(event) is not None or self._eye_at(event) is not None
                or self._activity_at(event) is not None):  # fmt: skip
            self.mousePressEvent(event)  # two quick clicks: on and off again
        else:
            super().mouseDoubleClickEvent(event)

    def mousePressEvent(self, event) -> None:
        eye = self._eye_at(event)
        if eye is not None:
            self._swatch_pressed = True  # its release selects nothing either
            self._pressed = None
            # applied once Qt is out of the press, since showing a structure reloads the list
            QTimer.singleShot(0, lambda: self.press_eye(eye))
            event.accept()
            return
        mark = self._activity_at(event)
        if mark is not None:
            self._swatch_pressed = True  # its release selects nothing either
            self._pressed = None
            # applied once Qt is out of the press, since the edit reloads the list
            QTimer.singleShot(0, lambda: self.press_activity(mark))
            event.accept()
            return
        pressed = self._swatch_at(event)
        self._swatch_pressed = pressed is not None
        if pressed is not None:
            self._pressed = None
            if key_of(pressed):
                self.residue_groups.press(pressed)
            elif self.annotations is not None:
                self.annotations.press(pressed)
            event.accept()
            return
        item = self.itemAt(event.position().toPoint())
        on_protein = (
            item is not None and _kind(item) == "" and event.button() == Qt.MouseButton.LeftButton
        )
        self._pressed = (
            (event.position().toPoint(), str(item.data(0, _PROTEIN))) if on_protein else None
        )
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:
        if self._pressed is not None and event.buttons() & Qt.MouseButton.LeftButton:
            start, protein = self._pressed
            if (
                event.position().toPoint() - start
            ).manhattanLength() >= QApplication.startDragDistance():
                self._pressed = None
                drag = QDrag(self)
                data = QMimeData()
                data.setData(DRAGGED, protein.encode())
                drag.setMimeData(data)
                drag.exec(Qt.DropAction.MoveAction)
                return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event) -> None:
        self._pressed = None
        if self._swatch_pressed:
            self._swatch_pressed = False
            event.accept()
            return
        super().mouseReleaseEvent(event)

    def dragEnterEvent(self, event) -> None:
        if event.mimeData().hasFormat(DRAGGED):
            event.acceptProposedAction()
        else:
            event.ignore()

    def dragMoveEvent(self, event) -> None:
        if event.mimeData().hasFormat(DRAGGED):
            event.acceptProposedAction()
        else:
            event.ignore()

    def dropEvent(self, event) -> None:
        if not event.mimeData().hasFormat(DRAGGED):
            event.ignore()
            return
        protein = bytes(event.mimeData().data(DRAGGED).data()).decode()
        event.acceptProposedAction()
        name = self.group_at(self.itemAt(event.position().toPoint()))
        QTimer.singleShot(0, lambda: self._move(protein, name))  # out of Qt's drop first

    def group_at(self, item: QTreeWidgetItem | None) -> str | None:
        """The group a drop on *item* moves a protein into: the group item's own, or the
        group of the protein the item belongs to; None (no group) for empty space."""
        if item is None:
            return None
        if _kind(item) == FOLDER:
            return str(item.data(0, _FOLDER_NAME))
        place = place_of(item)
        protein = place.record.protein if place else str(item.data(0, _PROTEIN))
        return self.session.groups.group_of(protein)

    def move_to(self, protein: str, item: QTreeWidgetItem | None) -> None:
        """Move *protein*, dropped on *item*, into that item's group or out of any."""
        self._move(protein, self.group_at(item))

    def _move(self, protein: str, name: str | None) -> None:
        if self.session.display(protein) is None or name == self.session.groups.group_of(protein):
            return
        if name is None:
            groups.remove(self.session, [protein])
        else:
            groups.add(self.session, name, [protein])

    def keyPressEvent(self, event) -> None:
        if event.matches(QKeySequence.StandardKey.SelectAll) or event.matches(
            QKeySequence.StandardKey.Copy
        ):
            event.ignore()  # the viewer's: select every atom, copy the selection
            return
        item = self.currentItem()
        if item is not None and _kind(item) == ANNOTATION:
            if event.key() == Qt.Key.Key_Space and self.annotations is not None:
                self.annotations.press(item)
            elif event.key() not in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
                super().keyPressEvent(event)
            return  # what was found is not deleted by hand: the chain's own row is
        if item is not None and key_of(item) and event.key() == Qt.Key.Key_Space:
            self.residue_groups.press(item)
            return
        if item is not None and event.key() in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace):
            if _kind(item) == FOLDER:
                pass  # a group holds proteins: Ungroup, from its menu, never deletes them
            elif key_of(item):
                self.residue_groups.delete(item)  # the group, never its atoms
            elif _is_part(item):
                self._part(item, DELETE)
            else:
                self.removeRequested.emit(str(item.data(0, _PROTEIN)))
            return
        super().keyPressEvent(event)

    def changeEvent(self, event) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange:
            self.show_selection()  # the highlight's colors, light or dark
            if self.annotations is not None:
                self.annotations.refresh()  # a domain's swatch is in the text's color


def _kind(item: QTreeWidgetItem) -> str:
    """CHAIN, RESIDUE or GROUP for a part, FOLDER for a group of proteins, ANNOTATION for a
    domain or region found in a chain, RESIDUE_GROUP for one the user made, "" for a protein."""
    if place_of(item) is not None:
        return ANNOTATION
    if key_of(item):
        return RESIDUE_GROUP
    kind = item.data(0, _PART)
    return str(kind) if kind else ""


def _fold_key(item: QTreeWidgetItem) -> tuple:
    """What a row with domains or regions under it goes by when the list is filled again; empty
    for any other row."""
    if not item.childCount():
        return ()
    place = place_of(item)
    if place is not None:
        return place.key
    if _kind(item) == CHAIN:
        return (str(item.data(0, _PROTEIN)), str(item.data(0, _SELECTS)))
    return ()


def _is_part(item: QTreeWidgetItem) -> bool:
    return _kind(item) in (CHAIN, RESIDUE, GROUP)


def _name(item: QTreeWidgetItem) -> str:
    """A part as an undo step names it: ``JZ4 A201``, ``waters``, ``chain A``."""
    text = item.text(0).removesuffix(" ⚠")
    kind = str(item.data(0, _PART))
    if kind == RESIDUE:
        return text
    head = text.rsplit(" (", 1)[0]
    return head.lower() if kind == GROUP else "chain " + head.removeprefix("Chain ")
