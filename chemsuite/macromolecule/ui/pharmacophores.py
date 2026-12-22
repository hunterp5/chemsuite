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
with, the weight, whether it is optional, whether its direction is asked for, and what the
feature was made from. A row's check box in the first column shows or hides it in the pocket —
the whole hypothesis, or one feature of it — and selecting rows lights them up in 3D.

A feature is **edited here**: double-click its name, type, tolerance or weight, or tick
Optional or Direction. A type is shown by its MOE abbreviation (Acc, Don, Hyd, Ani, Cat, Aro,
Met, XB; Acc2, Don2, PiN, XB2 for a projected one), its name in the tooltip, since the names
are too long for a docked pane. One edit replaces one feature, so what is hidden and what is
lit keep naming the same features; only a removal moves the ones above it, which the store
brings down with it. The panel changes nothing itself: it is told who to ask (*show*,
*show_feature*, *remove*, *lit*, *set_feature*, *add_feature*, *remove_feature*, *rename*,
*build*, *annotate*), so it knows nothing of the table, the tools or the engine. Placing
features on a ligand's annotation points happens in the viewer; *annotate* turns those points
on and off.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import replace

from PySide6.QtCore import QModelIndex, Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QMenu,
    QPushButton,
    QStyledItemDelegate,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.core.wording import plural
from chemsuite.macromolecule.workspace.pharmacophores import Kept
from chemsuite.pharmacophore.model import (
    ANGLE,
    ANY_DIRECTION,
    DIRECTED,
    NAMES,
    PROJECTABLE,
    SHORT,
    SHORT_PROJECTED,
    TYPES,
    Feature,
)

#: the tool that reopens this panel with the document
TOOL_ID = "protein-pharmacophores"
HEADERS = ("Pharmacophore", "Type", "Tolerance Å", "Weight", "Optional", "Direction", "From")
#: the columns, in that order
NAME, TYPE, TOLERANCE, WEIGHT, OPTIONAL, DIRECTION, ORIGIN = range(len(HEADERS))
#: the ones an editor opens on
EDITED = (NAME, TYPE, TOLERANCE, WEIGHT)
#: how far a tolerance or a weight may be set by hand
TOLERANCE_RANGE = (0.1, 5.0)
WEIGHT_RANGE = (0.1, 5.0)
#: a row holds (hypothesis id, feature index), the index :data:`WHOLE` on a hypothesis's own row
ROW = Qt.ItemDataRole.UserRole
#: the exclusion volumes, as the look module numbers them
EXCLUSIONS = -1
WHOLE = -2
#: every type a feature can be given in the Type column: the plain ones, then the projected
CHOICES = tuple((kind, False) for kind in TYPES) + tuple((kind, True) for kind in PROJECTABLE)
#: a projected type, by the abbreviation its choice carries (a plain one carries its own code)
PROJECTED_BY_SHORT = {name: kind for kind, name in SHORT_PROJECTED.items()}


def short(kind: str, projected: bool) -> str:
    return SHORT_PROJECTED[kind] if projected else SHORT[kind]


def full(kind: str, projected: bool) -> str:
    return f"Projected {NAMES[kind]}" if projected else NAMES[kind]


class _FeatureDelegate(QStyledItemDelegate):
    """A feature's name, type, tolerance or weight, edited in its own cell."""

    def __init__(self, panel: PharmacophorePanel) -> None:
        super().__init__(panel)
        self.panel = panel

    def createEditor(self, parent: QWidget, option, index: QModelIndex) -> QWidget | None:
        found = self.panel.feature_at(index)
        column = index.column()
        if found is None:  # a hypothesis's own row: its name, and nothing else
            return QLineEdit(parent) if self.panel.names(index) else None
        _feature, _id, _at = found
        if column == TYPE:
            box = QComboBox(parent)
            feature = found[0]
            for kind, projected in CHOICES:
                if projected and feature.vector is None:
                    continue  # nothing to project along
                box.addItem(short(kind, projected), short(kind, True) if projected else kind)
                box.setItemData(box.count() - 1, full(kind, projected),
                                Qt.ItemDataRole.ToolTipRole)  # fmt: skip
            return box
        if column in (TOLERANCE, WEIGHT):
            spin = QDoubleSpinBox(parent)
            spin.setRange(*(TOLERANCE_RANGE if column == TOLERANCE else WEIGHT_RANGE))
            spin.setDecimals(1 if column == TOLERANCE else 2)
            spin.setSingleStep(0.1 if column == TOLERANCE else 0.25)
            spin.setSuffix(" Å" if column == TOLERANCE else "")
            return spin
        if column == NAME:
            return QLineEdit(parent)
        return None

    def setEditorData(self, editor: QWidget, index: QModelIndex) -> None:
        found = self.panel.feature_at(index)
        if isinstance(editor, QLineEdit):
            # the feature's own label, never the row's text, which falls back to "Acceptor 1"
            editor.setText(self.panel.label_at(index))
            return
        if found is None:
            return
        feature, _id, _at = found
        if isinstance(editor, QComboBox):
            data = feature.short if feature.projected else feature.kind
            editor.setCurrentIndex(max(editor.findData(data), 0))
        elif isinstance(editor, QDoubleSpinBox):
            value = feature.tolerance if index.column() == TOLERANCE else feature.weight
            editor.setValue(float(value))

    def setModelData(self, editor: QWidget, model, index: QModelIndex) -> None:
        if isinstance(editor, QLineEdit):
            self.panel.set_label(index, editor.text().strip())
        elif isinstance(editor, QComboBox):
            data = str(editor.currentData())
            projected = data in PROJECTED_BY_SHORT
            self.panel.set_kind(index, PROJECTED_BY_SHORT.get(data, data), projected)
        elif isinstance(editor, QDoubleSpinBox):
            self.panel.set_number(index, editor.value())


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
        set_feature: Callable[[str, int, Feature], None] | None = None,
        add_feature: Callable[[str, str], None] | None = None,
        remove_feature: Callable[[str, int], None] | None = None,
        rename: Callable[[str, str], None] | None = None,
        build: Callable[[], None] | None = None,
        annotate: Callable[[bool], None] | None = None,
    ) -> None:
        super().__init__()
        self.kept: tuple[Kept, ...] = ()
        self._show = show
        self._show_feature = show_feature
        self._remove = remove
        self._lit = lit
        self._set_feature = set_feature
        self._add_feature = add_feature
        self._remove_feature = remove_feature
        self._rename = rename
        self._build = build
        self._annotate = annotate
        self._can_add = False  # something is picked in the viewer to put a feature on
        self._filling = False
        self._ticking = False  # Qt is inside a ticked item: the rows already show the change
        self.rows = QTreeWidget()
        self.rows.setHeaderLabels(list(HEADERS))
        self.rows.setUniformRowHeights(True)
        self.rows.setAlternatingRowColors(True)
        self.rows.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        header = self.rows.header()
        header.setStretchLastSection(False)
        for column in range(len(HEADERS)):
            header.setSectionResizeMode(column, QHeaderView.ResizeMode.ResizeToContents)
        # the two text columns stretch and elide, so seven columns still fit a docked panel
        header.setSectionResizeMode(NAME, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(ORIGIN, QHeaderView.ResizeMode.Stretch)
        header.setMinimumSectionSize(24)
        self.rows.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked
                                  | QAbstractItemView.EditTrigger.SelectedClicked)  # fmt: skip
        delegate = _FeatureDelegate(self)
        for column in EDITED:
            self.rows.setItemDelegateForColumn(column, delegate)
        self.rows.itemChanged.connect(self._ticked)
        self.rows.itemSelectionChanged.connect(self._selected)
        self.build = QPushButton("Build…")
        self.build.setToolTip(
            "Build a whole pharmacophore from the ligand in the pocket: what it does there, "
            "everything it could do, or only the part of it picked."
        )
        self.build.setEnabled(build is not None)
        self.build.clicked.connect(self.build_chosen)
        self.annotating = QPushButton("Show Points")
        self.annotating.setCheckable(True)
        self.annotating.setChecked(True)
        self.annotating.setToolTip(
            "Show every visible ligand's annotation points: click one to add its feature to "
            "the chosen pharmacophore, or to a new one. Points out from a ligand are projected "
            "features, where a partner atom would sit. Hold Shift or Ctrl to select the atom "
            "under a point instead."
        )
        self.annotating.toggled.connect(self._annotating)
        self.add = QPushButton("Add Feature")
        self.add.setToolTip("Put a feature of this type where the viewer's selection is.")
        self.add.setEnabled(False)
        self.kinds = QMenu(self.add)
        self.kinds.setToolTipsVisible(True)
        for kind in TYPES:
            action = self.kinds.addAction(SHORT[kind])
            action.setToolTip(NAMES[kind])
            action.triggered.connect(lambda _checked=False, kind=kind: self.add_chosen(kind))
        self.add.setMenu(self.kinds)
        self.remove = QPushButton("Remove")
        self.remove.setToolTip(
            "Forget the chosen features, or a whole pharmacophore when its own row is chosen "
            "(what it was built from stays)."
        )
        self.remove.setEnabled(False)
        self.remove.clicked.connect(self.remove_chosen)
        footer = QHBoxLayout()
        footer.addWidget(self.build)
        footer.addWidget(self.annotating)
        footer.addWidget(self.add)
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
            texts = ["", "", "", "", "", "", f"{where} · {counted}"]
            texts[NAME] = one.name
            parent = _row(texts, (one.id, WHOLE), one.visible)
            parent.setFlags(parent.flags() | Qt.ItemFlag.ItemIsEditable)  # its name
            parent.setToolTip(NAME, "Double-click to rename.")
            for index, feature in enumerate(one.hypothesis.features):
                child = _row(_texts(feature, index), (one.id, index), one.shows(index))
                child.setFlags(child.flags() | Qt.ItemFlag.ItemIsEditable)
                _tick(child, OPTIONAL, feature.optional)
                if feature.direction is not None and not feature.projected:
                    _tick(child, DIRECTION, feature.directed)
                child.setToolTip(NAME, "Double-click to rename.")
                child.setToolTip(TYPE, f"{feature.name}. Double-click to choose another type.")
                child.setToolTip(OPTIONAL, "An optional feature a match need not meet.")
                child.setToolTip(
                    DIRECTION,
                    "Whether a match has to follow the direction (the cone in the pocket).",
                )
                parent.addChild(child)
            walls = len(one.hypothesis.exclusions)
            if walls:
                texts = ["", "", "", "", "", "", "the receptor"]
                texts[NAME] = plural(walls, "exclusion volume")
                parent.addChild(_row(texts, (one.id, EXCLUSIONS), True, tick=False))
            self.rows.addTopLevelItem(parent)
            parent.setExpanded(len(self.kept) == 1)
        self._filling = False
        if self._pending:
            chosen = {(self._pending, WHOLE)}
            self._pending = ""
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

    # -- editing ------------------------------------------------------------------------------
    def feature_at(self, index: QModelIndex) -> tuple[Feature, str, int] | None:
        """The feature the row at *index* stands for, with its hypothesis and its place, or
        None where the row is not a feature's (a hypothesis's own row, or its walls)."""
        pair = self._pair(index)
        if pair is None:
            return None
        id, at = pair
        kept = self._kept(id)
        if kept is None or not 0 <= at < len(kept.hypothesis.features):
            return None
        return kept.hypothesis.features[at], id, at

    def names(self, index: QModelIndex) -> bool:
        """Whether *index* is the name of a hypothesis's own row."""
        pair = self._pair(index)
        return pair is not None and pair[1] == WHOLE and index.column() == NAME

    def label_at(self, index: QModelIndex) -> str:
        """What an editor on the name column opens with: the name or label as it is kept, never
        the row's text, which falls back to a type and a number."""
        found = self.feature_at(index)
        if found is not None:
            return found[0].label
        pair = self._pair(index)
        return "" if pair is None else self._name(pair[0])

    def set_label(self, index: QModelIndex, text: str) -> None:
        found = self.feature_at(index)
        if found is None:
            pair = self._pair(index)
            if pair is None or pair[1] != WHOLE or self._rename is None:
                return
            rename, id = self._rename, pair[0]
            self._told(lambda: rename(id, text))
            item = self.rows.itemFromIndex(index)
            if item is not None:
                self._filling = True
                item.setText(NAME, text or self._name(id))
                self._filling = False
            self.titleChanged.emit(self.title())
            return
        feature, id, at = found
        self._changed(id, at, replace(feature, label=text))

    def set_kind(self, index: QModelIndex, kind: str, projected: bool = False) -> None:
        found = self.feature_at(index)
        if found is None or kind not in NAMES:
            return
        feature, id, at = found
        if projected and (kind not in PROJECTABLE or feature.vector is None):
            return
        # back onto the atom it was projected from, and out again to where the partner sits
        # if that is asked: the direction is kept both ways
        feature = feature.projecting(False)
        if projected:
            self._changed(id, at, replace(feature, kind=kind).projecting(True))
            return
        directed = kind in DIRECTED and feature.direction is not None
        # the new type's own cone, still switched off where it was
        asked = feature.direction is None or feature.directed
        angle = ANGLE.get(kind, 45.0) + (0.0 if asked else ANY_DIRECTION)
        self._changed(id, at, replace(
            feature,
            kind=kind,
            direction=feature.direction if directed else None,
            angle=angle,
        ))  # fmt: skip

    def set_number(self, index: QModelIndex, value: float) -> None:
        found = self.feature_at(index)
        if found is None:
            return
        feature, id, at = found
        if index.column() == TOLERANCE:
            self._changed(id, at, replace(feature, tolerance=float(value)))
        else:
            self._changed(id, at, replace(feature, weight=float(value)))

    def _changed(self, id: str, at: int, feature: Feature) -> None:
        """Hand one edited feature over and show it, without letting the store's answer rebuild
        the rows while Qt is still inside the cell."""
        if self._set_feature is None:
            return
        set_feature = self._set_feature
        self._told(lambda: set_feature(id, at, feature))
        item = self._item(id, at)
        if item is None:
            return
        self._filling = True
        for column, text in enumerate(_texts(feature, at)):
            if column != ORIGIN:
                item.setText(column, text)
        _tick(item, OPTIONAL, feature.optional)
        item.setToolTip(TYPE, f"{feature.name}. Double-click to choose another type.")
        if feature.direction is None or feature.projected:
            item.setData(DIRECTION, Qt.ItemDataRole.CheckStateRole, None)
        else:
            _tick(item, DIRECTION, feature.directed)
        self._filling = False

    def _told(self, ask: Callable[[], None]) -> None:
        """Ask for a change, with the rows marked as already showing it."""
        self._ticking = True
        try:
            ask()
        finally:
            self._ticking = False

    def add_chosen(self, kind: str) -> bool:
        """Add a feature of *kind* to the one chosen pharmacophore (the Add Feature menu)."""
        ids = self.ids()
        if len(ids) != 1 or self._add_feature is None or not self._can_add:
            return False
        self._add_feature(ids[0], kind)
        return True

    def build_chosen(self) -> None:
        """Build… : a whole pharmacophore at once, in a dialog."""
        if self._build is not None:
            self._build()

    def _annotating(self, on: bool) -> None:
        if self._annotate is not None:
            self._annotate(on)

    def set_annotating(self, on: bool) -> None:
        """Whether the annotation points are shown, without asking anyone (a restored
        panel)."""
        self.annotating.blockSignals(True)
        self.annotating.setChecked(on)
        self.annotating.blockSignals(False)

    def choose(self, id: str) -> None:
        """Make the pharmacophore *id* the one chosen (a feature was placed on a new one)."""
        self.rows.clearSelection()
        item = self._item(id, WHOLE)
        if item is not None:
            item.setSelected(True)
            item.setExpanded(True)
            self.rows.setCurrentItem(item)
        else:  # not listed yet: chosen once the store's change has filled the rows
            self._pending = id

    _pending = ""

    def set_add_enabled(self, on: bool) -> None:
        """Whether there is anything picked in the viewer to put a feature on."""
        self._can_add = on
        self.add.setEnabled(on and len(self.ids()) == 1 and self._add_feature is not None)

    # -- the workbench ------------------------------------------------------------------------
    def _ticked(self, item: QTreeWidgetItem, column: int) -> None:
        if self._filling or column not in (NAME, OPTIONAL, DIRECTION):
            return
        pair = item.data(0, ROW)
        if not isinstance(pair, tuple):
            return
        id, index = pair
        on = item.checkState(column) == Qt.CheckState.Checked
        if column == NAME:
            self._told(lambda: self._shown(id, index, on))
            return
        found = self._kept(id)
        features = () if found is None else found.hypothesis.features
        if not 0 <= index < len(features):
            return
        feature = features[index]
        if column == OPTIONAL:
            self._changed(id, index, replace(feature, optional=on))
        elif feature.direction is not None and not feature.projected:
            self._changed(id, index, _switched(feature, on))

    def _shown(self, id: str, index: int, on: bool) -> None:
        if index == WHOLE and self._show is not None:
            self._show(id, on)
        elif index >= 0 and self._show_feature is not None:
            self._show_feature(id, index, on)

    def _pair(self, index: QModelIndex) -> tuple[str, int] | None:
        item = self.rows.itemFromIndex(index)
        pair = None if item is None else item.data(0, ROW)
        return pair if isinstance(pair, tuple) else None

    def _kept(self, id: str) -> Kept | None:
        return next((one for one in self.kept if one.id == id), None)

    def _name(self, id: str) -> str:
        kept = self._kept(id)
        return "" if kept is None else kept.name

    def _item(self, id: str, at: int) -> QTreeWidgetItem | None:
        for item in self._every_row():
            if item.data(0, ROW) == (id, at):
                return item
        return None

    def _selected(self) -> None:
        chosen = self.chosen()
        removable = [pair for pair in chosen if pair[1] != EXCLUSIONS]
        self.remove.setEnabled(bool(removable) and self._remove is not None)
        self.add.setEnabled(
            self._can_add and len(self.ids()) == 1 and self._add_feature is not None
        )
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
        """Ask for what is chosen to be forgotten: whole pharmacophores where their own rows
        are chosen, else the features (highest index first, since removing one brings the ones
        above it down). Returns the pharmacophores forgotten whole."""
        chosen = self.chosen()
        # removing a feature brings the ones above it down, so a selection kept across the
        # refill would name other features than the ones that were chosen
        self.rows.clearSelection()
        whole = list(dict.fromkeys(id for id, index in chosen if index == WHOLE))
        if self._remove is not None:
            for id in whole:
                self._remove(id)
        features = sorted(
            ((id, index) for id, index in chosen if index >= 0 and id not in whole),
            reverse=True,
        )
        if self._remove_feature is not None:
            for id, index in features:
                self._remove_feature(id, index)
        return whole

    def state(self) -> dict:
        return {"annotate": self.annotating.isChecked()}

    def close_panel(self) -> None:
        self._show = None
        self._show_feature = None
        self._remove = None
        self._lit = None
        self._set_feature = None
        self._add_feature = None
        self._remove_feature = None
        self._rename = None
        self._build = None
        self._annotate = None


def _row(
    texts: Sequence[str], pair: tuple[str, int], on: bool, *, tick: bool = True
) -> QTreeWidgetItem:
    item = QTreeWidgetItem(list(texts))
    item.setData(0, ROW, pair)
    if tick:
        state = Qt.CheckState.Checked if on else Qt.CheckState.Unchecked
        item.setCheckState(0, state)
    return item


def _switched(feature: Feature, on: bool) -> Feature:
    """*feature* with its direction asked for, or not. The cone it was given is kept across the
    switch — a hydroxyl's hydrogen sweeps a wide one and a hinge acceptor a narrow one — so
    switching it off and on again asks for exactly what was asked before."""
    cone = feature.angle - ANY_DIRECTION if feature.angle > ANY_DIRECTION else feature.angle
    if not 0.0 < cone < ANY_DIRECTION:
        cone = ANGLE.get(feature.kind, 45.0)
    return replace(feature, angle=cone if on else cone + ANY_DIRECTION)


def _tick(item: QTreeWidgetItem, column: int, on: bool) -> None:
    item.setCheckState(column, Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)


def _texts(feature: Feature, index: int) -> list[str]:
    """One feature's cells; Optional and Direction are check boxes, so they carry no text."""
    texts = ["", "", "", "", "", "", feature.origin]
    # perception labels a feature with its own type, which the Type column already says
    said = ("", NAMES[feature.kind], feature.name, feature.short)
    texts[NAME] = feature.label if feature.label not in said else f"Feature {index + 1}"
    texts[TYPE] = feature.short
    texts[TOLERANCE] = f"{feature.tolerance:.1f}"
    texts[WEIGHT] = f"{feature.weight:.2f}"
    return texts
