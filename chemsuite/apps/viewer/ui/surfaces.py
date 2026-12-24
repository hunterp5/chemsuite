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
"""The Surfaces pane: every surface of the document's proteins, listed under its protein.

A row's box shows or hides its surface; a protein's box, all of its surfaces. New makes one of a
whole protein, a chain, the selection, a ligand's pocket or what lies near the selection. The
settings under the list are the chosen rows' (the first one's are shown), and choosing a
protein's row chooses its surfaces.
Choosing rows does not select their atoms: a selection tints a surface, and would hide the
color being chosen; Select Atoms in the right-click menu does.

The legend under Color says what the first chosen surface's colors mean; clicking one of them
changes it, on the chosen surfaces colored the same way.

The pane works on the session's surfaces (:mod:`chemsuite.apps.viewer.workspace.surfaces`)
and only on them, so it can stay open while the viewer closes.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import replace
from typing import Any

import numpy as np
from PySide6.QtCore import QItemSelectionModel, QPoint, Qt
from PySide6.QtGui import QAction, QColor, QIcon, QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView,
    QColorDialog,
    QComboBox,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QMenu,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.viewer.look import colors, legend, skin, surface
from chemsuite.apps.viewer.workspace import surfaces as made
from chemsuite.apps.viewer.workspace.session import SET, WorkbenchSession
from chemsuite.apps.viewer.workspace.surfaces import SurfaceRecord
from chemsuite.ui.widgets.panel import ToolPanel

from .pane_layout import fill_pane
from .regions import swatch
from .section import FoldingSection
from .surface_legend import SurfaceLegend

TOOL_ID = "protein-surfaces"
_KEEP = QItemSelectionModel.SelectionFlag.NoUpdate
HEADERS = ("Surface", "Color")
#: a surface row's key, or a protein row's id, in the first cell
KEY, PROTEIN = Qt.ItemDataRole.UserRole, Qt.ItemDataRole.UserRole + 1
KIND_TIPS = {
    surface.SES: "The surface a water-sized probe rolling over the atoms cannot pass "
    "(Connolly's molecular surface)",
    surface.SAS: "Where the probe's center can go: the atoms grown by the probe's radius",
    surface.VDW: "The atoms' van der Waals spheres",
    surface.BLOB: "A smooth Gaussian skin over the atoms (fast, and how older sessions drew)",
}
QUALITY_TITLES = {"coarse": "Coarse", "normal": "Normal", "fine": "Fine",
                  "very fine": "Very Fine", "ultra": "Ultra"}  # fmt: skip
SMOOTHING_TITLES = {"off": "Off", "low": "Low", "high": "High"}
COLOR_TITLES = {
    **colors.SCHEMES,
    skin.ELECTROSTATICS: "Electrostatics",
    skin.FLAT: "Single Color…",
}


class SurfacesPanel(ToolPanel):
    tool_id = TOOL_ID

    def __init__(
        self,
        session: WorkbenchSession,
        frame: Callable[[np.ndarray], None] | None = None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.session = session
        self.surfaces = session.surfaces
        self._frame = frame
        self._filling = False

        self.rows = QTreeWidget()
        self.rows.setHeaderLabels(list(HEADERS))
        self.rows.setUniformRowHeights(True)
        self.rows.setAlternatingRowColors(True)
        self.rows.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.rows.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        header = self.rows.header()
        header.setStretchLastSection(False)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        self.rows.itemChanged.connect(self._item_changed)
        self.rows.itemSelectionChanged.connect(self._chosen_changed)
        self.rows.itemDoubleClicked.connect(lambda _item, _column: self.frame())
        self.rows.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.rows.customContextMenuRequested.connect(self._menu)

        self.new = QPushButton("New")
        self.new.setToolTip("Make a surface, looking as the last one made or changed")
        self.making = QMenu(self.new)
        self.making.setToolTipsVisible(True)
        self.making.aboutToShow.connect(self.fill_new)
        self.new.setMenu(self.making)
        self.fill_new()
        self.duplicate_button = QPushButton("Duplicate")
        self.duplicate_button.setToolTip("Copy the chosen surfaces, to show another way")
        self.duplicate_button.clicked.connect(self.duplicate)
        self.remove_button = QPushButton("Remove")
        self.remove_button.setToolTip("Remove the chosen surfaces")
        self.remove_button.clicked.connect(self.remove)
        buttons = QHBoxLayout()
        buttons.addWidget(self.new)
        buttons.addWidget(self.duplicate_button)
        buttons.addStretch(1)
        buttons.addWidget(self.remove_button)

        self.rename_action = self._action("Rename", QKeySequence(Qt.Key.Key_F2), self.rename)
        self.remove_action = self._action("Remove", QKeySequence.StandardKey.Delete, self.remove)

        self.color = _combo(COLOR_TITLES.items())
        self.legend = SurfaceLegend()
        self.legend.picked.connect(self._recolor)
        self.reset_button = QPushButton("Reset")
        self.reset_button.setToolTip("Go back to the usual colors")
        self.reset_button.clicked.connect(self.reset_colors)
        color = QWidget()
        beside = QHBoxLayout(color)
        beside.setContentsMargins(0, 0, 0, 0)
        beside.setSpacing(4)
        beside.addWidget(self.color, 1)
        beside.addWidget(self.reset_button)
        self.style_ = _combo(skin.STYLES.items())
        self.transparency = _combo((v, f"{v:.0%}" if v else "Opaque") for v in skin.TRANSPARENCIES)
        self.kind = _combo(surface.KINDS.items(), KIND_TIPS)
        self.probe = _combo((p, f"{p:g} Å") for p in surface.PROBES)
        self.quality = _combo(QUALITY_TITLES.items())
        self.smoothing = _combo(SMOOTHING_TITLES.items())
        self.reach = _combo((r, f"{r:g} Å") for r in skin.REACHES)
        self.color.activated.connect(lambda _i: self._color_chosen())
        self.style_.activated.connect(lambda _i: self.change(style=self.style_.currentData()))
        self.transparency.activated.connect(
            lambda _i: self.change(transparency=self.transparency.currentData())
        )
        self.reach.activated.connect(lambda _i: self.change(reach=self.reach.currentData()))
        for name, combo in (("kind", self.kind), ("probe", self.probe),
                            ("quality", self.quality), ("smoothing", self.smoothing)):  # fmt: skip
            combo.activated.connect(
                lambda _i, n=name, c=combo: self.change_options(**{n: c.currentData()})
            )

        look = _form(
            ("Color", color, "By Electrostatics: the Coulomb potential 1.4 Å above the "
             "surface, from Amber charges for the protonation states the hydrogens show"),
            ("Style", self.style_, "Filled, as a wire frame, or as dots"),
            ("Transparency", self.transparency, "How see-through the surface is"),
        )  # fmt: skip
        look.insertRow(1, self.legend)
        self.more = FoldingSection("More Options", "How the surface is made")
        self.more.inside.addLayout(_form(
            ("Kind", self.kind, "What the surface is"),
            ("Probe Radius", self.probe, "The solvent probe's radius (water: 1.4 Å)"),
            ("Quality", self.quality, "How finely the surface is made"),
            ("Smoothing", self.smoothing, "How far steps in the surface are evened out"),
            ("Distance", self.reach, "How far a pocket's surface reaches around it"),
        ))  # fmt: skip
        self.more.unfold(False)
        self.settings = QWidget()
        inside = QVBoxLayout(self.settings)
        inside.setContentsMargins(0, 4, 0, 0)
        inside.setSpacing(4)
        inside.addLayout(look)
        inside.addWidget(self.more)

        fill_pane(self, self.rows, buttons, self.settings)
        self._stops = [
            self.surfaces.changed.connect(lambda _key: self.fill()),
            session.proteinsChanged.connect(self.fill),
        ]
        self.fill()

    def title(self) -> str:
        return "Surfaces"

    def _action(self, title: str, shortcut, run: Callable[[], object]) -> QAction:
        action = QAction(title, self.rows)
        action.setShortcut(shortcut)
        action.setShortcutContext(Qt.ShortcutContext.WidgetShortcut)
        action.triggered.connect(lambda _checked=False: run())
        self.rows.addAction(action)
        return action

    # -- the list -------------------------------------------------------------------------------
    def fill(self) -> None:
        """Bring the rows up to date. They are made again only when surfaces came or went: Qt
        may be inside a row just ticked."""
        wanted = [(d.id, [r.key for r in self.surfaces.of(d.id)]) for d in self.session.displays]
        wanted = [(protein, keys) for protein, keys in wanted if keys]
        self._filling = True
        try:
            if wanted != self._listed():
                self._rebuild(wanted)
            for i in range(self.rows.topLevelItemCount()):
                self._write(self.rows.topLevelItem(i))
        finally:
            self._filling = False
        self._chosen_changed()

    def _listed(self) -> list[tuple[str, list[str]]]:
        """The rows there are: each protein's id and its surfaces' keys."""
        out = []
        for i in range(self.rows.topLevelItemCount()):
            top = self.rows.topLevelItem(i)
            keys = [top.child(k).data(0, KEY) for k in range(top.childCount())]
            out.append((top.data(0, PROTEIN), keys))
        return out

    def _rebuild(self, wanted: list[tuple[str, list[str]]]) -> None:
        chosen = set(self._chosen_rows())
        folded = {
            top.data(0, PROTEIN)
            for top in map(self.rows.topLevelItem, range(self.rows.topLevelItemCount()))
            if not top.isExpanded()
        }
        self.rows.clear()
        for protein, keys in wanted:
            top = QTreeWidgetItem()
            top.setData(0, PROTEIN, protein)
            self.rows.addTopLevelItem(top)
            for key in keys:
                row = QTreeWidgetItem(top)
                row.setData(0, KEY, key)
                row.setFlags(row.flags() | Qt.ItemFlag.ItemIsEditable)
                row.setSelected(key in chosen)
            top.setExpanded(protein not in folded)

    def _write(self, top: QTreeWidgetItem) -> None:
        protein = top.data(0, PROTEIN)
        top.setText(0, self.session.display(protein).name)
        ticked = 0
        for k in range(top.childCount()):
            row = top.child(k)
            record = self.surfaces.get(row.data(0, KEY))
            ticked += record.visible
            row.setText(0, record.name)
            row.setCheckState(0, _state(record.visible))
            row.setToolTip(0, self._covers(record))
            title = "Single Color" if record.scheme == skin.FLAT else COLOR_TITLES[record.scheme]
            row.setText(1, title)
            flat = tuple(round(c * 255) for c in record.rgb)
            row.setIcon(1, swatch(flat) if record.scheme == skin.FLAT else QIcon())
        some = Qt.CheckState.PartiallyChecked
        top.setCheckState(0, some if 0 < ticked < top.childCount() else _state(ticked > 0))

    def _covers(self, record: SurfaceRecord) -> str:
        if record.source == made.POCKET:
            return f"The protein's surface within {record.reach:g} Å"
        whole = record.source == made.PROTEIN
        text = "Whole protein" if whole else f"{len(record.atoms):,} atoms"
        return f"{text}, within {record.reach:g} Å" if record.near else text

    def _item_changed(self, item: QTreeWidgetItem, column: int) -> None:
        if self._filling or column != 0:
            return
        key = item.data(0, KEY)
        on = item.checkState(0) == Qt.CheckState.Checked
        if key is None:
            for record in self.surfaces.of(item.data(0, PROTEIN)):
                self.surfaces.change(record.key, visible=on)
            return
        record = self.surfaces.get(key)
        name = item.text(0).strip()
        if name == record.name and on == record.visible:
            return
        if not self.surfaces.change(key, visible=on, name=name or record.name):
            self.fill()  # an empty name: the old one back

    # -- choosing -------------------------------------------------------------------------------
    def _chosen_rows(self) -> list[str]:
        return [i.data(0, KEY) for i in self.rows.selectedItems() if i.data(0, KEY) is not None]

    def chosen(self) -> list[SurfaceRecord]:
        """The surfaces chosen, in the list's order; a protein's row stands for all of its."""
        keys = set(self._chosen_rows())
        whole = {i.data(0, PROTEIN) for i in self.rows.selectedItems()}
        return [r for protein, listed in self._listed() for r in map(self.surfaces.get, listed)
                if r is not None and (r.key in keys or protein in whole)]  # fmt: skip

    def choose(self, keys: Iterable[str]) -> None:
        wanted = set(keys)
        self.rows.clearSelection()
        for i in range(self.rows.topLevelItemCount()):
            top = self.rows.topLevelItem(i)
            for row in map(top.child, range(top.childCount())):
                if row.data(0, KEY) in wanted:
                    row.setSelected(True)
                    self.rows.setCurrentItem(row, 0, _KEEP)
                    self.rows.scrollToItem(row)

    def _chosen_changed(self) -> None:
        if self._filling:
            return
        chosen = self.chosen()
        self.duplicate_button.setEnabled(bool(chosen))
        self.remove_button.setEnabled(bool(chosen))
        self.settings.setEnabled(bool(chosen))
        if not chosen:
            self.legend.set_legend(legend.Legend())
            return
        first = chosen[0]
        self.legend.set_legend(self._legend_of(first))
        self.reset_button.setEnabled(any(r.own_colors() for r in _like(first, chosen)))
        options = first.options
        for combo, value in (
            (self.color, first.scheme), (self.style_, first.style),
            (self.transparency, first.transparency), (self.kind, options.kind),
            (self.probe, options.probe), (self.quality, options.quality),
            (self.smoothing, options.smoothing), (self.reach, first.reach),
        ):  # fmt: skip
            _show_value(combo, value)
        self.probe.setEnabled(any(r.options.kind in (surface.SES, surface.SAS) for r in chosen))
        self.smoothing.setEnabled(any(r.options.kind != surface.BLOB for r in chosen))
        self.reach.setEnabled(any(r.near for r in chosen))

    def _legend_of(self, record: SurfaceRecord) -> legend.Legend:
        if record.scheme == skin.FLAT:
            return legend.Legend((legend.Entry(skin.FLAT, "Surface", record.rgb),))
        shown = self.session.display(record.protein)
        # an atom colors the surface it is nearest to, which is up to its own radius and the
        # probe's nearer to what a pocket is cut around than its center is
        wider = replace(record, reach=record.reach + record.options.probe + 2.0)
        atoms = wider.covers(shown)
        return legend.of(shown.structure, atoms, record.scheme, record.own_colors())

    # -- changing -------------------------------------------------------------------------------
    def change(self, **changes: Any) -> None:
        for record in self.chosen():
            self.surfaces.change(record.key, **changes)

    def change_options(self, **changes: Any) -> None:
        for record in self.chosen():
            self.surfaces.change(record.key, options=replace(record.options, **changes))

    def _color_chosen(self) -> None:
        scheme = self.color.currentData()
        chosen = self.chosen()
        if scheme != skin.FLAT or not chosen:
            self.change(scheme=scheme)
            return
        picked = QColorDialog.getColor(QColor.fromRgbF(*chosen[0].rgb), self, "Surface Color")
        if picked.isValid():
            self.change(scheme=scheme, rgb=(picked.redF(), picked.greenF(), picked.blueF()))
        else:
            self._chosen_changed()  # back to the color it has

    def _recolor(self, key: str) -> None:
        """Ask for another color for the legend's *key*."""
        now = {e.key: e.rgb for e in self.legend.legend.entries}[key]
        chosen = self.chosen()
        if not chosen:
            return
        scheme, keys = chosen[0].scheme, [r.key for r in _like(chosen[0], chosen)]
        picked = QColorDialog.getColor(QColor.fromRgbF(*now), self, "Surface Color")
        if not picked.isValid():
            return
        rgb = (picked.redF(), picked.greenF(), picked.blueF())
        for record in map(self.surfaces.get, keys):
            if record is None:
                continue
            if scheme == skin.FLAT:
                self.surfaces.change(record.key, rgb=rgb)
            else:
                self.surfaces.change(record.key, palette=record.recolored(scheme, key, rgb))

    def reset_colors(self) -> None:
        """Go back to the scheme's own colors on the chosen surfaces colored by it."""
        chosen = self.chosen()
        for record in _like(chosen[0], chosen) if chosen else []:
            kept = tuple(own for own in record.palette if own[0] != record.scheme)
            self.surfaces.change(record.key, palette=kept)

    def duplicate(self) -> None:
        copies = [self.surfaces.duplicate(r.key) for r in self.chosen()]
        self.choose(c.key for c in copies if c is not None)

    def remove(self) -> None:
        for record in self.chosen():
            self.surfaces.forget(record.key)

    def rename(self) -> None:
        item = self.rows.currentItem()
        if item is not None and item.data(0, KEY) is not None:
            self.rows.editItem(item, 0)

    # -- making ---------------------------------------------------------------------------------
    def fill_new(self) -> None:
        menu, session = self.making, self.session
        menu.clear()
        shown = [d for d in session.displays if d.visible]
        several = len(shown) > 1
        if several:
            whole = menu.addMenu("Whole Protein")
            for d in shown:
                whole.addAction(d.name, lambda p=d.id: self._made(made.of_protein(session, p)))
        else:
            whole = menu.addAction("Whole Protein", lambda: self._made(
                made.of_protein(session, shown[0].id)))  # fmt: skip
        whole.setEnabled(bool(shown))
        by_chain = menu.addMenu("Chain")
        for d in shown:
            for chain in made.chains(d):
                label = f"Chain {d.structure.chain_label(chain)}"
                by_chain.addAction(
                    f"{d.name}  {label}" if several else label,
                    lambda p=d.id, c=chain: self._made(made.of_chain(session, p, c)),
                )
        by_chain.setEnabled(bool(by_chain.actions()))
        chosen = menu.addAction("Selection", lambda: self._made(*made.of_selection(session)))
        chosen.setToolTip("The selected atoms, wrapped on their own")
        chosen.setEnabled(session.selected_count() > 0)
        pocket = menu.addMenu("Ligand Pocket")
        pocket.menuAction().setToolTip(
            "The wall of a ligand's pocket: the part of the whole protein's surface near it"
        )
        if (site := made.site_of_pose(session)) is not None:
            pocket.addAction("Shown Pose", lambda: self._made(made.of_pocket(session, site)))
        for protein, residue in session.ligands():
            d = session.display(protein)
            label = d.structure.residue_label(residue)
            pocket.addAction(
                f"{d.name}  {label}" if several else label,
                lambda p=protein, r=residue: self._make_pocket(p, r),
            )
        pocket.setEnabled(bool(pocket.actions()))
        near = menu.addAction("Near Selection", lambda: self._made(*made.near_selection(session)))
        near.setToolTip("The part of each whole protein's surface near the selected atoms")
        near.setEnabled(session.selected_count() > 0)

    def _make_pocket(self, protein: str, residue: int) -> None:
        site = made.site_of(self.session, protein, residue)
        if site is not None:
            self._made(made.of_pocket(self.session, site))

    def _made(self, *records: SurfaceRecord | None) -> None:
        self.choose(r.key for r in records if r is not None)

    # -- the right-click menu -------------------------------------------------------------------
    def _menu(self, where: QPoint) -> None:
        if self.chosen():
            self.context_menu().exec(self.rows.viewport().mapToGlobal(where))

    def context_menu(self) -> QMenu:
        menu = QMenu(self)
        menu.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        menu.addAction("Select Atoms", self.select_atoms)
        menu.addAction("Frame", self.frame).setEnabled(self._frame is not None)
        menu.addSeparator()
        menu.addAction(self.rename_action)
        menu.addAction("Duplicate", self.duplicate)
        menu.addAction(self.remove_action)
        return menu

    def _covered(self) -> dict[str, np.ndarray]:
        out: dict[str, np.ndarray] = {}
        for record in self.chosen():
            shown = self.session.display(record.protein)
            mask = record.covers(shown)
            out[record.protein] = out[record.protein] | mask if record.protein in out else mask
        return out

    def select_atoms(self) -> None:
        self.session.select(self._covered(), SET)

    def frame(self) -> None:
        points = [self.session.display(p).xyz[mask] for p, mask in self._covered().items()]
        if points and self._frame is not None:
            self._frame(np.concatenate(points))

    def close_panel(self) -> None:
        for stop in self._stops:
            stop()
        self._stops = []
        self._frame = None


def _like(first: SurfaceRecord, records: list[SurfaceRecord]) -> list[SurfaceRecord]:
    """Those of *records* colored by the scheme *first* is."""
    return [r for r in records if r.scheme == first.scheme]


def _state(on: bool) -> Qt.CheckState:
    return Qt.CheckState.Checked if on else Qt.CheckState.Unchecked


def _combo(items: Iterable[tuple[object, str]], tips: dict | None = None) -> QComboBox:
    combo = QComboBox()
    for value, title in items:
        combo.addItem(title, value)
        if tips:
            combo.setItemData(combo.count() - 1, tips[value], Qt.ItemDataRole.ToolTipRole)
    return combo


def _show_value(combo: QComboBox, value: object) -> None:
    """Show *value* in *combo*; one it does not offer (an older document's) shows as none."""
    combo.setCurrentIndex(combo.findData(value))


def _form(*rows: tuple[str, QWidget, str]) -> QFormLayout:
    form = QFormLayout()
    form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
    for title, field, tip in rows:
        field.setToolTip(tip)
        form.addRow(f"{title}:", field)
        form.labelForField(field).setToolTip(tip)
    return form
