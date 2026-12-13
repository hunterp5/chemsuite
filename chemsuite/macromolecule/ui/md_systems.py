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

"""The Systems pane: the document's built systems, each one's box and solvent shown in the view,
and Simulate… for one.

The systems are the document's (:class:`~chemsuite.macromolecule.workspace.md_systems.MdSystems`),
so the pane redraws whenever they change. It is told who to ask to show a system's box and
solvent over its protein (*show*, with *shown* to ask what is shown), to simulate it
(*simulate*), to show its folder (*show_folder*) and to forget it (*forget*), so it knows
nothing of the jobs, the table or the tools.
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
    QVBoxLayout,
)

from chemsuite.app.shell.metrics import splitter
from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.macromolecule.simulate.pipeline import BuiltSystem
from chemsuite.macromolecule.simulate.solvate import EDGES, HEXAGONAL, SHAPE_TITLES, SolvationSpec
from chemsuite.macromolecule.simulate.spec import WATER_TITLES, ForceFieldSpec, SpecError
from chemsuite.macromolecule.workspace.events import Event
from chemsuite.macromolecule.workspace.md_systems import (
    BUILDING,
    FAILED,
    MdSystemRecord,
    MdSystems,
)

#: the tool that reopens this panel with the document
TOOL_ID = "protein-systems"
HEADERS = ("System", "Box", "Status")
#: a system's key is held in its row, under this role
KEY = Qt.ItemDataRole.UserRole


def solvation_of(record: MdSystemRecord) -> SolvationSpec | None:
    try:
        return SolvationSpec.from_json((record.spec or {}).get("solvation", {}))
    except SpecError:
        return None


def forcefield_of(record: MdSystemRecord) -> ForceFieldSpec | None:
    try:
        return ForceFieldSpec.from_json((record.spec or {}).get("forcefield"))
    except SpecError:
        return None


def built_of(record: MdSystemRecord) -> BuiltSystem | None:
    """What was built, read from the record (None while building, or failed)."""
    return BuiltSystem.from_json(record.folder, record.built) if record.built else None


def box_words(record: MdSystemRecord) -> str:
    """The Box column: its shape and how big."""
    box = solvation_of(record)
    if box is None:
        return ""
    shape = SHAPE_TITLES.get(box.shape, box.shape)
    if box.box:
        return f"{shape}, {edge_words(box)} Å"
    return f"{shape}, {box.padding:g} Å"


def edge_words(box: SolvationSpec) -> str:
    """A box's edges as its shape reads them: one length, a prism's side and height, or a, b
    and c."""
    edges = box.box or ()
    if EDGES.get(box.shape, 3) == 1:
        return f"{edges[0]:g}"
    if box.shape == HEXAGONAL:
        return f"{edges[0]:g} × {edges[2]:g}"
    return " × ".join(f"{e:g}" for e in edges)


def status_words(record: MdSystemRecord) -> str:
    if record.status == BUILDING:
        return "Building…"
    if record.status == FAILED:
        return "Failed"
    made = built_of(record)
    added = f"{made.added.waters:,} waters" if made is not None else "Ready"
    return f"{added} (missing)" if record.missing else added


def details(record: MdSystemRecord) -> list[tuple[str, str]]:
    """What the pane lists for a system, (name, value) each."""
    out = [("Protein", record.protein)]
    box = solvation_of(record)
    if box is not None:
        shape = SHAPE_TITLES.get(box.shape, box.shape)
        size = (f"{edge_words(box)} Å edges" if box.box
                else f"{box.padding:g} Å of water around the complex")  # fmt: skip
        aligned = ", aligned to the box" if box.align else ""
        out.append(("Box", f"{shape}, {size}{aligned}"))
        salt = f"{box.ionic_strength * 1000:g} mM {box.positive}/{box.negative}"
        out.append(("Ions", salt + (", neutralized" if box.neutralize else "")))
    ff = forcefield_of(record)
    if ff is not None:
        water = WATER_TITLES.get(ff.water, ff.water)
        out.append(("Force Fields", f"{ff.protein}, {ff.small_molecule}, {water} water"))
    made = built_of(record)
    if made is not None:
        out.append(("Added", made.added.words(made.solvation)))
        out.append(("Complex", f"{made.complex_atoms:,} atoms, net charge "
                               f"{made.net_charge:+.0f}"))  # fmt: skip
        out.append(("Minimized", "Yes, in implicit solvent" if made.minimized else "No"))
        if made.nearest_image > 0:
            out.append(("Nearest Image", f"{made.nearest_image:.1f} Å"))
    if record.made:
        out.append(("Built", record.made[:16].replace("T", " ")))
    if record.error:
        out.append(("Failed", record.error))
    out.append(("Folder", record.folder + (" (missing)" if record.missing else "")))
    return out


class SystemsPanel(ToolPanel):
    """Every built system of the document, newest first; the chosen one's details below."""

    tool_id = TOOL_ID

    def __init__(
        self,
        systems: MdSystems,
        show: Callable[[str, bool, bool], None] | None = None,
        shown: Callable[[str], tuple[bool, bool]] | None = None,
        simulate: Callable[[str], None] | None = None,
        show_folder: Callable[[str], None] | None = None,
        forget: Callable[[str], None] | None = None,
        scene: Event | None = None,
    ) -> None:
        super().__init__()
        self.systems = systems
        self._show, self._shown = show, shown
        self._simulate = simulate
        self._show_folder = show_folder
        self._forget = forget
        self._disconnects = [systems.changed.connect(lambda _key: self.fill())]
        if scene is not None:  # the box or solvent shown changed in the viewer
            self._disconnects.append(scene.connect(self._update))

        self.rows = QTreeWidget()
        self.rows.setHeaderLabels(list(HEADERS))
        self.rows.setRootIsDecorated(False)
        self.rows.setUniformRowHeights(True)
        self.rows.setAlternatingRowColors(True)
        self.rows.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        header = self.rows.header()
        header.setStretchLastSection(False)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        self.rows.itemSelectionChanged.connect(self._chosen)

        self.details = QTreeWidget()
        self.details.setHeaderHidden(True)
        self.details.setColumnCount(2)
        self.details.setRootIsDecorated(False)
        self.details.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        self.details.setWordWrap(True)
        self.details.header().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        self.details.header().setStretchLastSection(True)

        self.box = QPushButton("Show Box")
        self.box.setCheckable(True)
        self.box.setToolTip("Draw the periodic box around the system's protein: the cube, "
                            "dodecahedron or octahedron it was built as.")  # fmt: skip
        self.box.clicked.connect(self._toggled)
        self.water = QPushButton("Show Solvent")
        self.water.setCheckable(True)
        self.water.setToolTip("Draw the water (as wire) and the ions solvation added, each "
                              "molecule at its image nearest the protein.")  # fmt: skip
        self.water.clicked.connect(self._toggled)
        self.run = QPushButton("Simulate…")
        self.run.setToolTip("Run molecular dynamics of this system, exactly as it was built.")
        self.run.clicked.connect(self.simulate_system)
        self.folder = QPushButton("Show Folder")
        self.folder.setToolTip("Open the folder that holds the system's files.")
        self.folder.clicked.connect(self.show_folder)
        self.remove = QPushButton("Forget")
        self.remove.setToolTip("Take the system off this list; its files stay in their folder.")
        self.remove.clicked.connect(self.forget_system)
        buttons = QHBoxLayout()
        buttons.addWidget(self.box)
        buttons.addWidget(self.water)
        buttons.addWidget(self.run)
        buttons.addStretch(1)
        buttons.addWidget(self.folder)
        buttons.addWidget(self.remove)

        split = splitter(Qt.Orientation.Vertical)
        split.addWidget(self.rows)
        split.addWidget(self.details)
        split.setStretchFactor(1, 2)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addWidget(split, 1)
        layout.addLayout(buttons)
        self.fill()

    # -- contents -----------------------------------------------------------------------------
    @property
    def key(self) -> str:
        """The system chosen ("" for none)."""
        items = self.rows.selectedItems()
        found = items[0].data(0, KEY) if items else ""
        return found if isinstance(found, str) else ""

    def fill(self, chosen: str | None = None) -> None:
        """List the systems, newest first, with *chosen* (None: the one chosen now, or the
        newest) selected."""
        chosen = self.key if chosen is None else chosen
        self.rows.blockSignals(True)
        self.rows.clear()
        for record in reversed(tuple(self.systems)):
            made = record.made[:16].replace("T", " ")
            item = QTreeWidgetItem([f"{record.protein} · {made}" if made else record.protein,
                                    box_words(record), status_words(record)])  # fmt: skip
            item.setData(0, KEY, record.key)
            self.rows.addTopLevelItem(item)
        self.rows.blockSignals(False)
        count = self.rows.topLevelItemCount()
        keys = [self.rows.topLevelItem(i).data(0, KEY) for i in range(count)]
        if keys:
            row = keys.index(chosen) if chosen in keys else 0
            self.rows.setCurrentItem(self.rows.topLevelItem(row))
        self._chosen()
        self.titleChanged.emit(self.title())

    def _chosen(self) -> None:
        record = self.systems.get(self.key)
        self.details.clear()
        if record is not None:
            for name, value in details(record):
                item = QTreeWidgetItem([name, value])
                item.setToolTip(1, value)
                self.details.addTopLevelItem(item)
        self._update()

    def _update(self) -> None:
        record = self.systems.get(self.key)
        ready = record is not None and record.ready
        box, water = self._shown(self.key) if ready and self._shown is not None else (False, False)
        for button, on in ((self.box, box), (self.water, water)):
            button.blockSignals(True)
            button.setChecked(on)
            button.setEnabled(ready and self._show is not None)
            button.blockSignals(False)
        self.run.setEnabled(ready and self._simulate is not None)
        self.folder.setEnabled(record is not None and self._show_folder is not None)
        self.remove.setEnabled(record is not None and record.status != BUILDING
                               and self._forget is not None)  # fmt: skip

    def title(self) -> str:
        going = sum(record.status == BUILDING for record in self.systems)
        return f"Systems · {going} building" if going else "Systems"

    # -- the buttons --------------------------------------------------------------------------
    def _toggled(self) -> None:
        if self.key and self._show is not None:
            self._show(self.key, self.box.isChecked(), self.water.isChecked())

    def simulate_system(self) -> None:
        if self.key and self._simulate is not None:
            self._simulate(self.key)

    def show_folder(self) -> None:
        if self.key and self._show_folder is not None:
            self._show_folder(self.key)

    def forget_system(self) -> None:
        if self.key and self._forget is not None:
            self._forget(self.key)

    # -- saved with the document --------------------------------------------------------------
    def state(self) -> dict:
        return {"system": self.key} if self.key else {}

    def close_panel(self) -> None:
        for disconnect in self._disconnects:
            disconnect()
        self._disconnects = []
        self._show = self._shown = self._simulate = self._show_folder = self._forget = None
