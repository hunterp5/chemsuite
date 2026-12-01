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

"""The Activity Cliffs panel: the similar pairs drawn side by side (**List**), and a SAS map
of them (**Map**).

The SAS map (structure–activity similarity map; Shanmugasundaram, V. and Maggiora, G. M.
(2001), "Characterizing property and activity landscapes using an information-theoretic
approach," 222nd ACS National Meeting, CINF-032; as used in Guha, R. and Van Drie, J. H.
(2008), *J. Chem. Inf. Model.* 48, 646–658) puts each pair at its similarity (x) and the size
of its activity difference (y), colored by SALI. Two guide lines split it: similar pairs with
very different activity (top right) are activity cliffs, similar pairs with similar activity
(bottom right) smooth SAR, dissimilar pairs with similar activity (bottom left) scaffold hops.
"""

from __future__ import annotations

import contextlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)
from rdkit import Chem

from chemsuite.app.document.tools import ToolContext, ToolPanel
from chemsuite.app.widgets.result_table import Drawing
from chemsuite.core.depict import render_png
from chemsuite.sar.cliff_depiction import CliffDrawing, cliff_depiction
from chemsuite.sar.sali import Cliffs

from .common import ResultTable, cell_mol

SALI_COLUMN = "Max SALI"
SHOWN_PAIRS = 2000  # in the List (the steepest)
MAX_MAP_PAIRS = 200_000  # on the Map (the steepest past that)
PAIR_ROW = 130  # px: a compound drawing and its name
COMPOUND_WIDTH = 200
#: the quadrants, top left, top right, bottom left, bottom right
QUADRANTS = ("Nondescript", "Activity Cliffs", "Scaffold Hops", "Smooth SAR")
SIMILAR_AT = 0.7  # the default similarity guide (at least the run's own minimum)
MAX_DRAWN = 512  # pair drawings kept


class SaliPanel(ToolPanel):
    tool_id = "sali"
    #: a pair laid out in the background: (pair, its drawing)
    pair_laid_out = Signal(int, object)

    def __init__(
        self,
        ctx: ToolContext,
        oids,
        activity,
        name: str,
        cliffs: Cliffs,
        names: list[str],
        recipe: dict | None = None,
        cells: list | None = None,
    ) -> None:
        super().__init__()
        self.ctx = ctx
        self.recipe = recipe or {}
        self.oids = np.asarray(oids)
        self.activity = np.asarray(activity, dtype=np.float64)
        self.name = name
        self.cliffs = cliffs
        self.names = names
        self.cells = cells
        self._mols: dict[int, Chem.Mol | None] = {}
        self._drawn: dict[int, CliffDrawing] = {}
        self._pending: set[int] = set()
        # the common part of a pair can take a second to find (RDKit's search lets go of
        # the interpreter meanwhile): pairs are laid out one at a time beside the window
        self._layouts = ThreadPoolExecutor(max_workers=1, thread_name_prefix="cliff-layout")
        self.pair_laid_out.connect(self._laid_out)
        self.heads = ["Compound A", "Compound B", "Similarity", f"{name} A", f"{name} B", "SALI"]
        heads = self.heads
        drawn = cells is not None
        size = {"row_height": PAIR_ROW if drawn else 22, "drawing_width": COMPOUND_WIDTH}
        self.table = ResultTable(heads, **size)
        shown = min(len(cliffs), SHOWN_PAIRS)
        self.table.fill([self.row(i) for i in range(shown)], list(range(shown)))
        self.table.doubleClicked.connect(lambda *_: self.select_pairs())
        self.table.itemSelectionChanged.connect(self._list_chosen)
        which = (
            f"The {shown:,} steepest of {len(cliffs):,}"
            if shown < len(cliffs)
            else f"All {len(cliffs):,}"
        )
        note = QLabel(f"{which} similar pair(s). Double-click a pair to select both compounds.")
        note.setWordWrap(True)
        select = QPushButton("Select Compounds")
        select.clicked.connect(lambda: self.select_pairs())
        network = QPushButton("Show Network")
        network.setToolTip(
            "DataWarrior's activity-cliff map: each compound joined to its nearest neighbors "
            "(closer the more alike), colored by activity and sized by its highest SALI"
        )
        network.clicked.connect(lambda: self.show_network())
        copy = QPushButton("Copy")
        copy.clicked.connect(lambda: self.table.copy_text())
        buttons = QHBoxLayout()
        buttons.addWidget(select)
        buttons.addWidget(network)
        buttons.addStretch(1)
        buttons.addWidget(copy)
        listing = QWidget()
        list_layout = QVBoxLayout(listing)
        list_layout.setContentsMargins(0, 0, 0, 0)
        list_layout.addWidget(note)
        list_layout.addWidget(self.table, 1)
        list_layout.addLayout(buttons)

        self.tabs = QTabWidget()
        self.tabs.addTab(listing, "List")
        self.tabs.addTab(self._make_map(), "Map")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addWidget(self.tabs)

    # -- the List ---------------------------------------------------------------------------------
    def row(self, i: int) -> list:
        """The List's cells for pair *i*."""
        cliffs = self.cliffs
        a, b = int(cliffs.a[i]), int(cliffs.b[i])
        return [
            self.compound(i, a, first=True),
            self.compound(i, b, first=False),
            cliffs.similarity[i],
            self.activity[a],
            self.activity[b],
            cliffs.sali[i],
        ]

    def compound(self, i: int, row: int, *, first: bool) -> Drawing | str:
        """One compound of pair *i*, drawn the same way round as the other (or its name)."""
        name = self.names[row]
        if self.cells is None:
            return name

        def draw(width: int, height: int, scale: float, dark: bool) -> bytes | None:
            pair = self.pair_drawing(i)
            if pair is None:
                return None
            mol, atoms, bonds = (
                (pair.a, pair.a_atoms, pair.a_bonds)
                if first
                else (pair.b, pair.b_atoms, pair.b_bonds)
            )
            return render_png(
                mol,
                width,
                height,
                scale=scale,
                dark=dark,
                highlight_atoms=atoms,
                highlight_bonds=bonds,
            )

        return Drawing(name, draw, caption=name)

    def compound_mol(self, row: int) -> Chem.Mol | None:
        if row not in self._mols:
            self._mols[row] = cell_mol(self.cells[row]) if self.cells is not None else None
        return self._mols[row]

    def pair_drawing(self, i: int) -> CliffDrawing | None:
        """Pair *i* laid out alike (the last :data:`MAX_DRAWN` pairs are kept), or None while
        it is laid out in the background (its cells show the names meanwhile)."""
        if i in self._drawn:
            return self._drawn[i]
        if i not in self._pending:
            a = self.compound_mol(int(self.cliffs.a[i]))
            b = self.compound_mol(int(self.cliffs.b[i]))
            if a is not None and b is not None:
                self._pending.add(i)
                self._layouts.submit(self._lay_out, i, Chem.Mol(a), Chem.Mol(b))
        return None

    def _lay_out(self, i: int, a: Chem.Mol, b: Chem.Mol) -> None:
        """In the layout thread: lay pair *i* out and hand it to the window's thread."""
        drawn = cliff_depiction(a, b)
        with contextlib.suppress(RuntimeError):  # the panel has gone
            self.pair_laid_out.emit(i, drawn)

    def _laid_out(self, i: int, drawn: CliffDrawing) -> None:
        self._pending.discard(i)
        if len(self._drawn) >= MAX_DRAWN:
            self._drawn.pop(next(iter(self._drawn)))
        self._drawn[i] = drawn
        self.table.viewport().update()
        self.picked.viewport().update()

    def chosen(self) -> list[int]:
        """The pairs chosen in the List."""
        return [i for i in self.table.selected_data() if isinstance(i, int)]

    def select_pairs(self) -> list[int]:
        """Select both compounds of the chosen pairs in the table."""
        rows = sorted({int(r) for i in self.chosen() for r in (self.cliffs.a[i], self.cliffs.b[i])})
        oids = self.oids[rows].tolist()
        if oids:
            self.ctx.selection.set(oids, "sali")
        return oids

    def _list_chosen(self) -> None:
        self.map.show_picked(self.chosen())

    # -- the Map ----------------------------------------------------------------------------------
    def _make_map(self) -> QWidget:
        cliffs = self.cliffs
        floor = float(self.recipe.get("min_similarity", 0.0) or 0.0)
        finite = self.activity[np.isfinite(self.activity)]
        spread = float(finite.std()) if len(finite) > 1 else 1.0
        self.similar_at = QDoubleSpinBox()
        self.similar_at.setRange(0.0, 1.0)
        self.similar_at.setSingleStep(0.05)
        self.similar_at.setDecimals(2)
        self.similar_at.setValue(float(self.recipe.get("similar_at", max(floor, SIMILAR_AT))))
        self.similar_at.setToolTip("Pairs at least this similar count as similar (right half)")
        self.cliff_delta = QDoubleSpinBox()
        self.cliff_delta.setRange(0.0, 1e6)
        self.cliff_delta.setSingleStep(0.1)
        self.cliff_delta.setDecimals(2)
        self.cliff_delta.setValue(float(self.recipe.get("cliff_delta", round(spread, 2))))
        self.cliff_delta.setToolTip(
            f"A difference in {self.name} at least this large counts as large (top half); at "
            "first the standard deviation of the activities"
        )
        guides = QHBoxLayout()
        guides.addWidget(QLabel("Similar at"))
        guides.addWidget(self.similar_at)
        guides.addSpacing(12)
        guides.addWidget(QLabel(f"Large Δ {self.name}"))
        guides.addWidget(self.cliff_delta)
        guides.addStretch(1)
        self.map = self.ctx.pair_scatter()
        self.map.set_axes("Similarity", f"|Δ {self.name}|")
        shown = min(len(cliffs), MAX_MAP_PAIRS)
        self.map.set_pairs(
            cliffs.similarity[:shown],
            np.abs(cliffs.delta[:shown]),
            cliffs.sali[:shown],
            title="SALI",
        )
        self.map.describe = self.describe
        self.map.picked.connect(self.pick)
        self.picked = ResultTable(self.heads, row_height=PAIR_ROW, drawing_width=COMPOUND_WIDTH)
        self.picked.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        header = self.picked.horizontalHeader().sizeHint().height()
        sideways = self.picked.horizontalScrollBar().sizeHint().height()
        frame = 2 * self.picked.frameWidth()
        self.picked.setFixedHeight(PAIR_ROW + header + sideways + frame)
        self.picked.hide()
        for spin in (self.similar_at, self.cliff_delta):
            spin.valueChanged.connect(lambda *_: self._guides())
        self._guides()
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(guides)
        layout.addWidget(self.map, 1)
        layout.addWidget(self.picked)
        return page

    def _guides(self) -> None:
        self.map.set_guides(self.similar_at.value(), self.cliff_delta.value(), QUADRANTS)

    def describe(self, i: int) -> list[str]:
        """A Map point's tooltip: the pair and its numbers."""
        cliffs = self.cliffs
        a, b = int(cliffs.a[i]), int(cliffs.b[i])
        return [
            f"{self.names[a]} – {self.names[b]}",
            f"Similarity {cliffs.similarity[i]:.2f}",
            f"{self.name} {self.activity[a]:g} → {self.activity[b]:g}",
            f"SALI {cliffs.sali[i]:.2f}",
        ]

    def pick(self, i: int) -> None:
        """A Map point was clicked: show the pair under the map, and choose it in the List."""
        self.picked.fill([self.row(i)], [i])
        self.picked.show()
        for row in range(self.table.rowCount()):
            if self.table.row_data(row) == i:
                self.table.blockSignals(True)
                self.table.selectRow(row)
                self.table.blockSignals(False)
                break

    # -- the network and the document --------------------------------------------------------------
    def show_network(self):
        """Open DataWarrior's activity-cliff map of these compounds: each joined to its nearest
        neighbors at the run's similarity, colored by activity, sized by its highest SALI."""
        recipe = self.recipe
        size = recipe.get("sali_column", SALI_COLUMN)
        groups = recipe.get("groups")
        plot = self.ctx.open_tool("network")
        plot.set_spec(
            structure=recipe.get("structure"),
            edges="nearest",
            network_neighbors=3,
            threshold=float(recipe.get("min_similarity", 0.6)),
            network_fingerprint=recipe.get("fingerprint") or "morgan2",
            edge_groups=groups if groups in self.ctx.table else None,
            color=self.name,
            size=size if size in self.ctx.table else None,
            edge_color="sali",
            singletons=False,
        )
        return plot

    def title(self) -> str:
        return f"Activity Cliffs: {self.name}"

    def state(self) -> dict:
        return {
            **self.recipe,
            "similar_at": round(self.similar_at.value(), 3),
            "cliff_delta": round(self.cliff_delta.value(), 4),
        }

    def close_panel(self) -> None:
        self._layouts.shutdown(wait=False, cancel_futures=True)
