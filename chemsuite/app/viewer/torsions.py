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
"""The Browser's torsion mode: every rotatable bond of the conformer shown, graded against
crystal statistics (:mod:`chemsuite.torsions`, docs/TORSION_PLAN.md Q2).

Each bond gets a collar on the structure, colored green, amber or red (gray: no statistics).
The pane beside the view lists the bonds worst first and draws the picked bond's crystal
histogram with a marker at its angle. Nothing is run first and nothing is written to the table:
the conformer shown is graded as it is drawn, which costs about a millisecond.

Atoms are named as Sites of Metabolism names them, the element and the atom's index counting
from zero (``C7``), so the names agree with what the table tools write.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QHBoxLayout, QLabel, QPushButton, QSplitter, QVBoxLayout, QWidget
from rdkit import Chem

from chemsuite.molview.collars import collars
from chemsuite.torsions.bonds import Torsion, torsions
from chemsuite.torsions.library import Library, shipped
from chemsuite.torsions.rotate import ensemble, turned
from chemsuite.torsions.score import AMBER, GREEN, NO_DATA, RED, BondScore, Thresholds, score

from ..shell.metrics import splitter as make_splitter
from ..widgets.result_table import ResultTable
from .torsion_plot import COLORS, TorsionPlot, signed

GRADE_NAMES = {GREEN: "Green", AMBER: "Amber", RED: "Red", NO_DATA: "No data"}
#: what a bond's histogram was read at, most specific first
BASIS = {
    4: "Two shells",
    3: "One shell",
    2: "Elements",
    1: "Bond atoms",
    0: "Hybridization",
    -1: "",
}
WORST_FIRST = {RED: 0, AMBER: 1, GREEN: 2, NO_DATA: 3}
HEADERS = ("Bond", "Angle", "Grade", "Strain", "Basis", "Seen")


def atom_name(mol: Chem.Mol, atom: int) -> str:
    return f"{mol.GetAtomWithIdx(atom).GetSymbol()}{atom}"


@dataclass(frozen=True)
class Graded:
    """One bond of the conformer shown: its torsion, its score and its histogram (None: no
    statistics)."""

    torsion: Torsion
    score: BondScore
    hist: np.ndarray | None
    position: int = -1  # which of the torsion's keys the library matched (-1: none)


def grade_conformer(mol: Chem.Mol, conf_id: int, library: Library) -> list[Graded]:
    """Every rotatable bond of one conformer, worst first."""
    found = torsions(mol)
    out = []
    for t, s in zip(found, score(mol, library, conf_id, found=found), strict=True):
        match = library.match(t)
        hist = library.hist[match.row].astype(np.float64) if match is not None else None
        out.append(Graded(t, s, hist, match.position if match is not None else -1))
    return sorted(out, key=lambda g: (WORST_FIRST[g.score.grade], -g.score.strain))


class TorsionBar:
    """The mode's toggle, its pane and its grades. *changed* is called when the toggle moves,
    *picked* when another bond is picked in the list or the picked bond is turned (both
    redraw).

    What-if: dragging across the plot turns the picked bond of the conformer shown, on a copy
    drawn in its place (:meth:`adjust`); Reset Angle, another bond, conformer or row puts it
    back. The table is never changed."""

    def __init__(
        self,
        add: Callable[..., QAction],
        changed: Callable[..., None],
        picked: Callable[[], None],
        library: Callable[[], Library] = shipped,
    ) -> None:
        self.action = add(
            "torsion",
            "Torsions",
            "grade every rotatable bond of the conformer shown against crystal structures, "
            "and color it on the structure: green common, amber rare, red almost never seen",
            changed,
            checkable=True,
        )
        self._library = library
        self.summary = QLabel()
        self.summary.setToolTip(
            "Statistical strain: -RT ln of each bond's frequency relative to its histogram's "
            "highest point, summed. It ranks how unusual the torsions are; it is not an energy"
        )
        self.list = ResultTable(HEADERS)
        self.list.horizontalHeader().setStretchLastSection(True)
        self.list.setToolTip(
            "Every rotatable bond of the conformer shown, worst first; pick one to see its "
            "histogram and widen its collar. Basis: how much of the bond's surroundings its "
            "statistics match: two shells of neighbors, one shell, the neighbors' elements "
            "only (Elements), the bond atoms only, or their hybridization. Seen: how many "
            "crystal structures they come from"
        )
        self.list.itemSelectionChanged.connect(lambda: None if self._filling else picked())
        self.plot = TorsionPlot()
        self.plot.dragged.connect(self._dragged)
        self.reset = QPushButton("Reset Angle")
        self.reset.setToolTip("Put the bond turned by dragging back to its angle in the structure")
        self.reset.setAutoDefault(False)
        self.reset.clicked.connect(self._reset)
        self.reset.setEnabled(False)
        buttons = QHBoxLayout()
        buttons.setContentsMargins(0, 0, 0, 0)
        buttons.addStretch(1)
        buttons.addWidget(self.reset)
        self.pane = QWidget()
        layout = QVBoxLayout(self.pane)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addWidget(self.summary)
        layout.addWidget(self.list, 1)
        layout.addWidget(self.plot)
        layout.addLayout(buttons)
        self.pane.hide()
        self.graded: list[Graded] = []
        self._mol: Chem.Mol | None = None
        self._picked_bond: tuple[int, int] | None = None
        self._filling = False
        self._split: QSplitter | None = None
        self._fitted = False
        self._row: object = None  # the row and column last drawn
        self._redraw = picked
        self._conf_id = -1  # the conformer last drawn
        #: the what-if: (conformer id, or None for the next one drawn; bond; angle on [0, 360))
        self._turn: tuple[int | None, tuple[int, int], float] | None = None

    # -- the panel's surface ----------------------------------------------------------------
    def beside(self, view: QWidget) -> QSplitter:
        """*view* with the pane at its right, the boundary between them dragged to resize."""
        split = make_splitter(Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)
        split.addWidget(view)
        split.addWidget(self.pane)
        split.setStretchFactor(0, 1)
        self._split = split
        return split

    @property
    def on(self) -> bool:
        return self.action.isChecked()

    def set_visible(self, three_d: bool) -> None:
        self.pane.setVisible(self.on and three_d)

    def decorator(self, style: str, row: object) -> Callable[[Chem.Mol, int], object] | None:
        """What draws the collars on the conformer about to be drawn (None while the mode is
        off). The grades are kept until the next drawing, for the pane. *row* says which row
        and column is drawn: another one drops the bond picked (its atoms are another
        molecule's), stepping through the same row's conformers keeps it."""
        self.graded, self._mol = [], None
        if self._row is not None and row != self._row:
            self._picked_bond = None
            self._turn = None
        self._row = row
        if not self.on:
            return None

        def decorate(mol: Chem.Mol, conf_id: int):
            self.graded = grade_conformer(mol, conf_id, self._library())
            self._mol, self._conf_id = mol, conf_id
            if not self.graded:
                return None
            xyz = mol.GetConformer(conf_id).GetPositions()
            bonds = [g.torsion.bond for g in self.graded]
            rgb = [COLORS[g.score.grade] for g in self.graded]
            picked = bonds.index(self._picked_bond) if self._picked_bond in bonds else -1
            return collars(xyz, bonds, rgb, style, picked)

        return decorate

    def adjust(self, mol: Chem.Mol, conf_id: int) -> Chem.Mol:
        """The molecule to draw for conformer *conf_id*: a copy with the what-if bond turned,
        else *mol* itself. Another conformer drops the what-if."""
        turn = self._turn
        if not self.on or turn is None:
            return mol
        wanted, bond, angle = turn
        if wanted is not None and wanted != conf_id:
            self._turn = None
            return mol
        library = self._library()
        for torsion in torsions(mol):
            if torsion.bond != bond:
                continue
            match = library.match(torsion)  # turned on the quadruple its score reads
            quad = torsion.quads[match.position if match is not None else -1][0]
            self._turn = (conf_id, bond, angle)
            return turned(mol, conf_id, quad, angle)
        self._turn = None
        return mol

    def turn(self) -> tuple[tuple[int, int], float] | None:
        """The what-if, (bond, angle), for saving."""
        return None if self._turn is None else (self._turn[1], self._turn[2])

    def set_turn(self, turn: object) -> None:
        """A saved what-if, ``[[b, c], angle]``, applied to the next conformer drawn (anything
        else: none)."""
        self._turn = None
        if not (isinstance(turn, list) and len(turn) == 2 and isinstance(turn[1], int | float)):
            return
        bond = turn[0]
        if isinstance(bond, list) and len(bond) == 2 and all(isinstance(i, int) for i in bond):
            self._turn = (None, (bond[0], bond[1]), float(turn[1]) % 360.0)

    def _dragged(self, angle: float) -> None:
        bond = self._picked_bond
        if bond is None:
            return
        self._turn = (self._conf_id, bond, angle)
        self._redraw()

    def _reset(self) -> None:
        self._turn = None
        self._redraw()

    # -- the pane ---------------------------------------------------------------------------
    def fill(self) -> None:
        """Show the grades of the conformer last drawn, keeping the bond picked."""
        if not self.on:
            return
        mol = self._mol
        rows = []
        for g in self.graded:
            s, (b, c) = g.score, g.torsion.bond
            rows.append([
                f"{atom_name(mol, b)}–{atom_name(mol, c)}",
                round(signed(s.angle)),
                GRADE_NAMES[s.grade],
                round(s.strain, 2),
                BASIS[s.level],
                round(s.count) if s.level >= 0 else None,
            ])  # fmt: skip
        self._filling = True
        self.list.fill(rows, [g.torsion.bond for g in self.graded])
        self._filling = False
        if rows and not self._fitted:
            self._fit_pane()
        grades = [g.score.grade for g in self.graded]
        total = sum(g.score.strain for g in self.graded)
        self.summary.setText(
            f"Strain {total:.1f}   {grades.count(RED)} red   {grades.count(AMBER)} amber   "
            f"{len(grades)} bonds"
            if mol is not None
            else ""
        )
        self.reset.setEnabled(self._turn is not None)
        graded = self.picked() if self._picked_bond is not None else None
        if graded is not None and self.select(self._picked_bond):
            ticks, share = self._ensemble(graded)
            s = graded.score
            self.plot.show_bond(graded.hist, s.angle, s.grade, ticks, share)
            return
        self.plot.show_bond(None, None, NO_DATA)

    def _ensemble(self, graded: Graded) -> tuple[np.ndarray | None, str]:
        """The picked bond's angle in each of the row's conformers, and how many are green."""
        mol = self._mol
        if mol is None or mol.GetNumConformers() < 2:
            return None, ""
        angles, rel = ensemble(mol, graded.torsion, self._library())
        if np.isnan(rel).all():
            return angles, ""
        green = int((rel >= Thresholds().green).sum())
        return angles, f"{green} / {len(rel)} green"

    def _fit_pane(self) -> None:
        """The first time the pane has bonds, it opens wide enough for every column."""
        split = self._split
        if split is None or not self.pane.isVisible():
            return
        header = self.list.horizontalHeader()
        wanted = sum(header.sectionSize(c) for c in range(header.count())) + 24
        total = sum(split.sizes())
        if total > 0:
            pane = min(wanted, total // 2)
            split.setSizes([total - pane, pane])
            self._fitted = True

    def picked_bond(self) -> tuple[int, int] | None:
        """The bond picked in the list, as kept across drawings."""
        if not self._filling:
            data = self.list.selected_data()
            self._picked_bond = data[0] if len(data) == 1 else None
            self._drop_turn()
        return self._picked_bond

    def _drop_turn(self) -> None:
        """One bond is turned at a time: picking another puts it back."""
        if self._turn is not None and self._turn[1] != self._picked_bond:
            self._turn = None

    def picked(self) -> Graded | None:
        bond = self._picked_bond
        return next((g for g in self.graded if g.torsion.bond == bond), None)

    def select(self, bond: tuple[int, int]) -> bool:
        """Pick *bond*'s row in the list without calling back; False when it is not there."""
        for row in range(self.list.rowCount()):
            if self.list.row_data(row) == bond:
                self._filling = True
                self.list.selectRow(row)
                self._filling = False
                self._picked_bond = bond
                return True
        return False

    def set_picked(self, bond: tuple[int, int] | None) -> None:
        """Pick *bond* (a saved one, or None), for the next drawing."""
        self._picked_bond = tuple(bond) if bond is not None else None
        self._drop_turn()

    def bond_at(self, atom: int) -> tuple[int, int] | None:
        """For an atom clicked on the structure, the rotatable bond through it to pick: the
        next one after the bond picked, so clicking again steps through them."""
        bonds = [g.torsion.bond for g in self.graded if atom in g.torsion.bond]
        if not bonds:
            return None
        if self._picked_bond in bonds:
            return bonds[(bonds.index(self._picked_bond) + 1) % len(bonds)]
        return bonds[0]
