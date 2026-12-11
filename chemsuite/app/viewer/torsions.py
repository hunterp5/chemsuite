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
Clicking a bond (or an atom of one) picks it: the pane under the view gives its angle, grade,
strain and basis and draws its crystal histogram with a marker at its angle, beside the
molecule's totals. Nothing is run first and nothing is written to the table: the conformer
shown is graded as it is drawn, which costs about a millisecond.

Atoms are named as Sites of Metabolism names them, the element and the atom's index counting
from zero (``C7``), so the names agree with what the table tools write.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)
from rdkit import Chem

from chemsuite.molview.collars import collars
from chemsuite.molview.pick import segment_hit
from chemsuite.torsions.bonds import Torsion, torsions
from chemsuite.torsions.library import Library, shipped
from chemsuite.torsions.rotate import ensemble, turned
from chemsuite.torsions.score import AMBER, GREEN, NO_DATA, RED, BondScore, Thresholds, score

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
PICK_RADIUS = 0.35  # Å around a rotatable bond that a click picks it within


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
    *redraw* when a bond is picked or the picked bond is turned.

    What-if: dragging across the plot turns the picked bond of the conformer shown, on a copy
    drawn in its place (:meth:`adjust`); Reset Angle, another bond, conformer or row puts it
    back. The table is never changed."""

    def __init__(
        self,
        add: Callable[..., QAction],
        changed: Callable[..., None],
        redraw: Callable[[], None],
        library: Callable[[], Library] = shipped,
    ) -> None:
        self.action = add(
            "torsion",
            "Torsions",
            "grade every rotatable bond of the conformer shown against crystal structures and "
            "color it on the structure: green common, amber rare, red almost never seen. Click "
            "a bond to see its histogram",
            changed,
            checkable=True,
        )
        self._library = library
        self._redraw = redraw
        self.bond = QLabel()
        self.bond.setTextFormat(Qt.TextFormat.RichText)
        self.bond.setMinimumWidth(1)  # clipped, rather than widening a narrow panel
        self.bond.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.bond.setToolTip(
            "The bond picked: its atoms (element and index from zero), angle, grade and "
            "statistical strain. Basis: how much of the bond's surroundings its statistics "
            "match (two shells of neighbors, one shell, the neighbors' elements only, the bond "
            "atoms only, or their hybridization), and how many crystal structures they come from. "
            "For a row with several conformers: how many of them have this bond green"
        )
        self.summary = QLabel()
        self.summary.setToolTip(
            "The conformer's statistical strain (-RT ln of each bond's frequency relative to "
            "its histogram's highest point, summed) and its red and amber bonds. It ranks how "
            "unusual the torsions are; it is not an energy"
        )
        self.reset = QPushButton("Reset Angle")
        self.reset.setToolTip("Put the bond turned by dragging back to its angle in the structure")
        self.reset.setAutoDefault(False)
        self.reset.clicked.connect(self._reset)
        self.reset.setEnabled(False)
        self.plot = TorsionPlot()
        self.plot.dragged.connect(self._dragged)
        top = QHBoxLayout()
        top.setContentsMargins(0, 0, 0, 0)
        top.setSpacing(12)
        top.addWidget(self.bond, 1)
        top.addWidget(self.summary)
        top.addWidget(self.reset)
        self.pane = QWidget()
        layout = QVBoxLayout(self.pane)
        layout.setContentsMargins(8, 4, 8, 4)
        layout.setSpacing(4)
        layout.addLayout(top)
        layout.addWidget(self.plot)
        self.plot.hide()  # until a bond is picked
        self.pane.hide()
        self.graded: list[Graded] = []
        self._mol: Chem.Mol | None = None
        self._xyz: np.ndarray | None = None  # the conformer drawn, as drawn
        self._picked_bond: tuple[int, int] | None = None
        self._row: object = None  # the row and column last drawn
        self._conf_id = -1  # the conformer last drawn
        #: the what-if: (conformer id, or None for the next one drawn; bond; angle on [0, 360))
        self._turn: tuple[int | None, tuple[int, int], float] | None = None

    # -- the panel's surface ----------------------------------------------------------------
    def beside(self, view: QWidget) -> QWidget:
        """*view* with the pane under it: one line of totals, and the picked bond's details and
        histogram once a bond is picked."""
        holder = QWidget()
        layout = QVBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(view, 1)
        layout.addWidget(self.pane)
        return holder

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
        self.graded, self._mol, self._xyz = [], None, None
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
            xyz = np.asarray(mol.GetConformer(conf_id).GetPositions(), np.float64)
            self._xyz = xyz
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

    def claim(self, origin: np.ndarray, direction: np.ndarray, atom_depth: float) -> bool:
        """A click on the view: picks the rotatable bond the ray hits, when it hits one before
        any atom. True when it picked one (the view then picks no atom)."""
        xyz = self._xyz
        if not self.on or xyz is None or not self.graded:
            return False
        bonds = [g.torsion.bond for g in self.graded]
        starts = xyz[[b for b, _ in bonds]]
        ends = xyz[[c for _, c in bonds]]
        hit, depth = segment_hit(origin, direction, starts, ends, PICK_RADIUS)
        if hit is None or depth > atom_depth:
            return False
        self.set_picked(bonds[hit])
        self._redraw()
        return True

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
        """Show the conformer last drawn: its totals, and the picked bond's details and
        histogram."""
        if not self.on:
            return
        grades = [g.score.grade for g in self.graded]
        total = sum(g.score.strain for g in self.graded)
        self.summary.setText(
            f"Total strain {total:.1f}   {grades.count(RED)} red   {grades.count(AMBER)} amber   "
            f"{len(grades)} bonds"
            if self._mol is not None
            else ""
        )
        self.reset.setEnabled(self._turn is not None)
        graded = self.picked()
        self.plot.setVisible(graded is not None and graded.hist is not None)
        if graded is None:
            self.bond.setText("")
            self.plot.show_bond(None, None, NO_DATA)
            return
        ticks, share = self._ensemble(graded)
        self.bond.setText(self._describe(graded) + (f"&nbsp;&nbsp;&nbsp;{share}" if share else ""))
        s = graded.score
        self.plot.show_bond(graded.hist, s.angle, s.grade, ticks)

    def _describe(self, graded: Graded) -> str:
        """The picked bond's line: name, angle, grade (in its color), strain, basis."""
        mol, s = self._mol, graded.score
        b, c = graded.torsion.bond
        r, g, bl = (round(255 * v) for v in COLORS[s.grade])
        parts = [
            f"<b>{atom_name(mol, b)}–{atom_name(mol, c)}</b>",
            f"{round(signed(s.angle))}°",
            f"<span style='color: rgb({r},{g},{bl})'><b>{GRADE_NAMES[s.grade]}</b></span>",
            f"Strain {s.strain:.2f}",
        ]
        if s.level >= 0:
            parts.append(f"{BASIS[s.level]}, {round(s.count):,} seen")
        return "&nbsp;&nbsp;&nbsp;".join(parts)

    def _ensemble(self, graded: Graded) -> tuple[np.ndarray | None, str]:
        """The picked bond's angle in each of the row's conformers, and how many are green."""
        mol = self._mol
        if mol is None or mol.GetNumConformers() < 2:
            return None, ""
        angles, rel = ensemble(mol, graded.torsion, self._library())
        if np.isnan(rel).all():
            return angles, ""
        green = int((rel >= Thresholds().green).sum())
        return angles, f"{green} / {len(rel)} conformers green"

    def picked_bond(self) -> tuple[int, int] | None:
        """The bond picked, as kept across drawings."""
        return self._picked_bond

    def picked(self) -> Graded | None:
        bond = self._picked_bond
        return next((g for g in self.graded if g.torsion.bond == bond), None)

    def set_picked(self, bond: tuple[int, int] | None) -> None:
        """Pick *bond* (a saved one, or None), for the next drawing. One bond is turned at a
        time: picking another puts the turned one back."""
        self._picked_bond = tuple(bond) if bond is not None else None
        if self._turn is not None and self._turn[1] != self._picked_bond:
            self._turn = None

    def bond_at(self, atom: int) -> tuple[int, int] | None:
        """For an atom clicked on the structure, the rotatable bond through it to pick: the
        next one after the bond picked, so clicking again steps through them."""
        bonds = [g.torsion.bond for g in self.graded if atom in g.torsion.bond]
        if not bonds:
            return None
        if self._picked_bond in bonds:
            return bonds[(bonds.index(self._picked_bond) + 1) % len(bonds)]
        return bonds[0]
