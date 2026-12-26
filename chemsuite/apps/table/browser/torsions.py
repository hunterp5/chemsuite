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
crystal statistics (:mod:`chemsuite.chem.torsions`, docs/TORSION_PLAN.md Q2).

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
from functools import partial

import numpy as np
import shiboken6
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QHBoxLayout, QLabel, QSizePolicy, QVBoxLayout, QWidget
from rdkit import Chem

from chemsuite.chem.molview.collars import collars
from chemsuite.chem.molview.pick import segment_hit
from chemsuite.chem.qm.errors import NotInstalled
from chemsuite.chem.qm.run import GAS, Options
from chemsuite.chem.torsions import gfn2
from chemsuite.chem.torsions.bonds import torsions
from chemsuite.chem.torsions.energy import Profile, for_torsion
from chemsuite.chem.torsions.fix import fix
from chemsuite.chem.torsions.graded import (
    BASIS,
    COLORS,
    GRADE_NAMES,
    Graded,
    grade_conformer,
    signed,
)
from chemsuite.chem.torsions.library import Library, shipped
from chemsuite.chem.torsions.rotate import ensemble, turned
from chemsuite.chem.torsions.score import NO_DATA, RED, Thresholds
from chemsuite.ui.shell import xtb
from chemsuite.ui.shell.jobs import QUEUE
from chemsuite.ui.shell.pane_button import Choices, offer
from chemsuite.ui.widgets.torsion_plot import TorsionPlot

PICK_RADIUS = 0.35  # Å around a rotatable bond that a click picks it within


def atom_name(mol: Chem.Mol, atom: int) -> str:
    return f"{mol.GetAtomWithIdx(atom).GetSymbol()}{atom}"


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
        run: Callable | None = None,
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
        self._run = run
        self.bond = QLabel()  # a bond without statistics, which has no plot to be named on
        self.bond.setMinimumWidth(1)  # clipped, rather than widening a narrow panel
        self.bond.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.summary = QLabel()
        self.summary.setToolTip(
            "The conformer's statistical strain (-RT ln of each bond's frequency relative to "
            "its histogram's highest point, summed). It ranks how unusual the torsions "
            "are; it is not an energy"
        )
        self.fix = offer("Fix Bad Torsions")
        self.fix.setToolTip(
            "Turn every red bond to the nearest angle crystal structures show and relax the "
            "molecule around it, on a copy drawn in place of the row's conformer. The table is "
            "not changed; Chemistry ▸ 3D ▸ Fix Bad Torsions… writes fixed structures to a column"
        )
        self.fix.clicked.connect(self._fix)
        self.reset = offer("Reset Angle")
        self.reset.setToolTip(
            "Put the bond turned by dragging, or the bonds Fix Bad Torsions turned, back to "
            "their angles in the structure"
        )
        self.reset.clicked.connect(self._reset)
        self.gfn2 = Choices("Scan with GFN2", gfn2.SOLVENTS, self._scan_gfn2)
        self.gfn2.button.setToolTip(
            "Work the picked bond's profile out again with GFN2-xTB, a semi-empirical method, "
            "and draw it over the one MMFF94 drew. It reads the barrier from the molecule's own "
            "electrons, so a conjugation the force field has no parameter for is in the curve "
            "rather than missing from it. About half a minute a bond and sometimes several, run "
            "as a job you can cancel; xtb is set up in Settings ▸ External. In Water adds the ALPB "
            "implicit solvent, which screens the charges and internal hydrogen bonds a gas-phase "
            "curve exaggerates; it is drawn over the gas-phase curve where the bond has both"
        )
        self.plot = TorsionPlot()
        self.plot.dragged.connect(self._dragged)
        top = QHBoxLayout()
        top.setContentsMargins(0, 0, 0, 0)
        top.setSpacing(4)
        top.addWidget(self.summary)
        top.addStretch(1)
        top.addStrut(self.fix.sizeHint().height())  # as tall with no button offered
        top.addWidget(self.gfn2.button)
        top.addWidget(self.fix)
        top.addWidget(self.reset)
        self.pane = QWidget()
        layout = QVBoxLayout(self.pane)
        layout.setContentsMargins(8, 4, 8, 4)
        layout.setSpacing(4)
        layout.addLayout(top)
        layout.addWidget(self.bond)
        layout.addWidget(self.plot)
        self.bond.hide()  # until a bond is picked
        self.plot.hide()
        self.pane.hide()
        self.graded: list[Graded] = []
        self._mol: Chem.Mol | None = None
        self._xyz: np.ndarray | None = None  # the conformer drawn, as drawn
        self._picked_bond: tuple[int, int] | None = None
        self._row: object = None  # the row and column last drawn
        self._conf_id = -1  # the conformer last drawn
        #: the what-if: (conformer id, or None for the next one drawn; bond; angle on [0, 360))
        self._turn: tuple[int | None, tuple[int, int], float] | None = None
        self._fixed: int | None = None  # the conformer Fix Bad Torsions is shown on
        self._fix_next = False  # apply a saved fix to the next conformer drawn
        self._fix_made: tuple[int, Chem.Mol, Chem.Mol] | None = None  # conformer, from, fixed
        #: each bond's strain profile, for the conformer shown: scanned once, when it is picked
        self._profiles: dict[tuple[int, int], Profile] = {}
        #: the scans running right now, each as its bond and the conformer it was started on: a
        #: scan is stale once another conformer is drawn, and the new one needs its own, so the
        #: conformer belongs in the key (keyed on the bond alone, stepping to another conformer
        #: while a scan ran left that conformer with no profile at all)
        self._scanning: set[tuple[tuple[int, int], int]] = set()
        #: the same two, for the GFN2 profiles a chemist asked for bond by bond, each also keyed
        #: by the solvent it was scanned in (a bond may have both). Kept apart from
        #: the force field's rather than keyed by method, because a bond that has both shows both
        #: and because the force field's own method is MMFF94 or UFF depending on the molecule.
        self._gfn2: dict[tuple[tuple[int, int], str], Profile] = {}
        self._scanning_gfn2: set[tuple[tuple[int, int], int, str]] = set()

    # -- the panel's surface ----------------------------------------------------------------
    def beside(self, view: QWidget) -> QWidget:
        """*view* with the pane under it: the total strain and the buttons on one line, and the
        picked bond's details and histogram under it once a bond is picked."""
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
            self._profiles.clear()
            self._gfn2.clear()
            self._clear_fix()
        self._row = row
        if not self.on:
            return None

        def decorate(mol: Chem.Mol, conf_id: int):
            self.graded = grade_conformer(mol, conf_id, self._library())
            if conf_id != self._conf_id:  # another conformer is another geometry to scan
                self._profiles.clear()
                self._gfn2.clear()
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
        """The molecule to draw for conformer *conf_id*: a copy with its red bonds fixed, or
        with the what-if bond turned, else *mol* itself. Another conformer drops both."""
        if not self.on:
            return mol
        if self._fix_next:
            self._fix_next, self._fixed, self._turn = False, conf_id, None
        if self._fixed is not None:
            if self._fixed != conf_id:
                self._clear_fix()
                return mol
            return self._fix_of(mol, conf_id)
        turn = self._turn
        if turn is None:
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
        self._clear_fix()  # one what-if at a time: dragging puts a fixed conformer back
        self._turn = (self._conf_id, bond, angle)
        self._redraw()

    def _reset(self) -> None:
        self._turn = None
        self._clear_fix()
        self._redraw()

    # -- Fix Bad Torsions -------------------------------------------------------------------
    def _fix_of(self, mol: Chem.Mol, conf_id: int) -> Chem.Mol:
        """*mol*'s conformer *conf_id* with its red bonds fixed, made once per molecule drawn
        (a drawing costs nothing after the first)."""
        made = self._fix_made
        if made is not None and made[0] == conf_id and made[1] is mol:
            return made[2]
        fixed = fix(mol, self._library(), conf_id).mol
        self._fix_made = (conf_id, mol, fixed)
        return fixed

    def _fix(self) -> None:
        """Show the conformer drawn with its red bonds fixed, in place of the row's."""
        if self._mol is None:
            return
        self._turn = None
        self._fix_made = None
        self._fixed, self._fix_next = self._conf_id, False
        self._redraw()

    def _clear_fix(self) -> None:
        self._fixed, self._fix_next, self._fix_made = None, False, None

    def fixed(self) -> bool:
        """Whether Fix Bad Torsions is showing, for saving."""
        return self._fixed is not None or self._fix_next

    def set_fixed(self, on: object) -> None:
        """A saved fix, applied to the next conformer drawn."""
        self._clear_fix()
        self._fix_next = on is True

    # -- the pane ---------------------------------------------------------------------------
    def fill(self) -> None:
        """Show the conformer last drawn: its totals, and the picked bond's details and
        histogram."""
        if not self.on:
            return
        grades = [g.score.grade for g in self.graded]
        total = sum(g.score.strain for g in self.graded)
        self.summary.setText(f"Total strain <b>{total:.1f}</b>" if self._mol is not None else "")
        self.reset.setVisible(self._turn is not None or self._fixed is not None)
        self.fix.setVisible(RED in grades and self._fixed is None)
        graded = self.picked()
        self.gfn2.show(self._gfn2_offered(graded))
        has_plot = graded is not None and graded.hist is not None
        self.bond.setVisible(graded is not None and not has_plot)
        self.plot.setVisible(has_plot)
        if graded is None:
            self.bond.setText("")
            self.plot.show_bond(None, None, NO_DATA)
            return
        ticks, share = self._ensemble(graded)
        s = graded.score
        name = self._name(graded)
        self.bond.setText(f"{name}   {GRADE_NAMES[s.grade]}")
        basis = f"{BASIS[s.level]}, {round(s.count):,} seen" if s.level >= 0 else ""
        self.plot.show_bond(
            graded.hist,
            s.angle,
            s.grade,
            ticks,
            self._profile_of(graded),
            label=(name, f"Strain {s.strain:.2f}"),
            details="\n".join(part for part in (GRADE_NAMES[s.grade], basis, share) if part),
            beside=self._beside(graded),
        )

    # -- the strain profile -----------------------------------------------------------------
    def _profile_of(self, graded: Graded) -> Profile | None:
        """The picked bond's strain profile: the one already scanned, or None while the scan
        runs. A bond is scanned once per conformer shown, the first time it is picked, since
        the scan takes a second or two (docs/torsions/q6-review.md).

        A bond a chemist asked GFN2 for shows that curve, since it is the one asked for, and the
        one in water where it has both; :meth:`_beside` is what is drawn under it."""
        bond = graded.torsion.bond
        asked = self._gfn2_of(bond)
        if asked:
            return asked[0]
        if bond in self._profiles:
            return self._profiles[bond]
        self._scan(graded)
        return None

    def _beside(self, graded: Graded) -> Profile | None:
        """What is drawn under a GFN2 curve: GFN2's own in the gas phase where the one over it
        is in water, else the force field's. What the two disagree about is the reason for
        having asked (docs/qm/x4-review.md gate 3)."""
        bond = graded.torsion.bond
        asked = self._gfn2_of(bond)
        if len(asked) > 1:
            return asked[1]
        return self._profiles.get(bond) if asked else None

    def _gfn2_of(self, bond: tuple[int, int]) -> list[Profile]:
        """The GFN2 profiles *bond* has, the one in water first."""
        return [self._gfn2[bond, s] for s in (gfn2.WATER, GAS) if (bond, s) in self._gfn2]

    def _scan(self, graded: Graded) -> None:
        """Start the picked bond's scan, off the window's thread where there is a runner."""
        mol, bond = self._mol, graded.torsion.bond
        torsion, library, conf_id = graded.torsion, self._library(), self._conf_id
        if mol is None or (bond, conf_id) in self._scanning:
            return
        work = partial(for_torsion, Chem.Mol(mol), torsion, library, conf_id)
        self._scanning.add((bond, conf_id))
        if self._run is None:  # no runner (a test, or a panel built on its own): here and now
            self._scanned(bond, conf_id, work())
            return
        alive = shiboken6.isValid  # the viewer can close while the scan runs
        self._run(
            "Scan torsion",
            lambda _job: work(),
            lambda profile: alive(self.plot) and self._scanned(bond, conf_id, profile),
        )

    def _scanned(self, bond: tuple[int, int], conf_id: int, profile: Profile | None) -> None:
        """A finished scan: kept and shown, unless another conformer is drawn by now."""
        self._scanning.discard((bond, conf_id))
        if profile is None or conf_id != self._conf_id:
            return
        self._profiles[bond] = profile
        self.fill()

    # -- the GFN2 profile, asked for bond by bond (docs/QM_PLAN.md X4b) ----------------------
    def _gfn2_offered(self, graded: Graded | None) -> list[str]:
        """The solvents Scan with GFN2 has anything to do in: a bond is picked that has
        statistics to draw a curve over, there is an xtb to run, and the bond has no curve in
        that solvent yet nor a scan working one out. Starts no process."""
        if graded is None or graded.hist is None or self._mol is None:
            return []
        try:
            xtb.program()
        except NotInstalled:
            return []
        bond, conf_id = graded.torsion.bond, self._conf_id
        return [s for s in gfn2.SOLVENTS
                if (bond, s) not in self._gfn2
                and (bond, conf_id, s) not in self._scanning_gfn2]  # fmt: skip

    def _scan_gfn2(self, solvent: str) -> None:
        """Scan the picked bond with GFN2 instead of MMFF94, in *solvent*, as a job that can be
        cancelled: it is 24 s a bond at the median in the gas phase and up to nearly four
        minutes (docs/qm/x4-review.md)."""
        graded = self.picked()
        if solvent not in self._gfn2_offered(graded) or self._run is None:
            return  # no runner: the window's thread is not where a minute of xtb belongs
        mol, bond = self._mol, graded.torsion.bond
        torsion, library, conf_id = graded.torsion, self._library(), self._conf_id
        program = xtb.program()
        work = partial(gfn2.for_torsion, Chem.Mol(mol), torsion, program, library, conf_id,
                       options=Options(solvent=solvent))  # fmt: skip
        scan = (bond, conf_id, solvent)
        self._scanning_gfn2.add(scan)
        alive = shiboken6.isValid  # the viewer can close while the scan runs
        job = self._run(
            f"Scan torsion (GFN2, {solvent})" if solvent else "Scan torsion (GFN2)",
            lambda running: work(cancel=running.cancel_token, progress=running.report),
            lambda profile: alive(self.plot) and self._scanned_gfn2(scan, profile),
            lane=QUEUE,  # heavy work a chemist asked for, not a view made ahead
            background=False,
            counted=True,  # the status bar counts the points of the walk
        )
        if job is not None:  # cancelled or refused, it offers the scan again
            job.done.connect(lambda: alive(self.plot) and self._scanned_gfn2(scan, None))
        self.fill()  # the offer is taken: this solvent leaves the menu while its scan runs

    def _scanned_gfn2(
        self, scan: tuple[tuple[int, int], int, str], profile: Profile | None
    ) -> None:
        """A finished GFN2 scan (its bond, conformer and solvent). A cancelled or refused one
        (*profile* None) leaves the curves drawn where they were and offers the scan again; the
        refusal itself is reported by the runner, which names it as the layer always does."""
        if profile is None and scan not in self._scanning_gfn2:
            return  # the job ended after its result was taken: there is nothing to put back
        self._scanning_gfn2.discard(scan)
        bond, conf_id, solvent = scan
        if profile is not None and conf_id == self._conf_id:
            self._gfn2[bond, solvent] = profile
        self.fill()

    def _name(self, graded: Graded) -> str:
        """The picked bond and its angle: ``C4–N5  -90°``."""
        b, c = (atom_name(self._mol, atom) for atom in graded.torsion.bond)
        return f"{b}–{c}  {round(signed(graded.score.angle))}°"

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
