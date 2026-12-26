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
"""The viewer's torsion mode (Ligand ▸ Torsions): each shown ligand's rotatable bonds graded
against crystal statistics where the ligand sits (:mod:`..chem.torsions`).

Every ligand drawn, a docked or row pose included, gets a collar on each rotatable bond in its
grade's color (gray: no statistics), as the Browser's torsion mode draws them. A ligand faded
behind a pose gets none. Hovering a collar names the bond in the status strip; clicking it
picks it, and the pane under the view gives the ligand's total strain and the bond's
crystal histogram, which only shows (no bond is turned here). Over that histogram goes the
bond's strain profile, what turning this ligand's own bond to each angle costs it
(:mod:`chemsuite.chem.torsions.energy`, docs/TORSION_PLAN.md Q6c): scanned off the window's thread
when the bond is picked, and only then. Atoms are named by the structure's own atom names, as
the viewer names them everywhere else.

The grades are kept per ligand as long as its structure, model and alternate locations stay,
so redrawing costs only the collars.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from functools import partial
from typing import TYPE_CHECKING

import numpy as np
import shiboken6
from PySide6.QtWidgets import QHBoxLayout, QLabel, QVBoxLayout, QWidget
from rdkit import Chem

from chemsuite.apps.viewer.ligands.torsions import LigandGrades, describe, grade_ligand
from chemsuite.apps.viewer.look import collars as collaring
from chemsuite.apps.viewer.structure.model import LIGAND, Structure
from chemsuite.chem.qm.errors import NotInstalled
from chemsuite.chem.qm.run import GAS, Options
from chemsuite.chem.torsions import gfn2
from chemsuite.chem.torsions.energy import Profile, for_torsion
from chemsuite.chem.torsions.graded import COLORS
from chemsuite.chem.torsions.library import Library, shipped
from chemsuite.chem.torsions.score import NO_DATA
from chemsuite.ui.shell import xtb
from chemsuite.ui.shell.jobs import QUEUE
from chemsuite.ui.shell.pane_button import Choices
from chemsuite.ui.widgets.torsion_plot import TorsionPlot

if TYPE_CHECKING:
    from .builds import Run

TORSIONS = "torsions"  # the view's mesh layer
#: how far around a collar's middle the pointer finds it, as a share of the bond's length
PICK_SHARE = 0.3


@dataclass(frozen=True)
class Collar:
    """One collar drawn: its protein's display id, its structure, its ligand's grades and
    which of them it is."""

    protein: str
    structure: Structure
    grades: LigandGrades
    k: int

    @property
    def key(self) -> tuple[str, int, int]:
        """The bond as kept across rebuilds and saved: the display and its two atoms' uids."""
        b, c = (int(self.structure.uid[a]) for a in self.grades.bonds[self.k])
        return self.protein, b, c


class LigandTorsions:
    """The mode's state, its collars and its pane, for one viewer panel."""

    def __init__(self, panel, run: Run | None = None) -> None:
        self.panel = panel
        self._run = run
        self.on = False
        self.picked: tuple[str, int, int] | None = None
        self.drawn: list[Collar] = []
        self.hovering = -1  # the collar under the pointer
        self._library: Library | None = None
        #: per ligand drawn, (display id, residue): what it was graded on (the structure, model,
        #: its atoms' locations and the hint) and its grades; only the last drawing's are kept,
        #: so a run playing frame after frame holds one structure per protein, not every frame
        self._grades: dict[tuple[str, int], tuple[tuple, LigandGrades | None]] = {}
        #: each scanned bond's strain profile, with the grades it was scanned on: the grades are
        #: kept as long as the ligand's structure, model, atoms and hint are, so holding them
        #: here is the whole invalidation scheme — a regraded ligand is a new object, and its
        #: profiles are dropped with it (a playing run regrades every frame, so a curve does not
        #: survive playback: the geometry it was scanned on is gone)
        self._profiles: dict[tuple[str, int, int], tuple[LigandGrades, Profile]] = {}
        #: the scan running now, as its bond key and the grades it belongs to: one at a time,
        #: and keyed on the ligand as well as the bond, as the Browser's must be
        self._scanning: tuple[tuple[str, int, int], LigandGrades] | None = None
        #: the GFN2 profiles a chemist asked for bond by bond, and the scans running now, by
        #: solvent (a bond may have both), each keyed and dropped exactly as the force field's
        #: are: a curve belongs to the geometry it was scanned on (docs/QM_PLAN.md X4b)
        self._gfn2: dict[str, dict[tuple[str, int, int], tuple[LigandGrades, Profile]]] = {
            solvent: {} for solvent in gfn2.SOLVENTS
        }
        self._scanning_gfn2: set[tuple[str, tuple[str, int, int]]] = set()
        self.pane = QWidget()
        layout = QVBoxLayout(self.pane)
        layout.setContentsMargins(12, 8, 12, 8)
        layout.setSpacing(4)
        self.summary = QLabel()
        self.gfn2 = Choices("Scan with GFN2", gfn2.SOLVENTS, self._scan_gfn2)
        self.gfn2.button.setToolTip(
            "Work the picked bond's profile out again with GFN2-xTB, a semi-empirical method, "
            "and draw it over the one MMFF94 drew. It reads the barrier from the ligand's own "
            "electrons, so a conjugation the force field has no parameter for is in the curve "
            "rather than missing from it. About half a minute a bond and sometimes several, run "
            "as a job you can cancel; xtb is set up in Settings ▸ External. In Water adds the ALPB "
            "implicit solvent, which screens the charges and internal hydrogen bonds a gas-phase "
            "curve exaggerates; it is drawn over the gas-phase curve where the bond has both"
        )
        top = QHBoxLayout()
        top.setContentsMargins(0, 0, 0, 0)
        top.setSpacing(4)
        top.addWidget(self.summary)
        top.addStretch(1)
        top.addStrut(self.gfn2.button.sizeHint().height())  # as tall with no button offered
        top.addWidget(self.gfn2.button)
        self.bond = QLabel()  # a bond without statistics, which has no plot to be named on
        self.plot = TorsionPlot(draggable=False)
        layout.addLayout(top)
        for widget in (self.bond, self.plot):
            layout.addWidget(widget)
        self.pane.hide()

    def library(self) -> Library:
        if self._library is None:
            self._library = shipped()
        return self._library

    def set_on(self, on: bool) -> None:
        self.on = bool(on)
        if not self.on:
            self.picked = None
        self.draw()

    def unpick(self) -> bool:
        """Drop the bond picked; whether there was one."""
        if self.picked is None:
            return False
        self.picked = None
        self.draw()
        return True

    # drawing
    def draw(self) -> None:
        """Grade the ligands shown and draw their collars (none while the mode is off)."""
        view = self.panel.view
        self.drawn = self._collars() if self.on and view is not None else []
        if not self.on:
            self._grades = {}
        if view is not None:
            self._draw_collars(view)
        self._fill()

    def _collars(self) -> list[Collar]:
        session = self.panel.session
        scene = session.scene
        out = []
        drawn = np.zeros(int(scene.atom_offsets[-1]), bool)
        drawn[scene.geometry.atoms] = True
        kept, self._grades = self._grades, {}
        for d, offset in zip(scene.displays, scene.atom_offsets[:-1].tolist(), strict=False):
            s, model = d.positioned()
            active = d.included  # a torsion is graded on the ligand, drawn or not
            mine = drawn[offset : offset + s.n_atoms] & ~d.ghost
            hint = session.pose_smiles if d is session.pose else None
            for residue in np.flatnonzero(s.res_kind == LIGAND).tolist():
                span = s.atoms_of(residue)
                if not mine[span].any():
                    continue
                read = (s, model, active[span].tobytes(), hint)
                last = kept.get((d.id, residue))
                if last is not None and last[0][0] is s and last[0][1:] == read[1:]:
                    grades = last[1]
                else:
                    grades = grade_ligand(s, residue, self.library(), active, model, hint)
                self._grades[d.id, residue] = (read, grades)
                if grades is not None:
                    out.extend(Collar(d.id, s, grades, k) for k in range(len(grades.graded))
                               if mine[grades.bonds[k]].all())  # fmt: skip
        # a regraded ligand's curve was scanned on geometry that is gone, so it goes with it
        held = {id(grades) for _read, grades in self._grades.values()}
        for kept in (self._profiles, *self._gfn2.values()):
            for key in [k for k, (grades, _p) in kept.items() if id(grades) not in held]:
                del kept[key]
        return out

    def _draw_collars(self, view) -> None:
        scene = self.panel.session.scene
        if not self.drawn:
            view.remove_mesh(TORSIONS)
            view.set_collar_points(np.zeros((0, 3)), np.zeros(0))
            return
        geometry = scene.geometry
        where = np.full((int(scene.atom_offsets[-1]), 3), np.nan)
        where[geometry.atoms] = geometry.spheres[:, :3]
        offsets = {d.id: int(o) for d, o in zip(scene.displays, scene.atom_offsets, strict=False)}
        ends = np.array([c.grades.bonds[c.k] + offsets[c.protein] for c in self.drawn], np.int64)
        widths = collaring.bond_radii(geometry, ends)
        a, b = where[ends[:, 0]], where[ends[:, 1]]
        keys = [c.key for c in self.drawn]
        picked = keys.index(self.picked) if self.picked in keys else -1
        starts, stops, radii = collaring.collars(a, b, widths, picked)
        rgb = [COLORS[c.grades.graded[c.k].score.grade] for c in self.drawn]
        mesh, look = collaring.drawn(starts, stops, radii, rgb)
        view.set_mesh(TORSIONS, mesh, look)
        reach = np.maximum(np.linalg.norm(b - a, axis=1) * PICK_SHARE, radii)
        view.set_collar_points((a + b) / 2, reach)

    # what the pointer is over, and what is picked
    def hovered(self, index: int) -> None:
        """The collar under the pointer (-1: none) named in the status strip, before the atom
        under it; off the collars, the atom's line comes back."""
        self.hovering = index if 0 <= index < len(self.drawn) else -1
        if self.hovering >= 0:
            c = self.drawn[index]
            self.panel.status.set_detail("   ".join(describe(c.structure, c.grades, c.k)))
        else:
            self.panel.status.set_detail(self.panel.atom_detail)

    def clicked(self, index: int) -> None:
        if 0 <= index < len(self.drawn):
            key = self.drawn[index].key
            self.picked = None if key == self.picked else key
            self.draw()
            self.scan_picked()

    def picked_collar(self) -> Collar | None:
        return next((c for c in self.drawn if c.key == self.picked), None)

    # -- the strain profile -----------------------------------------------------------------
    def profile_of(self, collar: Collar) -> Profile | None:
        """The picked bond's strain profile, if it has been scanned on the grades drawn now.

        A bond a chemist asked GFN2 for shows that curve, since it is the one asked for, and the
        one in water where it has both; :meth:`beside_of` is what is drawn under it."""
        asked = self._gfn2_of(collar)
        return asked[0] if asked else self._kept_in(self._profiles, collar)

    def beside_of(self, collar: Collar) -> Profile | None:
        """What is drawn under a GFN2 curve: GFN2's own in the gas phase where the one over it
        is in water, else the force field's. What the two disagree about is the reason for
        having asked (docs/qm/x4-review.md gate 3)."""
        asked = self._gfn2_of(collar)
        if len(asked) > 1:
            return asked[1]
        return self._kept_in(self._profiles, collar) if asked else None

    def _gfn2_of(self, collar: Collar) -> list[Profile]:
        """The GFN2 profiles *collar*'s bond has, the one in water first."""
        found = (self._kept_in(self._gfn2[s], collar) for s in (gfn2.WATER, GAS))
        return [profile for profile in found if profile is not None]

    @staticmethod
    def _kept_in(
        kept: dict[tuple[str, int, int], tuple[LigandGrades, Profile]], collar: Collar
    ) -> Profile | None:
        """A profile of *collar*'s bond held in *kept*, if it was scanned on the grades drawn
        now; a ligand regraded since has its curves dropped with its geometry."""
        found = kept.get(collar.key)
        return found[1] if found is not None and found[0] is collar.grades else None

    def scan_picked(self) -> None:
        """Scan the picked bond, unless it is scanned already or a scan is running. Only a pick
        starts one: `draw` runs on every scene change, and a playing run regrades each frame, so
        scanning from there would start a scan a frame and finish none."""
        collar = self.picked_collar()
        if collar is None or self.profile_of(collar) is not None:
            return
        if self._scanning is not None:  # one at a time; the pick that is waiting can be clicked
            return
        if self._run is None:
            return  # a panel built without a runner gets no curve: a scan takes seconds, and
            # the workbench always has one, so running it on the window's thread would block
            # nothing but a test
        grades, k = collar.grades, collar.k
        torsion = grades.graded[k].torsion
        work = partial(for_torsion, Chem.Mol(grades.mol), torsion, self.library(), -1)
        key = collar.key
        self._scanning = (key, grades)
        alive = shiboken6.isValid  # the pane outlives this class; the window can close mid-scan
        job = self._run(
            "Scan torsion",
            lambda _job: work(),
            lambda profile: alive(self.pane) and self._scanned(key, grades, profile),
        )
        if job is not None:  # canceled or failed, it lets the next pick start one
            job.done.connect(lambda: alive(self.pane) and self._scan_over(grades))

    def _scan_over(self, grades: LigandGrades) -> None:
        if self._scanning is not None and self._scanning[1] is grades:
            self._scanning = None

    def _scanned(self, key: tuple[str, int, int], grades: LigandGrades, p: Profile | None) -> None:
        """A finished scan: kept and shown, unless its ligand has been regraded since."""
        self._scanning = None
        if p is None or not self._grades_hold(grades):
            return
        self._profiles[key] = (grades, p)
        self._fill()

    # -- the GFN2 profile, asked for bond by bond (docs/QM_PLAN.md X4b) ----------------------
    def _gfn2_offered(self, collar: Collar | None) -> list[str]:
        """The solvents Scan with GFN2 has anything to do in: a bond is picked that has
        statistics to draw a curve over, there is an xtb to run, and the bond has no curve in
        that solvent yet nor a scan working one out. Starts no process."""
        if collar is None or collar.grades.graded[collar.k].hist is None or self._run is None:
            return []
        try:
            xtb.program()
        except NotInstalled:
            return []
        return [s for s in gfn2.SOLVENTS
                if (s, collar.key) not in self._scanning_gfn2
                and self._kept_in(self._gfn2[s], collar) is None]  # fmt: skip

    def _scan_gfn2(self, solvent: str) -> None:
        """Scan the picked bond with GFN2 instead of MMFF94, in *solvent*, as a job that can be
        cancelled: it is 24 s a bond at the median in the gas phase and up to nearly four
        minutes (docs/qm/x4-review.md)."""
        collar = self.picked_collar()
        if solvent not in self._gfn2_offered(collar) or self._run is None:
            return
        grades, key = collar.grades, collar.key
        torsion = grades.graded[collar.k].torsion
        program = xtb.program()
        work = partial(gfn2.for_torsion, Chem.Mol(grades.mol), torsion, program, self.library(), -1,
                       options=Options(solvent=solvent))  # fmt: skip
        scan = (solvent, key)
        self._scanning_gfn2.add(scan)
        alive = shiboken6.isValid  # the pane outlives this class; the window can close mid-scan
        job = self._run(
            f"Scan torsion (GFN2, {solvent})" if solvent else "Scan torsion (GFN2)",
            lambda running: work(cancel=running.cancel_token, progress=running.report),
            lambda profile: alive(self.pane) and self._scanned_gfn2(scan, grades, profile),
            lane=QUEUE,  # heavy work a chemist asked for, not a view made ahead
            background=False,
            counted=True,  # the status bar counts the points of the walk
        )
        if job is not None:  # cancelled or refused, it offers the scan again
            job.done.connect(lambda: alive(self.pane) and self._scanned_gfn2(scan, grades, None))
        self._fill()  # the offer is taken: this solvent leaves the menu while its scan runs

    def _scanned_gfn2(
        self, scan: tuple[str, tuple[str, int, int]], grades: LigandGrades, p: Profile | None
    ) -> None:
        """A finished GFN2 scan (its solvent and bond). A cancelled or refused one (*p* None)
        leaves the curves drawn where they were and offers the scan again; the refusal itself is
        reported by the runner, which names it as the layer always does."""
        if p is None and scan not in self._scanning_gfn2:
            return  # the job ended after its result was taken: there is nothing to put back
        self._scanning_gfn2.discard(scan)
        solvent, key = scan
        if p is not None and self._grades_hold(grades):
            self._gfn2[solvent][key] = (grades, p)
        self._fill()

    def _grades_hold(self, grades: LigandGrades) -> bool:
        """Whether *grades* is still what one of the ligands drawn is graded on."""
        return any(held is grades for _read, held in self._grades.values())

    def _fill(self) -> None:
        """The pane: shown while a bond picked is drawn."""
        c = self.picked_collar()
        self.pane.setVisible(c is not None)
        if c is None:
            self.gfn2.show([])
            self.plot.show_bond(None, None, NO_DATA)
            return
        g = c.grades
        self.gfn2.show(self._gfn2_offered(c))
        score = g.graded[c.k].score
        ligand, bond, angle, grade, strain, *rest = describe(c.structure, g, c.k)
        guessed = "   Bond orders guessed" if g.guessed else ""
        self.summary.setText(f"{ligand}   Total strain {g.strain:.1f}{guessed}")
        hist = g.graded[c.k].hist
        self.bond.setText(f"{bond}  {angle}   {grade}")
        self.bond.setVisible(hist is None)
        self.plot.setVisible(hist is not None)
        self.plot.show_bond(
            hist,
            score.angle,
            score.grade,
            profile=self.profile_of(c),
            label=(f"{bond}  {angle}", strain),
            details="\n".join([grade, *rest]),
            beside=self.beside_of(c),
        )

    # saving
    def state(self) -> dict:
        return {"torsions": self.on, "torsion_bond": list(self.picked) if self.picked else None}

    def set_state(self, state: Mapping) -> None:
        bond = state.get("torsion_bond")
        valid = (isinstance(bond, list) and len(bond) == 3 and isinstance(bond[0], str)
                 and all(isinstance(u, int) for u in bond[1:]))  # fmt: skip
        self.on = state.get("torsions") is True
        self.picked = (bond[0], bond[1], bond[2]) if valid and self.on else None
        self.draw()
        self.scan_picked()  # a bond picked when the document was saved is a pick on reopening
