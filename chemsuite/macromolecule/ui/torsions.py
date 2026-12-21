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
"""The viewer's torsion mode (Display ▸ Torsions): each shown ligand's rotatable bonds graded
against crystal statistics where the ligand sits (:mod:`..chem.torsions`).

Every ligand drawn, a docked or row pose included, gets a collar on each rotatable bond in its
grade's color (gray: no statistics), as the Browser's torsion mode draws them. A ligand faded
behind a pose gets none. Hovering a collar names the bond in the status strip; clicking it
picks it, and the pane under the view gives the ligand's totals, the bond's line and its
crystal histogram, which only shows (no bond is turned here). Atoms are named by the
structure's own atom names, as the viewer names them everywhere else.

The grades are kept per ligand as long as its structure, model and alternate locations stay,
so redrawing costs only the collars.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QVBoxLayout, QWidget

from chemsuite.app.widgets.torsion_plot import TorsionPlot
from chemsuite.macromolecule.chem.torsions import LigandGrades, describe, grade_ligand
from chemsuite.macromolecule.look import collars as collaring
from chemsuite.macromolecule.structure.model import LIGAND, Structure
from chemsuite.torsions.graded import COLORS
from chemsuite.torsions.library import Library, shipped
from chemsuite.torsions.score import AMBER, NO_DATA, RED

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

    def __init__(self, panel) -> None:
        self.panel = panel
        self.on = False
        self.picked: tuple[str, int, int] | None = None
        self.drawn: list[Collar] = []
        self.hovering = -1  # the collar under the pointer
        self._library: Library | None = None
        #: per ligand drawn, (display id, residue): what it was graded on (the structure, model,
        #: its atoms' locations and the hint) and its grades; only the last drawing's are kept,
        #: so a run playing frame after frame holds one structure per protein, not every frame
        self._grades: dict[tuple[str, int], tuple[tuple, LigandGrades | None]] = {}
        self.pane = QWidget()
        layout = QVBoxLayout(self.pane)
        layout.setContentsMargins(12, 8, 12, 8)
        layout.setSpacing(4)
        self.summary = QLabel()
        self.bond = QLabel()
        self.bond.setTextFormat(Qt.TextFormat.RichText)
        self.plot = TorsionPlot(draggable=False)
        for widget in (self.summary, self.bond, self.plot):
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
            active = d.active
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
        widths = self._bond_radii(geometry, ends)
        a, b = where[ends[:, 0]], where[ends[:, 1]]
        keys = [c.key for c in self.drawn]
        picked = keys.index(self.picked) if self.picked in keys else -1
        starts, stops, radii = collaring.collars(a, b, widths, picked)
        rgb = [COLORS[c.grades.graded[c.k].score.grade] for c in self.drawn]
        mesh, look = collaring.drawn(starts, stops, radii, rgb)
        view.set_mesh(TORSIONS, mesh, look)
        reach = np.maximum(np.linalg.norm(b - a, axis=1) * PICK_SHARE, radii)
        view.set_collar_points((a + b) / 2, reach)

    @staticmethod
    def _bond_radii(geometry, ends: np.ndarray) -> np.ndarray:
        """Each bond's radius as drawn (both atoms' order either way round)."""
        n = np.int64(max(int(geometry.ends.max(initial=0)), int(ends.max(initial=0))) + 1)
        drawn = np.minimum(geometry.ends[:, 0], geometry.ends[:, 1]) * n + np.maximum(
            geometry.ends[:, 0], geometry.ends[:, 1]
        )
        wanted = ends.min(axis=1) * n + ends.max(axis=1)
        radius = dict(zip(drawn.tolist(), geometry.cylinders[:, 3].tolist(), strict=True))
        return np.array([radius.get(k, 0.0) for k in wanted.tolist()])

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

    def picked_collar(self) -> Collar | None:
        return next((c for c in self.drawn if c.key == self.picked), None)

    def _fill(self) -> None:
        """The pane: shown while a bond picked is drawn."""
        c = self.picked_collar()
        self.pane.setVisible(c is not None)
        if c is None:
            self.plot.show_bond(None, None, NO_DATA)
            return
        g = c.grades
        self.summary.setText(
            f"Total strain {g.strain:.1f}   {g.count(RED)} red   {g.count(AMBER)} amber   "
            f"{len(g.graded)} bonds"
        )
        score = g.graded[c.k].score
        parts = describe(c.structure, g, c.k)
        r, gr, bl = (round(255 * v) for v in COLORS[score.grade])
        parts[1] = f"<b>{parts[1]}</b>"
        parts[3] = f"<span style='color: rgb({r},{gr},{bl})'><b>{parts[3]}</b></span>"
        self.bond.setText("&nbsp;&nbsp;&nbsp;".join(parts))
        self.plot.show_bond(g.graded[c.k].hist, score.angle, score.grade)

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
