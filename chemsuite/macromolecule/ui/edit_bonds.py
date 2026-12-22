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
"""The bonds the Editor pane can give another order, as collars in the 3D view.

While the pane is open, every bond of the residues the selection touches (the focused ligand's,
when nothing is selected) wears a collar in its order's color. Clicking one selects its two
atoms, which is all the pane needs: it reads the bond from the selection
(``WorkbenchSession.selected_bond``), so what is picked and what is selected are never two
different things.

The view has one collar layer, so this mode and Display ▸ Torsions take turns: the panel turns
one off as the other comes on (:meth:`.MacromoleculePanel.show_torsions`).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.macromolecule.look import collars as collaring
from chemsuite.macromolecule.look import scene as scenes
from chemsuite.macromolecule.structure.model import LIGAND, Structure
from chemsuite.macromolecule.workspace.session import ORDER_NAMES, SET

BONDS = "editable-bonds"  # the view's mesh layer
#: how far around a collar's middle the pointer finds it, as a share of the bond's length
PICK_SHARE = 0.3


@dataclass(frozen=True)
class Bond:
    """One collar drawn: its protein, the two atoms it joins and the order it has now."""

    protein: str
    structure: Structure
    atoms: tuple[int, int]
    order: int

    def label(self) -> str:
        return f"{bond_label(self.structure, self.atoms)}  {ORDER_NAMES.get(self.order, '')}"


def bond_label(structure: Structure, atoms: tuple[int, int]) -> str:
    """A bond named for the pane and the status strip: ``A/RAJ 501  C28–N6`` inside one
    residue, and the two atoms' full labels when it joins two."""
    a, b = atoms
    residue = int(structure.residue_of[a])
    if int(structure.residue_of[b]) == residue:
        where = structure.residue_label(residue)
        return f"{where}  {structure.name[a]}–{structure.name[b]}"
    return f"{structure.atom_label(a)}–{structure.atom_label(b)}"


class EditableBonds:
    """The mode's state and its collars, for one viewer panel."""

    def __init__(self, panel) -> None:
        self.panel = panel
        self.on = False
        self.drawn: list[Bond] = []
        self.hovering = -1  # the collar under the pointer

    def set_on(self, on: bool) -> None:
        """Draw the collars (the Editor pane opened), or stop (it closed)."""
        self.on = bool(on)
        self.draw()

    # drawing
    def draw(self) -> None:
        """Work out which bonds can be edited and draw their collars."""
        view = self.panel.view
        self.drawn = self._bonds() if self.on and view is not None else []
        if view is None:
            return
        if not self.on:
            if not self.panel.torsions.on:  # the layer is this mode's to clear
                view.remove_mesh(BONDS)
                view.set_collar_points(np.zeros((0, 3)), np.zeros(0))
            return
        self._draw_collars(view)

    def _bonds(self) -> list[Bond]:
        """Every bond of the residues in hand whose two atoms are both drawn."""
        out: list[Bond] = []
        for shown in self.panel.session.displays:
            if not shown.visible or shown is self.panel.session.pose:
                continue
            residues = self._residues(shown)
            if not len(residues):
                continue
            s = shown.structure
            mine = np.isin(s.residue_of, residues) & shown.active
            mine &= shown.styles != scenes.HIDDEN
            keep = mine[s.bonds].all(axis=1) if len(s.bonds) else np.zeros(0, bool)
            for (a, b), order in zip(s.bonds[keep], s.order[keep], strict=True):
                out.append(Bond(shown.id, s, (int(a), int(b)), int(order)))
        return out

    def _residues(self, shown) -> np.ndarray:
        """The residues of *shown* the selection touches, or the focused ligand's when nothing
        is selected anywhere."""
        s = shown.structure
        if shown.selected.any():
            return np.unique(s.residue_of[shown.selected])
        if any(d.selected.any() for d in self.panel.session.displays if d.visible):
            return np.zeros(0, np.int64)
        focused = self.panel.session.focused_residue()
        if focused is not None and focused[0] == shown.id:
            residue = int(focused[1])
            if s.res_kind[residue] == LIGAND:
                return np.array([residue])
        return np.zeros(0, np.int64)

    def _draw_collars(self, view) -> None:
        scene = self.panel.session.scene
        if not self.drawn:
            view.remove_mesh(BONDS)
            view.set_collar_points(np.zeros((0, 3)), np.zeros(0))
            return
        geometry = scene.geometry
        where = np.full((int(scene.atom_offsets[-1]), 3), np.nan)
        where[geometry.atoms] = geometry.spheres[:, :3]
        offsets = {d.id: int(o) for d, o in zip(scene.displays, scene.atom_offsets, strict=False)}
        ends = np.array([[a + offsets[one.protein] for a in one.atoms] for one in self.drawn])
        widths = collaring.bond_radii(geometry, ends)
        a, b = where[ends[:, 0]], where[ends[:, 1]]
        starts, stops, radii = collaring.collars(a, b, widths, self._picked())
        rgb = [collaring.ORDER_COLORS.get(one.order, collaring.ORDER_COLORS[1]) for one in
               self.drawn]  # fmt: skip
        mesh, look = collaring.drawn(starts, stops, radii, rgb)
        view.set_mesh(BONDS, mesh, look)
        reach = np.maximum(np.linalg.norm(b - a, axis=1) * PICK_SHARE, radii)
        view.set_collar_points((a + b) / 2, reach)

    def _picked(self) -> int:
        """Which collar is the bond the selection names (-1: none), drawn wider."""
        found = self.panel.session.selected_bond()
        if found is None:
            return -1
        shown, atoms, _order = found
        for k, one in enumerate(self.drawn):
            if one.protein == shown.id and one.atoms == atoms:
                return k
        return -1

    # what the pointer is over, and what a click picks
    def hovered(self, index: int) -> None:
        """Name the bond under the pointer in the status strip, before the atom under it."""
        self.hovering = index if 0 <= index < len(self.drawn) else -1
        if self.hovering >= 0:
            self.panel.status.set_detail(self.drawn[index].label())
        else:
            self.panel.status.set_detail(self.panel.atom_detail)

    def clicked(self, index: int) -> None:
        """Select the bond's two atoms, which is how the pane comes to know it."""
        if not 0 <= index < len(self.drawn):
            return
        one = self.drawn[index]
        shown = self.panel.session.display(one.protein)
        if shown is None:
            return
        mask = np.zeros(shown.structure.n_atoms, bool)
        mask[list(one.atoms)] = True
        self.panel.session.select({one.protein: mask & shown.active}, SET)
