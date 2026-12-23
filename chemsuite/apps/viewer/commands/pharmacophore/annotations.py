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
"""Placing features by hand: the annotation points of every visible ligand.

While the Pharmacophores panel is open and its Show Points button is on, every ligand drawn in
the viewer — each visible protein's ligands whose atoms are drawn, and the pose of the table's
current row — shows the places a feature could go
(:func:`chemsuite.apps.viewer.pharmacophore.annotate`):
on its atoms and groups, and out where a partner would sit. Several ligands at once is the
point: it is how a consensus of them will be built.

Clicking a point adds its feature to the pharmacophore chosen in the panel, when that one is
kept with the clicked ligand's protein (a hypothesis lives in one protein's frame and moves with
it); otherwise a new one is started on that protein. A point that is more than one type asks
which. A metal-binding (Met) type is offered only on an atom near one of the visible
proteins' metals. Perception runs once per ligand: it is kept until the structure is replaced or the
ligand's bond orders change, so turning the camera or restyling perceives nothing again.
"""

from __future__ import annotations

import contextlib
import weakref
from collections.abc import Callable
from dataclasses import dataclass, replace

import numpy as np
from PySide6.QtCore import QPoint
from PySide6.QtWidgets import QMenu
from rdkit import Chem

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.ligands.interactions import METALS
from chemsuite.apps.viewer.look import pharmacophore as looks
from chemsuite.apps.viewer.pharmacophore.annotate import (
    SAME_PLACE,
    Annotation,
    annotate,
    near_metals,
)
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.chem.pharmacophore.model import FROM_MANUAL, Feature, Hypothesis

from ..context import ViewerContext


@dataclass(frozen=True)
class Placed:
    """One annotation point in the viewer: the point, the protein a feature placed on it is
    kept with, and the ligand and atoms it is on, in words."""

    point: Annotation
    protein: str
    ligand: str
    atoms: str


def same_place(feature: Feature, other: Feature) -> bool:
    """Whether two features are one feature placed twice: one type, both projected or
    neither, at one place."""
    return (
        feature.kind == other.kind
        and feature.projected == other.projected
        and float(np.linalg.norm(feature.point - other.point)) < SAME_PLACE
    )


class Annotator:
    """The annotation points of the open Pharmacophores panel: shown in the viewer, kept up to
    date with it, and turned into features when clicked."""

    def __init__(self, ctx: ViewerContext, chosen: Callable[[], list[str]],
                 choose: Callable[[str], None]) -> None:  # fmt: skip
        self.ctx = ctx
        self._chosen = chosen  # the pharmacophores chosen in the panel, by id
        self._choose = choose  # choose one in the panel
        self.on = True
        self.points: list[Placed] = []
        self._cache: dict[tuple, tuple[Structure, tuple[Annotation, ...]]] = {}
        self._mols: dict[tuple, tuple[Structure, Chem.Mol | None]] = {}
        self._radii = np.zeros(0)
        self.stopped = False  # its panel has closed: it shows nothing again
        self._stops: list[Callable[[], None]] = []
        self._viewer = None
        #: how a point of several types asks which (a test answers instead of a menu)
        self.ask: Callable[[Placed, QPoint], str | None] = _ask

    # -- following the viewer -----------------------------------------------------------------
    def start(self) -> None:
        from ..window import macromolecule_workspace

        workspace = macromolecule_workspace(self.ctx)
        if workspace.started:
            session = workspace.session()
            for event in (session.proteinsChanged, session.sceneChanged, session.focusChanged,
                          session.edited):  # fmt: skip
                self._stops.append(event.connect(self.refresh))
        self._stops.append(self.ctx.bridge.watch_current(lambda *_: self.refresh()))
        pharmacophores = workspace.pharmacophores
        self._stops.append(pharmacophores.changed.connect(self.relight))
        self.refresh()

    def stop(self) -> None:
        self.stopped = True
        for panel in [p for p, mine in _OPEN.items() if mine is self]:
            del _OPEN[panel]
        for stop in self._stops:
            stop()
        self._stops.clear()
        self.points = []
        self._show([])
        self._connect(None)

    def set_on(self, on: bool) -> None:
        self.on = on
        self.refresh()

    # -- the points ---------------------------------------------------------------------------
    def refresh(self, *_args) -> None:
        """Annotate the ligands drawn now and show their points."""
        from .pharmacophore import viewer_panel

        if self.stopped:
            return
        viewer = viewer_panel(self.ctx)
        self._connect(viewer)
        if viewer is None or not self.on:
            self.points = []
            self._show([])
            return
        self.points, radii = self._annotated()
        self._show(radii)

    def relight(self, *_args) -> None:
        """Light again the points the chosen pharmacophores already have (the store or the
        panel's choice changed)."""
        viewer = self._viewer
        if viewer is None or not self.points:
            return
        viewer.show_annotations([p.point for p in self.points], self._radii, self._lit())

    def _show(self, radii) -> None:
        self._radii = np.asarray(radii, float)
        if self._viewer is not None:
            self._viewer.show_annotations([p.point for p in self.points], self._radii,
                                          self._lit())  # fmt: skip

    def _connect(self, viewer) -> None:
        """Clicks come from the open viewer; a viewer closed and opened again is a new one."""
        if viewer is self._viewer:
            return
        if self._viewer is not None:
            # a viewer whose window has closed is already gone, with its connections
            with contextlib.suppress(RuntimeError, TypeError):
                self._viewer.annotationClicked.disconnect(self.clicked)
                if viewer is None:
                    self._viewer.show_annotations((), np.zeros(0))
        self._viewer = viewer
        if viewer is not None:
            viewer.annotationClicked.connect(self.clicked)

    def _lit(self) -> list[int]:
        from ..window import macromolecule_workspace

        store = macromolecule_workspace(self.ctx).pharmacophores
        features = []
        for id in self._chosen():
            kept = store.get(id)
            if kept is not None:
                features += [(kept.protein, f) for f in kept.hypothesis.features]
        return [
            k
            for k, placed in enumerate(self.points)
            if any(
                protein == placed.protein and same_place(feature, mine)
                for protein, feature in features
                for mine in placed.point.features
            )
        ]

    def _annotated(self) -> tuple[list[Placed], np.ndarray]:
        from ..window import macromolecule_workspace
        from .pharmacophore import row_smiles

        session = macromolecule_workspace(self.ctx).session()
        scene = session.scene
        radius = np.zeros(int(scene.atom_offsets[-1]))
        radius[scene.geometry.atoms] = scene.geometry.spheres[:, 3]
        drawn = np.zeros(len(radius), bool)
        drawn[scene.geometry.atoms] = True
        found: list[Placed] = []
        radii: list[float] = []
        metals = _metals(scene.displays)
        for shown in scene.displays:
            if not shown.visible:
                continue
            s = shown.structure
            offset = int(scene.global_atoms(shown, np.zeros(1, np.int64))[0])
            if shown is session.pose:
                held = session.focused_ligand()
                if held is None:
                    continue
                atoms = np.flatnonzero(held[1])
                if not len(atoms):
                    continue
                residues = [int(s.residue_of[atoms[0]])]
                smiles, protein = row_smiles(self.ctx, session), shown.name
            else:
                residues = molecules.ligand_residues(s).tolist()
                smiles, protein = "", shown.id
            if protein not in self.ctx.store.assets:
                continue
            for residue in residues:
                span = s.atoms_of(residue)
                mine = np.arange(span.start, span.stop)[shown.active[span]]
                if not len(mine) or not drawn[mine + offset].any():
                    continue
                points = self._perceived(s, residue, shown.included, shown.model, smiles)
                points = near_metals(points, metals)
                if not points:
                    continue
                label = str(s.residue_label(residue))
                index = self._indices(s, residue, shown.included, shown.model, smiles)
                for point in points:
                    at = [index[a] for a in point.atoms if a in index]
                    names = " ".join(str(s.name[a]) for a in at[:3])
                    if len(at) > 3:
                        names += " …"
                    found.append(Placed(point, protein, label, names))
                    radii.append(float(radius[at[0] + offset]) if at else 0.0)
        return found, looks.annotation_radii([p.point for p in found], radii)

    def _perceived(self, s, residue, active, model, smiles) -> tuple[Annotation, ...]:
        mol = self._mol(s, residue, active, model, smiles)
        if mol is None:
            return ()
        key = (id(s), residue, model, smiles)
        kept = self._cache.get(key)
        if kept is not None and kept[0] is s:
            return kept[1]
        points = annotate(mol)
        self._cache[key] = (s, points)
        return points

    def _indices(self, s, residue, active, model, smiles) -> dict[int, int]:
        """The molecule's atoms as the structure numbers them (by their uids)."""
        mol = self._mol(s, residue, active, model, smiles)
        if mol is None:
            return {}
        uids = [int(atom.GetIntProp("uid")) for atom in mol.GetAtoms()]
        at = s.indices(np.array(uids, np.int64))
        return {k: int(i) for k, i in enumerate(at) if i >= 0}

    def _mol(self, s, residue, active, model, smiles) -> Chem.Mol | None:
        key = (id(s), residue, model, smiles)
        kept = self._mols.get(key)
        if kept is not None and kept[0] is s:
            return kept[1]
        try:
            mol = molecules.to_mol(s, residue, smiles=smiles or None, active=active,
                                 model=model).mol  # fmt: skip
        except (ValueError, RuntimeError):
            mol = None
        self._mols[key] = (s, mol)
        return mol

    # -- placing ------------------------------------------------------------------------------
    def clicked(self, index: int, where: QPoint) -> str | None:
        """A point was clicked: place its feature, asking which where it is more than one
        type. The id of the pharmacophore it went to, or None."""
        if not 0 <= index < len(self.points):
            return None
        placed = self.points[index]
        kinds = placed.point.kinds
        kind = kinds[0] if len(kinds) == 1 else self.ask(placed, where)
        if kind is None:
            return None
        return self.place(index, kind)

    def place(self, index: int, kind: str) -> str | None:
        """Add the feature of *kind* on point *index* to the chosen pharmacophore, or to a new
        one on the point's protein; nothing where it is already there."""
        from ..window import macromolecule_workspace, say

        placed = self.points[index]
        feature = placed.point.feature(kind)
        if feature is None:
            return None
        feature = replace(feature, label="", origin=f"{placed.ligand} {placed.atoms}".strip())
        store = macromolecule_workspace(self.ctx).pharmacophores
        target = None
        chosen = self._chosen()
        if len(chosen) == 1:
            kept = store.get(chosen[0])
            if kept is not None and kept.protein == placed.protein:
                target = kept
        if target is None:
            name = _free_name({one.name for one in store})
            target = store.add(placed.protein, Hypothesis(name=name, made=FROM_MANUAL,
                                                          source=placed.ligand))  # fmt: skip
            self._choose(target.id)
        elif any(same_place(feature, f) for f in target.hypothesis.features):
            say(self.ctx, f"{target.name} already has this {feature.name.lower()}")
            return target.id
        store.add_feature(target.id, feature)
        say(self.ctx, f"Added {feature.short} on {placed.ligand} to {target.name}")
        self.relight()
        return target.id


#: the annotator of each open Pharmacophores panel
_OPEN: weakref.WeakKeyDictionary = weakref.WeakKeyDictionary()


def attach(panel, annotator: Annotator) -> None:
    """Keep *annotator* as *panel*'s, for as long as the panel lives."""
    _OPEN[panel] = annotator


def of(panel) -> Annotator | None:
    """The annotator of an open Pharmacophores panel."""
    return _OPEN.get(panel)


def _metals(displays) -> np.ndarray:
    """Where every metal of the visible proteins is (n, 3): a Met point is shown only near one,
    and a pose's protein holds the metals its ligand sits by."""
    found = [np.zeros((0, 3))]
    for shown in displays:
        if not shown.visible:
            continue
        s = shown.structure
        at = np.flatnonzero(shown.active & np.isin(s.element, list(METALS)))
        if len(at):
            found.append(s.xyz(shown.model)[at].astype(float))
    return np.concatenate(found)


def viewer_opened(ctx: ViewerContext) -> None:
    """A viewer opened (or reopened with the document): the open Pharmacophores panel's points
    go onto it, since no session event says so."""
    for annotator in list(_OPEN.values()):
        if annotator.ctx.same_document(ctx):
            annotator.refresh()


def _free_name(taken: set[str]) -> str:
    n = 1
    while f"Pharmacophore {n}" in taken:
        n += 1
    return f"Pharmacophore {n}"


def _ask(placed: Placed, where: QPoint) -> str | None:
    """Which type of a point of several to place, from a menu at the click."""
    menu = QMenu()
    for feature in placed.point.features:
        action = menu.addAction(feature.short)
        action.setData(feature.kind)
        action.setToolTip(feature.name)
    menu.setToolTipsVisible(True)
    chosen = menu.exec(where)
    return None if chosen is None else str(chosen.data())
