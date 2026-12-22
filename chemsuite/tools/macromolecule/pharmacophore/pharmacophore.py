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
"""Pharmacophores in the viewer: the panel that lists them, and building one from a pocket.

Opening the tool opens the panel, and while it is open every visible ligand shows the points a
feature can be placed on by hand (``annotations.py``); its Build… button opens the dialog that
builds a whole pharmacophore at once.

The hypotheses live with the document (``macromolecule/workspace/pharmacophores.py``) and are
drawn by the viewer itself; this module is the bridge between them and the Pharmacophores
panel, which asks it to show, hide, light up or forget what it lists.

It also holds the engine calls the build dialog (``pharmacophore_dialog.py``) makes: the ligand
the viewer has in hand — the focused one, or the pose of the table's current row — becomes
either the interactions it makes with its pocket (:func:`from_pocket`, the only source with
exclusion volumes), everything it could do on its own (:func:`from_ligand`), or just the part
of it that is picked (:func:`from_selection`).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.chem import ligands
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.pharmacophore import perceive, receptor
from chemsuite.pharmacophore.model import Feature, Hypothesis

#: how wide the exclusion volumes may be set, Å
RADIUS_RANGE = (0.4, 2.5)
#: and how far from the ligand they may be taken: beyond
#: :data:`~chemsuite.macromolecule.chem.interactions.NEAR` no partner was looked for, and inside
#: :data:`~chemsuite.pharmacophore.receptor.EXCLUSION_CLEAR` every atom is a clash, not a wall
REACH_RANGE = (receptor.EXCLUSION_CLEAR + 0.4, 7.0)


@dataclass(frozen=True)
class Pocket:
    """The ligand the viewer has in hand, ready for the engine: a focused ligand, or the pose
    of the table's current row, in the frame its protein is drawn in."""

    protein: str  # the protein asset the hypothesis is kept with
    structure: Structure
    residue: int
    active: np.ndarray
    model: int
    smiles: str  # the ligand's bond orders, where a row's molecule knows them
    selected: np.ndarray  # the atoms picked in the viewer, of this ligand's own

    @property
    def label(self) -> str:
        return str(self.structure.residue_label(self.residue))

    def molecule(self) -> Chem.Mol | None:
        """The ligand as RDKit sees it, the way :func:`~.receptor.from_complex` reads it, so a
        pruned hypothesis is a subset of the pocket's."""
        try:
            return ligands.to_mol(
                self.structure,
                self.residue,
                smiles=self.smiles or None,
                active=self.active,
                model=self.model,
            ).mol
        except (ValueError, RuntimeError):
            return None

    def picked(self, mol: Chem.Mol) -> list[int]:
        """*mol*'s atoms that are picked in the viewer (both are the same ligand, matched by the
        structure's atom uids)."""
        uids = set(self.structure.uid[self.selected].tolist())
        return [atom.GetIdx() for atom in mol.GetAtoms() if int(atom.GetIntProp("uid")) in uids]


def pocket(ctx: ToolContext) -> Pocket | str:
    """The ligand the viewer has in hand, or why there is none: the focused ligand, or the pose
    of the table's current row, whichever the pocket is showing."""
    from ..tool import macromolecule_workspace

    workspace = macromolecule_workspace(ctx)
    if not workspace.started:
        return "Open a protein in the viewer first"
    session = workspace.session()
    found = session.focused_ligand()
    if found is None:  # nothing focused: the ligand whose atoms are picked will do
        found = _picked_ligand(session)
    if isinstance(found, str):
        return found
    if found is None:
        return "Focus a ligand in the viewer, or select one's atoms"
    shown, mine = found
    atoms = np.flatnonzero(mine)
    if not len(atoms):
        return "Focus a ligand in the viewer, or select one's atoms"
    smiles = row_smiles(ctx, session)
    protein = shown.name if session.pose is not None else shown.id
    if protein not in ctx.table.assets:
        return "This ligand's protein is not in the document"
    return Pocket(
        protein=protein,
        structure=shown.structure,
        residue=int(shown.structure.residue_of[atoms[0]]),
        active=shown.included,
        model=shown.model,
        smiles=smiles,
        selected=shown.selected & mine & shown.active,
    )


def row_smiles(ctx: ToolContext, session) -> str:
    """The bond orders of the pose the viewer shows, from its row's molecule; "" where there
    is no pose or the row has no molecule to give them."""
    from ..rows import LIGAND_COLUMN, mol_of

    if session.pose is None or session.pose_row is None:
        return ""
    table = ctx.table
    if LIGAND_COLUMN not in table or table.kind(LIGAND_COLUMN) != "structure":
        return ""
    (given,) = ctx.structure_inputs(LIGAND_COLUMN, [session.pose_row])
    row_mol = mol_of(given)
    return "" if row_mol is None else Chem.MolToSmiles(Chem.RemoveHs(row_mol))


def _picked_ligand(session):
    """The one ligand whose atoms are picked in a visible protein, its own atoms; None where
    none is, or why there is more than one."""
    found = []
    for shown in session.displays:
        if not shown.visible:
            continue
        s = shown.structure
        chosen = shown.selected & shown.active
        if not chosen.any():
            continue
        picked = set(np.unique(s.residue_of[chosen]).tolist())
        for residue in sorted(picked & set(ligands.ligand_residues(s).tolist())):
            found.append((shown, int(residue)))
    if not found:
        return None
    if len(found) > 1:
        return "Select atoms of one ligand"
    shown, residue = found[0]
    return shown, (shown.structure.residue_of == residue) & shown.active


def from_pocket(
    held: Pocket,
    *,
    name: str,
    exclusions: bool = True,
    radius: float = receptor.EXCLUSION_RADIUS,
    reach: float = receptor.EXCLUSION_NEAR,
    water_bridges: bool = False,
) -> Hypothesis | str:
    """What the ligand does in its pocket: the receptor-based hypothesis, the only one that
    carries exclusion volumes."""
    try:
        return receptor.from_complex(
            held.structure,
            held.residue,
            active=held.active,
            model=held.model,
            smiles={held.residue: held.smiles} if held.smiles else None,
            water_bridges=water_bridges,
            exclusions=exclusions,
            name=name,
            exclusion_radius=radius,
            exclusion_near=reach,
        )
    except ValueError as error:
        return str(error)


def from_ligand(held: Pocket, *, name: str) -> Hypothesis | str:
    """Everything the ligand could do, pocket or no pocket: the starting point to prune."""
    mol = held.molecule()
    if mol is None:
        return f"{held.label} cannot be read as a molecule"
    return perceive.hypothesis(mol, name=name, source=held.label)


def from_selection(held: Pocket, *, name: str) -> Hypothesis | str:
    """The features of the part of the ligand picked in the viewer."""
    mol = held.molecule()
    if mol is None:
        return f"{held.label} cannot be read as a molecule"
    picked = held.picked(mol)
    if not picked:
        return "Select atoms of the ligand in the viewer"
    found = perceive.within(mol, picked, name=name, source=held.label)
    if not found.features:
        return "Nothing the engine knows sits wholly inside the selection"
    return found


def keep(ctx: ToolContext, protein: str, hypothesis: Hypothesis) -> str:
    """Keep *hypothesis* with the document and show it: the message for the status bar."""
    from chemsuite.core.wording import plural

    from ..tool import macromolecule_workspace

    kept = macromolecule_workspace(ctx).pharmacophores.add(protein, hypothesis)
    open_pharmacophores(ctx)
    return f"Built {kept.name} ({plural(len(kept.hypothesis.features), 'feature')})"


def add_feature(ctx: ToolContext, id: str, kind: str) -> bool:
    """Put one feature of *kind* where the viewer's selection is, in the frame of the
    pharmacophore's own protein (the panel's Add Feature)."""
    from ..tool import macromolecule_workspace

    workspace = macromolecule_workspace(ctx)
    if not workspace.started:
        return False
    store = workspace.pharmacophores
    kept = store.get(id)
    if kept is None:
        return False
    session = workspace.session()
    posed = session.pose
    shown = posed if posed is not None and posed.name == kept.protein else None
    if shown is None:
        shown = session.display(kept.protein)
    if shown is None:
        return False
    chosen = shown.selected & shown.active
    if not chosen.any():
        return False
    center = shown.structure.xyz(shown.model)[chosen].astype(float).mean(axis=0)
    return store.add_feature(id, Feature.make(kind, center)) is not None


def open_pharmacophores(ctx: ToolContext, state: dict | None = None):
    """Open the Pharmacophores panel, docked beside the pocket, with the annotation points of
    every visible ligand to place features on by hand; or bring the open one up to date
    (Ligand ▸ Pharmacophores)."""
    from chemsuite.macromolecule.ui.pharmacophores import PharmacophorePanel

    from ..tool import TOOL_ID, macromolecule_workspace
    from .annotations import Annotator, attach

    workspace = macromolecule_workspace(ctx)
    store = workspace.pharmacophores

    def listed() -> list:
        """Those of proteins the document still holds: one whose protein was removed is kept,
        so an undo brings it back with its protein, but it is not listed meanwhile."""
        here = set(ctx.table.assets)
        return [one for one in store if one.protein in here]

    panel = ctx.find_panel(PharmacophorePanel.tool_id)
    if isinstance(panel, PharmacophorePanel):
        panel.fill(listed())
        return panel
    holder: list[Annotator] = []

    def lit(chosen) -> None:
        light(ctx, chosen)
        if holder:
            holder[0].relight()

    def annotate(on: bool) -> None:
        if holder:
            holder[0].set_on(on)

    panel = PharmacophorePanel(
        listed(),
        show=lambda id, on: store.set_visible(id, on),
        show_feature=lambda id, index, on: store.set_feature_visible(id, index, on),
        remove=lambda id: store.remove(id),
        lit=lit,
        set_feature=lambda id, index, feature: store.set_feature(id, index, feature),
        add_feature=lambda id, kind: add_feature(ctx, id, kind),
        remove_feature=lambda id, index: store.remove_feature(id, index),
        rename=lambda id, name: store.rename(id, name),
        build=lambda: build(ctx),
        annotate=annotate,
    )
    annotator = Annotator(ctx, panel.ids, panel.choose)
    annotator.on = not (isinstance(state, dict) and state.get("annotate") is False)
    panel.set_annotating(annotator.on)
    holder.append(annotator)
    attach(panel, annotator)

    def changed() -> None:
        """The store changed (one was added, hidden, moved with its protein or forgotten), or
        a protein was removed or brought back."""
        panel.fill(listed())

    def picked() -> None:
        """Add Feature puts one where the selection is, so it waits for one."""
        posed = session.pose
        on_pose = posed is not None and bool((posed.selected & posed.active).any())
        panel.set_add_enabled(session.selected_count() > 0 or on_pose)

    session = workspace.session()
    stops = [
        store.changed.connect(changed),
        session.proteinsChanged.connect(changed),
        session.selectionChanged.connect(picked),
        annotator.stop,
    ]
    picked()
    panel.destroyed.connect(lambda *_: [stop() for stop in stops])
    ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    annotator.start()
    return panel


def build(ctx: ToolContext):
    """The panel's Build…: a whole pharmacophore at once, from the pocket, the ligand or the
    part of it picked."""
    from .pharmacophore_dialog import open_pharmacophore_dialog

    return open_pharmacophore_dialog(ctx)


def light(ctx: ToolContext, chosen: Sequence[tuple[str, int]]) -> bool:
    """Light the features *chosen* names in the pocket (the panel's selection); False when the
    viewer is not open."""
    viewer = viewer_panel(ctx)
    if viewer is None:
        return False
    viewer.light_pharmacophores(chosen)
    return True


def viewer_panel(ctx: ToolContext):
    """The open viewer, or None. Found without ``find_panel``, which brings its window
    forward: choosing a row must not throw the viewer over whatever is in front."""
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    for panel in ctx.parent.panels:
        if isinstance(panel, MacromoleculePanel):
            return panel
    return None


def restore_pharmacophores(ctx: ToolContext, state: dict):
    """Reopen the panel with the document (the hypotheses were saved with the protein
    workspace), annotating as it was left."""
    return open_pharmacophores(ctx, state)
