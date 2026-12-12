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
"""Looking at one ligand, or at one docked pose, in its pocket.

Both build the same picture — the pocket's residues as sticks, the waters and ions touching
the ligand, its interactions, the rest of the protein faded — so both are here, beside
:func:`pocket`, which is the part they share. A pose differs in that it is not in the protein:
it gets a display of its own (``pose:`` then the protein's id) over the protein with the pose
merged in, which is also how a flexible run's side chains are drawn where Vina turned them.

These take the session as their first argument rather than living on it, as
:func:`.inspected.look_at` does: the session holds what is focused, these work it out. The
session keeps the short questions about it (``focused_atoms``, ``focused_ligand``,
``focused_residue``).
"""

from __future__ import annotations

import numpy as np

from chemsuite.macromolecule.chem import poses, torsions
from chemsuite.macromolecule.dock import pdbqt
from chemsuite.macromolecule.look import display as displays
from chemsuite.macromolecule.look import scene as scenes
from chemsuite.macromolecule.structure.model import AMINO, NUCLEIC
from chemsuite.macromolecule.structure.select import select

#: Focus Ligand shows these as sticks and the rest faded
#: whole residues: ``byres`` takes what follows it, so the distance test is in brackets
FOCUS_SITE = "byres (polymer within 5 of $focus)"
FOCUS_NEAR = "(water or ion) within 3.5 of $focus"
#: a pose's display id: this, then its protein's
POSE = "pose:"


def on_ligand(session, protein: str, residue: int, restyle: bool = True) -> None:
    """Show this ligand in its pocket: the pocket's residues as sticks, the waters and ions
    touching it, its interactions; the rest of this protein faded, and its other waters,
    ions and small molecules hidden. ``restyle=False`` only
    fades (a saved focus coming back: the styles were saved already)."""
    shown = session.display(protein)
    if shown is None:
        return
    s, model = shown.positioned()  # a run playing: its pocket at the frame shown
    ligand = (s.residue_of == residue) & shown.active
    named = {"focus": ligand}
    site = select(s, FOCUS_SITE, named=named, model=model) & shown.active
    waters = select(s, FOCUS_NEAR, named=named, model=model) & shown.active
    session.pose = session.pose_row = None
    pocket(session, shown, ligand, site, waters, restyle)
    if restyle:
        shown.show_interactions(ligand)
    shown.ghost = ~(site | waters | ligand)
    session.focused = (protein, int(s.uid[s.atoms_of(residue).start]))
    if restyle:
        session.touched()
    session._changed(rebuilt=True)
    session.focusChanged.emit()


def pocket(session, shown, ligand, site, waters, restyle: bool) -> None:
    """Fade every protein, show this one's pocket and hide its other small molecules."""
    for other in session.displays:
        other.ghost = np.zeros(other.structure.n_atoms, bool)
        other.show_pocket(None)
        if restyle:
            other.show_interactions(None)
    if restyle:
        s = shown.structure
        polymer = np.isin(s.res_kind[s.residue_of], (AMINO, NUCLEIC))
        shown.show(~(site | waters | ligand | polymer), scenes.HIDDEN)
        shown.show(site, scenes.STICK)
        shown.show(waters, scenes.BALL_AND_STICK)
        shown.show(ligand, scenes.STICK)
    session._site = site
    shown.show_pocket(site if session.pocket_surface else None)


def on_pose(session, protein: str, mol, oid: int | None = None, sidechains: str = "") -> bool:
    """Show ``mol``'s own 3D pose (an RDKit molecule) in ``protein``'s pocket, as
    :func:`on_ligand` shows a ligand. A ligand of the protein it overlaps (the one it stands in
    for) stays, faded, for comparison.

    ``sidechains`` is where a flexible run turned the side chains it was allowed to
    (:func:`.pdbqt.side_chain_blocks`): they are drawn there rather than where the structure
    has them. The hydrogens Vina does not report — AutoDock merges a side chain's non-polar
    ones away — are hidden instead of being left where the side chain no longer is.
    """
    shown = session.display(protein)
    if shown is None:
        return False
    s, _placed, stale = pdbqt.with_side_chains(shown.structure, sidechains, shown.model)
    pose = poses.from_mol(mol)
    heavy = pose.xyz()[pose.element != 1]
    replaced = poses.overlapping(s, heavy, shown.active, shown.model)
    both = poses.merged(s.subset(~replaced), pose)
    mine = np.zeros(both.n_atoms, bool)
    mine[s.n_atoms - int(replaced.sum()) :] = True
    display = displays.Display(
        POSE + protein,
        protein,
        both,
        model=shown.model,
        hydrogens=shown.hydrogens,
        altlocs={} if replaced.any() else dict(shown.altlocs),
        deferred=session.deferred,
        surface_options=shown.surface_options,
        pocket_transparency=shown.pocket_transparency,
        hidden_kinds=shown.hidden_kinds,
    )
    display.show(~mine, scenes.HIDDEN)
    display.show(mine, scenes.STICK)
    display.show_cartoon(np.ones(both.n_atoms, bool), False)
    display.show_interactions(mine)
    named = {"focus": mine}
    site = select(both, FOCUS_SITE, named=named, model=display.model)
    waters = select(both, FOCUS_NEAR, named=named, model=display.model)

    def in_protein(mask: np.ndarray) -> np.ndarray:
        out = np.zeros(s.n_atoms, bool)
        found = s.indices(both.uid[mask & ~mine])
        out[found[found >= 0]] = True
        return out & shown.active

    site, waters = in_protein(site), in_protein(waters)
    if stale.any():  # hydrogens whose side chain turned out from under them
        left = both.indices(s.uid[stale])
        display.show(np.isin(np.arange(both.n_atoms), left[left >= 0]), scenes.HIDDEN)
    session.focused = None
    pocket(session, shown, replaced, site, waters, restyle=True)
    shown.show(replaced, scenes.STICK)
    shown.ghost = ~(site | waters)
    session.pose, session.pose_row, session._posed_in = display, oid, s
    session.pose_smiles = torsions.pose_smiles(mol)  # its own bond orders, when graded
    session._pose_atoms = mine
    session._changed(rebuilt=True)
    session.focusChanged.emit()
    return True
