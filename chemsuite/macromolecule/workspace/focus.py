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
"""Looking at one ligand, at one docked pose in its pocket, or at any other atoms.

The first two build the same picture — the pocket's residues as wire, the waters and ions
touching the ligand, its interactions, the rest of the protein faded — so both are here, beside
:func:`pocket`, which is the part they share. A pose differs in that it is not in the protein:
it gets a display of its own (``pose:`` then the protein's id) over the protein with the pose
merged in, which is also how a flexible run's side chains are drawn where Vina turned them.

Any other atoms (a residue, a chain, the selection: :func:`on_atoms`) are the session's
``focus_area``, never its ``focused``, which is always a ligand: docking, pharmacophores and
pocket surfaces read that as the ligand in hand.

These take the session as their first argument rather than living on it, as
:func:`.inspected.look_at` does: the session holds what is focused, these work it out. The
session keeps the short questions about it (``focused_ligand``, ``focused_residue``).
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from chemsuite.macromolecule.chem import poses, torsions
from chemsuite.macromolecule.dock import pdbqt
from chemsuite.macromolecule.look import display as displays
from chemsuite.macromolecule.look import scene as scenes
from chemsuite.macromolecule.structure.model import AMINO, ION, LIGAND, NUCLEIC, WATER
from chemsuite.macromolecule.structure.select import Mask, select

#: Focus Ligand shows these as wire, thinner than the ligand, and the rest faded
#: whole residues: ``byres`` takes what follows it, so the distance test is in brackets
FOCUS_SITE = "byres (polymer within 5 of $focus)"
FOCUS_NEAR = "(water or ion) within 3.5 of $focus"
#: the small molecules kept beside a focused area: a residue is seen with the ligand it touches
AREA_MOLECULES = "byres (organic within 5 of $focus)"
#: an area of more residues than this (a chain), waters and ions aside, keeps its look: only the
#: rest is faded
MOST_STICKS = 25
#: a pose's display id: this, then its protein's
POSE = "pose:"


def on_ligand(session, protein: str, residue: int, restyle: bool = True) -> None:
    """Show this ligand in its pocket: the pocket's residues as wire, the waters and ions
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
    session.focus_area = {}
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
    _unfade(session, restyle)
    if restyle:
        _dress(shown, ligand, site, waters)


def _unfade(session, restyle: bool) -> None:
    """Take the last focus's fading away and, with *restyle*, every protein's interactions."""
    for other in session.displays:
        other.ghost = np.zeros(other.structure.n_atoms, bool)
        if restyle:
            other.show_interactions(None)


def _dress(shown, focus, site, waters) -> None:
    """Sticks for the focus, wire for its site, balls for the waters and ions; other small
    molecules hidden."""
    s = shown.structure
    polymer = np.isin(s.res_kind[s.residue_of], (AMINO, NUCLEIC))
    shown.show(~(site | waters | focus | polymer), scenes.HIDDEN)
    shown.show(site, scenes.WIRE)
    shown.show(focus, scenes.STICK)
    shown.show(waters, scenes.BALL_AND_STICK)


def on_atoms(session, masks: Mapping[str, Mask], restyle: bool = True) -> bool:
    """Focus these atoms (per protein id), whatever they are; False when there are none.

    One ligand is focused as a ligand (:func:`on_ligand`). Up to :data:`MOST_STICKS` residues
    are shown as a ligand is, with what surrounds them, the ligands there included. More (a
    chain) keep the look they have, as sticks and interactions would bury them, and only the
    rest is faded."""
    areas = []
    for shown in session.displays:
        mask = masks.get(shown.id)
        if mask is not None and (mask & shown.active).any():
            areas.append((shown, mask & shown.active))
    if not areas:
        return False
    residues = [np.unique(shown.structure.residue_of[mask]) for shown, mask in areas]
    first = areas[0][0]
    if sum(map(len, residues)) == 1 and first.structure.res_kind[residues[0][0]] == LIGAND:
        on_ligand(session, first.id, int(residues[0][0]), restyle)
        return True
    count = sum(int((~np.isin(d.structure.res_kind[rows], (WATER, ION))).sum())
                for (d, _mask), rows in zip(areas, residues, strict=True))  # fmt: skip
    dress = restyle and count <= MOST_STICKS
    session.pose = session.pose_row = session.focused = None
    _unfade(session, dress)
    for (shown, mask), rows in zip(areas, residues, strict=True):
        s, model = shown.positioned()
        named = {"focus": mask}
        whole = np.isin(s.residue_of, rows) & shown.active
        beside = select(s, FOCUS_NEAR, named=named, model=model) & shown.active
        beside |= select(s, AREA_MOLECULES, named=named, model=model) & shown.active
        site = whole
        if count <= MOST_STICKS:
            site = whole | (select(s, FOCUS_SITE, named=named, model=model) & shown.active)
        shown.ghost = ~(site | beside)
        if dress:
            balls = np.isin(s.res_kind[s.residue_of], (WATER, ION))
            _dress(shown, (whole | beside) & ~balls, site & ~balls, (site | beside) & balls)
            shown.show_interactions(mask)
    session.focus_area = {d.id: d.structure.uid[mask].tolist() for d, mask in areas}
    if restyle:
        session.touched()
    session._changed(rebuilt=True)
    session.focusChanged.emit()
    return True


def saved_area(session, saved) -> dict[str, Mask]:
    """The atoms a saved ``focus_area`` names, per protein here; what cannot be read is left
    out."""
    out = {}
    for protein, uids in saved.items() if isinstance(saved, Mapping) else ():
        shown = session.display(str(protein))
        if shown is None or not isinstance(uids, list):
            continue
        kept = [u for u in uids if isinstance(u, int)]
        out[shown.id] = np.isin(shown.structure.uid, np.array(kept, np.int64))
    return out


def in_view(session) -> tuple[np.ndarray, np.ndarray] | None:
    """Where the camera looks while something is focused: the positions of all that is not
    faded, and those of the focus itself (the ligand, pose or area). None without a focus."""
    if session.focus_area:
        masks = saved_area(session, session.focus_area)
        areas = [(d, masks[d.id]) for d in session.displays if d.visible and d.id in masks]
        kept = [d.xyz[~d.ghost] for d, _mask in areas]
        target = [d.xyz[mask] for d, mask in areas]
    else:
        id = session.pose.name if session.pose is not None else session.focused_protein()
        shown = None if id is None else session.display(id)
        if shown is None or not shown.visible:
            return None
        kept = [shown.xyz[~shown.ghost]]
        ligand = session.focused_ligand()
        target = [] if ligand is None else [ligand[0].xyz[ligand[1]]]
    if not sum(map(len, kept)):
        return None
    return np.concatenate(kept), np.concatenate([np.zeros((0, 3)), *target])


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
        hidden_kinds=shown.hidden_kinds,
        show_strength=shown.show_strength,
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
    session.focused, session.focus_area = None, {}
    pocket(session, shown, replaced, site, waters, restyle=True)
    shown.show(replaced, scenes.STICK)
    shown.ghost = ~(site | waters)
    session.pose, session.pose_row, session._posed_in = display, oid, s
    session.pose_smiles = torsions.pose_smiles(mol)  # its own bond orders, when graded
    session._pose_atoms = mine
    session._changed(rebuilt=True)
    session.focusChanged.emit()
    return True
