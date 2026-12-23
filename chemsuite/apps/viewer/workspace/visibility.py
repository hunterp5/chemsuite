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

"""Showing and hiding a part of a protein: what the eyes in the structures list do.

A structure's eye is over its parts': hiding it takes them all off the screen, and showing it
again brings back exactly the ones that were drawn (:func:`set_structure_shown`). Drawing a
part of a hidden structure brings the structure back with that part alone.

This is the drawing alone. Whether a part is *included* in Prepare, Minimize and Dock is
:mod:`.parts`, an undoable edit of the document; hiding is a look, like showing a structure
or coloring it, so it is saved with the document but is no undo step. A hidden atom is not
drawn, not picked and not selected (:attr:`~.display.Display.active`), while a calculation
still reads it (:attr:`~.display.Display.included`).
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from .session import WorkbenchSession

#: how much of a part is drawn
NONE, SOME, ALL = 0, 1, 2


def shown_state(session: WorkbenchSession, protein: str, atoms: np.ndarray) -> int:
    """Whether all of *atoms* is drawn, some of it, or none (:data:`ALL`, :data:`SOME`,
    :data:`NONE`); ALL for no atoms at all. A part of a hidden structure is drawn in nothing:
    the structure's eye is over its parts'."""
    shown = session.display(protein)
    if shown is None or not atoms.any():
        return ALL
    if not shown.visible:
        return NONE
    drawn = shown.shown_atoms()[atoms & shown.located]
    if not len(drawn) or not drawn.any():
        return NONE
    return ALL if drawn.all() else SOME


def structure_state(session: WorkbenchSession, protein: str) -> int:
    """Whether the whole structure is drawn, some of it, or none. A structure hidden is NONE
    whatever its parts hold, which they keep for when it is shown again; one shown with a part
    hidden by hand is SOME. A part drawn in no style (a file's waters) does not make it SOME:
    only hiding by hand does."""
    shown = session.display(protein)
    if shown is None:
        return ALL
    if not shown.visible:
        return NONE
    located = shown.located
    if not (located & ~shown.hidden).any():
        return NONE
    return SOME if (located & shown.hidden).any() else ALL


def set_structure_shown(session: WorkbenchSession, protein: str, on: bool) -> bool:
    """Draw the structure *protein* (*on*) or hide it; False when nothing changed.

    Hiding it takes its parts off the screen without touching what each part holds, so
    showing it again brings back exactly what was drawn. Showing one that is drawn in part
    (its eye half open) draws the rest, as a part's eye does."""
    return set_structures_shown(session, [protein], on)


def set_structures_shown(session: WorkbenchSession, proteins: Sequence[str], on: bool) -> bool:
    """:func:`set_structure_shown` for several structures, the listeners told once (a group's
    eye)."""
    changed = False
    for protein in proteins:
        shown = session.display(protein)
        if shown is None:
            continue
        if on and shown.visible and shown.hidden.any():  # half drawn: the rest comes back
            changed |= set_shown(session, protein, shown.hidden.copy(), True)
        changed |= shown.visible != on
    session.set_visible_many(list(proteins), on)
    return changed


def set_shown(
    session: WorkbenchSession, protein: str, atoms: np.ndarray, on: bool, hydrogens: bool = True
) -> bool:
    """Draw *atoms* of *protein* (*on*) or hide them; False when nothing changed. With
    *hydrogens*, a hydrogen follows the heavy atom it is bonded to."""
    shown = session.display(protein)
    if shown is None or not atoms.any():
        return False
    mask = np.asarray(atoms, dtype=bool)
    if hydrogens:
        mask = mask | _hydrogens_of(session, protein, mask)
    if on and not shown.visible:
        # a part drawn under a hidden structure: the structure comes back with that part
        # alone, since what it held is what the user has just said they do not want to see
        shown.set_hidden(shown.located & ~mask)
        shown.unhide(mask)
        session.set_visible(protein, True)
        return True
    changed = shown.unhide(mask) if on else shown.hide(mask)
    if changed:
        session.touched()
        session.built()  # the scene is made again and the view redraws
    return changed


def _hydrogens_of(session: WorkbenchSession, protein: str, atoms: np.ndarray) -> np.ndarray:
    """The hydrogens bonded to *atoms*, so hiding a residue hides the hydrogens on it even
    where a selection expression named only the heavy atoms."""
    from chemsuite.apps.viewer.look import scene as scenes

    shown = session.display(protein)
    if shown is None:
        return np.zeros(0, bool)
    parents = scenes.hydrogen_parents(shown.structure)
    out = np.zeros(shown.structure.n_atoms, bool)
    bonded = parents >= 0
    out[bonded] = atoms[parents[bonded]]
    return out
