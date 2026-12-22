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

This is the drawing alone. Whether a part is *included* in Prepare, Minimize and Dock is
:mod:`.parts`, an undoable edit of the document; hiding is a look, like showing a structure
or coloring it, so it is saved with the document but is no undo step. A hidden atom is not
drawn, not picked and not selected (:attr:`~.display.Display.active`), while a calculation
still reads it (:attr:`~.display.Display.included`).
"""

from __future__ import annotations

import numpy as np

from .session import WorkbenchSession

#: how much of a part is drawn
NONE, SOME, ALL = 0, 1, 2


def shown_state(session: WorkbenchSession, protein: str, atoms: np.ndarray) -> int:
    """Whether all of *atoms* is drawn, some of it, or none (:data:`ALL`, :data:`SOME`,
    :data:`NONE`); ALL for no atoms at all."""
    shown = session.display(protein)
    if shown is None or not atoms.any():
        return ALL
    drawn = shown.shown_atoms()[atoms & shown.located]
    if not len(drawn) or not drawn.any():
        return NONE
    return ALL if drawn.all() else SOME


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
    changed = shown.unhide(mask) if on else shown.hide(mask)
    if changed:
        session.touched()
        session.built()  # the scene is made again and the view redraws
    return changed


def _hydrogens_of(session: WorkbenchSession, protein: str, atoms: np.ndarray) -> np.ndarray:
    """The hydrogens bonded to *atoms*, so hiding a residue hides the hydrogens on it even
    where a selection expression named only the heavy atoms."""
    from chemsuite.macromolecule.look import scene as scenes

    shown = session.display(protein)
    if shown is None:
        return np.zeros(0, bool)
    parents = scenes.hydrogen_parents(shown.structure)
    out = np.zeros(shown.structure.n_atoms, bool)
    bonded = parents >= 0
    out[bonded] = atoms[parents[bonded]]
    return out
