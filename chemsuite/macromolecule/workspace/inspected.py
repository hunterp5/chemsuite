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
"""A residue being looked at from a report: shown as sticks, with where it was as a ghost.

Clicking a line of the preparation report shows its residue as sticks (unfaded, if a Focus
faded it). When the protein was made from another one (a prepared or minimized copy names its
source), the same atoms, matched by uid, are drawn faded where they were in the source, so a
flip or a minimization's move can be seen; nothing is drawn when they did not move. Looking at
another residue, or stopping, puts the last one back as it was. Nothing here is saved.

The session holds one :class:`Inspection`; its :meth:`~Inspection.drawn` ghost is drawn with the
proteins (:meth:`WorkbenchSession.all_displays`).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from chemsuite.macromolecule.look import display as displays
from chemsuite.macromolecule.look import scene as scenes

if TYPE_CHECKING:
    from .session import WorkbenchSession

#: the ghost's display id: this, then its protein's
BEFORE = "before:"
#: atoms that moved less than this (Å) are not worth a ghost
MOVED = 0.1


class Inspection:
    """At most one residue looked at, and how its atoms were shown before."""

    def __init__(self) -> None:
        self.shown: displays.Display | None = None  # the protein's display
        self.atoms: np.ndarray | None = None  # the residue's atoms there
        self.styles: np.ndarray | None = None  # how they were shown
        self.ghost: np.ndarray | None = None  # the display's ghost mask, as it was
        self.faded: np.ndarray | None = None  # whether they were faded in it
        self.before: displays.Display | None = None  # where they were, faded

    def drawn(self, shown: list[displays.Display]) -> list[displays.Display]:
        """The ghost, while its protein is shown (and not replaced since)."""
        if self.before is None or self.shown is None:
            return []
        if not any(d is self.shown for d in shown) or not self.shown.visible:
            return []
        return [self.before]


def look_at(session: WorkbenchSession, protein: str, residue: int, source: str = "") -> bool:
    """Show *residue* of *protein* as sticks, and where its atoms were in *source* (the protein
    it was made from, if any) as a ghost. False when there is no such residue."""
    stop(session, redraw=False)
    shown = session.display(protein)
    if shown is None:
        session.built()
        return False
    s = shown.structure
    atoms = (s.residue_of == residue) & shown.active
    if not atoms.any():
        session.built()
        return False
    now = session.inspection
    now.shown, now.atoms = shown, atoms
    now.styles = shown.styles[atoms].copy()
    now.ghost, now.faded = shown.ghost, shown.ghost[atoms].copy()
    shown.show(atoms, scenes.STICK)
    shown.ghost[atoms] = False
    now.before = _before(session, shown, atoms, source)
    session.built()
    return True


def stop(session: WorkbenchSession, redraw: bool = True) -> None:
    """Put the residue looked at back as it was shown, and drop its ghost."""
    now = session.inspection
    shown, atoms = now.shown, now.atoms
    if shown is not None and atoms is not None and session.display(shown.id) is shown:
        if now.styles is not None:
            shown.styles[atoms] = now.styles
            shown.touch("geometry")
        if now.ghost is shown.ghost and now.faded is not None:  # no Focus came or went since
            shown.ghost[atoms] = now.faded
    session.inspection = Inspection()
    if redraw and shown is not None:
        session.built()


def _before(
    session: WorkbenchSession, shown: displays.Display, atoms: np.ndarray, source: str
) -> displays.Display | None:
    """The atoms of *atoms* that *source* has too, where they are there, as faded sticks; None
    when there is no source or none of them moved."""
    earlier = session.display(source) if source else None
    if earlier is None:
        return None
    t = earlier.structure
    found = t.indices(shown.structure.uid[atoms])
    mine = np.flatnonzero(atoms)[found >= 0]
    found = found[found >= 0]  # atoms Prepare built have no earlier place
    if not len(found):
        return None
    moved = np.linalg.norm(earlier.xyz[found] - shown.xyz[mine], axis=1)
    if not (moved > MOVED).any():
        return None
    keep = np.zeros(t.n_atoms, bool)
    keep[found] = True
    part = t.subset(keep)
    ghost = displays.Display(BEFORE + shown.id, shown.name, part, model=earlier.model,
                             hydrogens=shown.hydrogens, deferred=session.deferred)  # fmt: skip
    everything = np.ones(part.n_atoms, bool)
    ghost.show_cartoon(everything, False)
    ghost.show(everything, scenes.STICK)
    ghost.ghost[:] = True
    return ghost
