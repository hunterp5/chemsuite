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

"""A simulation's box and solvent, drawn over its protein (MD_PLAN, System Builder).

A built system, or a run playing, can show the periodic cell it is in and the water and ions
solvation added. The bridge reads them from the system's files and hands them here already in
the view's frame: the solvent as a structure of its own, drawn by a :class:`~..look.display.
Display` that is not an asset (like the pose's), and the cell as its vectors, its center and the
transform onto the protein. While a run plays, the solvent has frames of its own and the cell
one per frame (a barostat lets the box breathe), stepped with the protein's
(:meth:`Solvation.frame_of`).

Nothing here is saved: the Systems and Simulations panes say what is shown, and bring it back.
The solvent display takes no part in selection, measuring, the tree or the models bar.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from chemsuite.macromolecule.look import display as displays
from chemsuite.macromolecule.look import scene as scenes
from chemsuite.macromolecule.structure.model import ION, WATER

#: the solvent display's id: this, then its protein's
SOLVENT = "solvent:"


@dataclass
class Shown:
    """What one protein shows of a system: whose (*source*: a built system's key, or a run's),
    the solvent's display, and the cell — (3, 3) vectors, (3,) center and a 4×4 transform, or
    one of each per frame while a run plays — with whether each is drawn."""

    source: str
    solvent: displays.Display | None
    vectors: np.ndarray
    center: np.ndarray
    transform: np.ndarray
    box: bool = True
    water: bool = True
    played: bool = False  # a run's: drawn only while that run plays over the protein

    def cell(self, frame: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The cell's vectors, center and transform at *frame* (the last one past the end)."""
        if self.vectors.ndim == 2:
            return self.vectors, self.center, self.transform
        k = min(max(frame, 0), len(self.vectors) - 1)
        return self.vectors[k], self.center[k], self.transform[k]


class Solvation:
    """The box and solvent each protein shows, by protein id."""

    def __init__(self) -> None:
        self.of: dict[str, Shown] = {}

    def put(self, protein: str, shown: Shown) -> None:
        self.of[protein] = shown

    def remove(self, protein: str) -> bool:
        return self.of.pop(protein, None) is not None

    def get(self, protein: str) -> Shown | None:
        return self.of.get(protein)

    def showing(self, source: str) -> str | None:
        """The protein *source* (a system or run) is shown over, or None."""
        return next((p for p, shown in self.of.items() if shown.source == source), None)

    def holds(self, shown: displays.Display) -> bool:
        """Whether *shown* is one of the solvent displays."""
        return any(s.solvent is shown for s in self.of.values())

    def drawn(self, proteins: Sequence[displays.Display]) -> list[displays.Display]:
        """The solvent displays to draw: those whose water is on, over a protein shown."""
        visible = self._over(proteins)
        out = []
        for protein, shown in self.of.items():
            if shown.solvent is None or not shown.water or protein not in visible:
                continue
            solvent = shown.solvent
            if solvent.frames is not None:  # a run's water, stepped with its protein
                solvent.set_frame(min(self.frame_of(visible[protein], shown), solvent.n_frames - 1))
            out.append(solvent)
        return out

    def cells(self, proteins: Sequence[displays.Display]):
        """Each cell to draw, (vectors, center, transform), over a protein shown."""
        visible = self._over(proteins)
        return [shown.cell(self.frame_of(visible[p], shown))
                for p, shown in self.of.items() if shown.box and p in visible]  # fmt: skip

    def _over(self, proteins: Sequence[displays.Display]) -> dict[str, displays.Display]:
        """The proteins visible, by id, that what they hold may be drawn over: a run's box and
        solvent only while that run plays."""
        return {d.id: d for d in proteins if d.visible and d.id in self.of
                and (not self.of[d.id].played or d.played == self.of[d.id].source)}  # fmt: skip

    @staticmethod
    def frame_of(protein: displays.Display, shown: Shown) -> int:
        """The frame of *shown* that goes with what *protein* shows: its own frame while the
        same run plays over it, the first otherwise."""
        if protein.frames is not None and protein.played == shown.source:
            return protein.frame
        return 0


def solvent_display(protein: displays.Display, structure, frames=None, frame_ps: float = 0.0,
                    source: str = "") -> displays.Display:  # fmt: skip
    """A display of *structure* (the solvent) for *protein*: the water as wire and the ions as
    balls, and *frames* (k, m, 3) to step with the protein's run, if any."""
    shown = displays.Display(SOLVENT + protein.id, protein.name, structure,
                             hydrogens=scenes.ALL_H, deferred=protein.deferred)  # fmt: skip
    s = shown.structure
    kind = s.res_kind[s.residue_of]
    shown.show_cartoon(np.ones(s.n_atoms, bool), False)
    shown.show(kind == WATER, scenes.WIRE)
    shown.show(kind == ION, scenes.BALL_AND_STICK)
    if frames is not None and len(frames):
        shown.play(frames, frame_ps, source)
    return shown
