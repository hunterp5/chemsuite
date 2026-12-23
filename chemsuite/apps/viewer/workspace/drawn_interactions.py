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
"""Which interactions the session's proteins draw: those of the ligands or the selection with
what is around them, those within the protein, and which kinds of either. Each is a switch of
its own on every :class:`~chemsuite.apps.viewer.look.display.Display`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from chemsuite.apps.viewer.ligands.interactions import describe
from chemsuite.apps.viewer.structure.model import AMINO, LIGAND

if TYPE_CHECKING:
    from chemsuite.apps.viewer.look.display import Display

    from .session import WorkbenchSession


def show(session: WorkbenchSession, on: bool) -> None:
    """Show the interactions of the selection, or of every ligand when nothing is selected;
    ``on=False`` hides them."""
    selected = session.selected_count() > 0
    for shown in session.displays:
        if not on or not shown.visible:
            shown.show_interactions(None)
        elif selected:
            shown.show_interactions(shown.selected if shown.selected.any() else None)
        else:
            s = shown.structure
            shown.show_interactions(s.res_kind[s.residue_of] == LIGAND)
    _redraw(session)


def show_in_protein(session: WorkbenchSession, on: bool) -> None:
    """Show the interactions within the protein of the selected residues, or of every residue
    when no amino acid is selected; ``on=False`` hides them."""
    amino = [d.structure.res_kind[d.structure.residue_of] == AMINO for d in session.displays]
    chosen = [d.selected & mask for d, mask in zip(session.displays, amino, strict=True)]
    if not any(mask.any() for mask in chosen):
        chosen = amino
    for shown, mask in zip(session.displays, chosen, strict=True):
        shown.show_protein_interactions(mask if on and shown.visible else None)
    _redraw(session)


def show_backbone_hbonds(session: WorkbenchSession, on: bool) -> None:
    """Draw the hydrogen bonds between backbones among the protein's own, or leave them out."""
    for shown in session.displays:
        shown.backbone_hbonds = on
    _redraw(session)


def show_kind(session: WorkbenchSession, kind: int, on: bool) -> None:
    """Draw this kind of interaction (:mod:`~chemsuite.apps.viewer.ligands.interactions`), or
    leave it out."""
    for shown in session.displays:
        shown.hidden_kinds = shown.hidden_kinds - {kind} if on else shown.hidden_kinds | {kind}
    _redraw(session)


def show_strength(session: WorkbenchSession, on: bool) -> None:
    """Put a collar on each interaction line as long as its strength, or take them off."""
    for shown in session.displays:
        shown.show_strength = on
    _redraw(session)


def follow(new: Display, other: Display) -> None:
    """A protein just added draws the kinds *other* does: the menu's ticks are for all."""
    new.hidden_kinds, new.backbone_hbonds = other.hidden_kinds, other.backbone_hbonds


def of_atom(session: WorkbenchSession, protein: str, atom: int) -> list[str]:
    """The shown interactions this atom takes part in, in words."""
    shown = session.shown(protein)
    if shown is None or shown not in session.scene.displays:
        return []
    found = session.scene.interactions[session.scene.displays.index(shown)]
    rows = np.flatnonzero((found.a == atom) | (found.b == atom))
    return [describe(shown.structure, found, int(k)) for k in rows]


def _redraw(session: WorkbenchSession) -> None:
    session.touched()
    session._changed(rebuilt=True)
