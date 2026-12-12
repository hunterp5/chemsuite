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

"""A PCA's components played over their protein (MD_ANALYSIS_PLAN, T4a).

The last analysis of each protein that held a PCA keeps its components here, beside the
structure they were measured on. Play Mode steps one of them in the models bar as a run plays:
the medoid frame moved out to two standard deviations along the component and back
(:meth:`~chemsuite.macromolecule.simulate.analysis.pca.Principal.frames`). A mode is never saved
with the document, and it takes the place of a run playing over the same protein.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.simulate.analysis import engine
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace import played as playing

from ...tool import macromolecule_workspace, say
from .. import played

#: a mode's key, as the protein's display holds what plays: ``mode:<protein>:<n>``
PREFIX = "mode:"
#: frames a mode plays, out and back
FRAMES = 40
#: standard deviations a mode goes out to each way
AMPLITUDE = 2.0


@dataclass(frozen=True)
class Kept:
    """A protein's last components: the structure they were measured on, and each PCA's."""

    structure: Structure
    components: tuple[engine.Components, ...]


_KEPT: dict[str, Kept] = {}


def remember(protein: str, s: Structure, components: Sequence[engine.Components]) -> None:
    """Keep *protein*'s components of its last analysis (forgotten when it had none)."""
    if components:
        _KEPT[protein] = Kept(s, tuple(components))
    else:
        _KEPT.pop(protein, None)


def titles(protein: str) -> list[str]:
    """Each mode *protein* can play, in order: ``PC1 (42.1%)``, its measure's name first when
    there are several PCAs."""
    kept = _KEPT.get(protein)
    if kept is None:
        return []
    out = []
    for made in kept.components:
        for j, share in enumerate(made.found.variance[: len(made.found.sigma)]):
            title = f"PC{j + 1} ({share:.1f}%)"
            out.append(f"{made.name} · {title}" if len(kept.components) > 1 else title)
    return out


def play(ctx: ToolContext, protein: str, index: int) -> bool:
    """Play mode *index* (counted over :func:`titles`) over *protein*."""
    kept = _KEPT.get(protein)
    session = macromolecule_workspace(ctx).session()
    shown = session.display(protein)
    if kept is None or shown is None:
        return False
    if shown.structure is not kept.structure:
        say(ctx, f"{protein} changed since it was analyzed: analyze it again to play its modes")
        return False
    n = index
    for made in kept.components:
        count = len(made.found.sigma)
        if n < count:
            if shown.played and not shown.played.startswith(PREFIX):
                played.stop(ctx, shown.played)  # a run playing over the protein gives way
            frames = made.frames(n, shown.structure.xyz(shown.model), FRAMES, AMPLITUDE)
            return playing.play(session, protein, frames, 0.0, f"{PREFIX}{protein}:{index}",
                                saved=False)  # fmt: skip
        n -= count
    return False
