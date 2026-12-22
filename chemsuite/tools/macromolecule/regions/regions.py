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
"""Structure ▸ Annotate: each protein's chains searched for family members, the landmarks
found kept with the document, listed under their chains in the viewer's Structures list and
colored on the protein's ribbon (docs/FAMILY_PLAN.md, F2).

The search runs only when asked (the menu item, or a domain's Search Again), as a quick job; a
result is kept only if the protein still has the structure the job was given, and every region
of what it found is colored at once, the last search's colors taken off first. What it found
is kept (``MacromoleculeWorkspace.family_regions``), never searched again on load.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import QUICK
from chemsuite.core.wording import plural
from chemsuite.macromolecule.look.display import Display
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.structure.sequence import one_letter
from chemsuite.macromolecule.ui.regions import Calls, Place, outer_first
from chemsuite.macromolecule.workspace import painting
from chemsuite.macromolecule.workspace.regions import (
    FamilyRegions,
    Record,
    domain_residues,
    records_from,
    residues_of,
    stale,
)

from ..tool import TOOL_ID, macromolecule_workspace, say

if TYPE_CHECKING:
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel


def _regions(ctx: ToolContext) -> FamilyRegions:
    return macromolecule_workspace(ctx).family_regions


# -- searching -----------------------------------------------------------------------------------
def run_search(ctx: ToolContext, then: Callable[[], None] = lambda: None):
    """Search every protein in the viewer, in a quick job; the records found replace each
    protein's last ones, and *then* is called."""
    session = macromolecule_workspace(ctx).session()
    given = {d.id: d.structure for d in session.displays}
    if not given:
        say(ctx, "There is no protein to search")
        return None

    def work(job) -> dict[str, list[Record]]:
        from chemsuite.macromolecule.families import data, search

        titles = {f.key: (f.title, f.numbering, f.version) for f in data.families()}
        out = {}
        for protein, structure in given.items():
            if job.cancel_token.cancelled:
                break
            hits = search.search(structure, cancel=lambda: job.cancel_token.cancelled)
            out[protein] = records_from(structure, protein, hits, titles)
        return out

    def done(found: dict[str, list[Record]]) -> None:
        say(ctx, keep(ctx, given, found))
        then()

    return ctx.run("Searching for protein families…", work, done, lane=QUICK)


def keep(ctx: ToolContext, given: dict[str, Structure], found: dict[str, list[Record]]) -> str:
    """Keep what a search *found*, for each protein whose structure is still the one it was
    given; returns what to say."""
    session = macromolecule_workspace(ctx).session()
    kept = _regions(ctx)
    domains = 0
    for protein, records in found.items():
        shown = session.display(protein)
        if shown is None or shown.structure is not given[protein]:
            continue  # changed or removed while it was searched: the result is not its own
        paint_all(ctx, kept.of(protein), False)  # the last search's colors given back
        kept.put(protein, records)
        paint_all(ctx, records, True)
        domains += sum(len(r.domains) for r in records)
    if not domains:
        return "No protein family found"
    titles = sorted({r.title.lower() for records in found.values() for r in records})
    return f"{plural(domains, ' and '.join(titles) + ' domain')} found"


# -- what the rows ask --------------------------------------------------------------------------
def _residues(ctx: ToolContext, place: Place) -> tuple[Display, np.ndarray] | None:
    shown = macromolecule_workspace(ctx).session().display(place.record.protein)
    if shown is None:
        return None
    if place.region is None:
        return shown, domain_residues(shown.structure, place.record, place.domain)
    return shown, residues_of(shown.structure, place.region)


def runs(structure: Structure, residues: np.ndarray) -> str:
    """Residues as runs of consecutive numbers in one chain: ``G50–G55, K72``."""
    parts: list[list[int]] = []
    for r in residues.tolist():
        last = parts[-1][-1] if parts else -1
        if (parts and structure.chain_of[r] == structure.chain_of[last]
                and structure.res_seq[r] == structure.res_seq[last] + 1):  # fmt: skip
            parts[-1].append(r)
        else:
            parts.append([r])

    def name(r: int) -> str:
        return f"{one_letter(str(structure.res_name[r]))}{structure.res_seq[r]}"

    return ", ".join(name(p[0]) if len(p) == 1 else f"{name(p[0])}–{name(p[-1])}" for p in parts)


def places_of(record: Record) -> list[Place]:
    return [Place(record, number, region) for number, domain in enumerate(record.domains)
            for region in domain.regions]  # fmt: skip


def paint_all(ctx: ToolContext, records: list[Record], on: bool) -> None:
    """Color (*on*) or give back every region of *records* that can be, outer ones first when
    coloring so nested ones show over them."""
    usable = [r for r in records if not (on and is_stale(ctx, r))]  # colors go back from any
    places = [p for r in usable for p in places_of(r) if p.region.uids]
    for place in outer_first(places, on):
        if showing(ctx, place) != on:
            toggle(ctx, place, on)


def _shown_beside(ctx: ToolContext, place: Place, *, inside: bool) -> list[Place]:
    """The regions nested in *place* (*inside*), or those it is nested in, that show their
    color; the smallest first."""
    mine = set(place.region.uids)
    found = []
    for other in place.record.domains[place.domain].regions:
        theirs = set(other.uids)
        nested = theirs < mine if inside else mine < theirs
        beside = Place(place.record, place.domain, other)
        if theirs and nested and showing(ctx, beside):
            found.append(beside)
    return outer_first(found, on=False)


def _less_nested(ctx: ToolContext, place: Place, shown: Display, residues: np.ndarray):
    """*residues* of *place* but for those of a region nested in it that shows its own color."""
    for inner in _shown_beside(ctx, place, inside=True):
        residues = np.setdiff1d(residues, residues_of(shown.structure, inner.region))
    return residues


def toggle(ctx: ToolContext, place: Place, on: bool) -> None:
    """Color *place*'s ribbon (a nested region that shows stays over it), or take the color
    away."""
    session = macromolecule_workspace(ctx).session()
    found = _residues(ctx, place)
    if found is None:
        return
    shown, residues = found
    protein, rgb = place.record.protein, place.region.rgb
    if on:
        painting.show(session, protein, _less_nested(ctx, place, shown, residues), rgb)
    else:
        around = _shown_beside(ctx, place, inside=False)
        under = around[0].region.rgb if around else None
        painting.hide(session, protein, residues, rgb, under)


def showing(ctx: ToolContext, place: Place) -> bool:
    """Whether *place*'s color shows on its protein's ribbon: on every residue of it, apart from
    those of a region nested in it (the APE in the activation loop) that shows its own."""
    found = _residues(ctx, place)
    if found is None:
        return False
    shown, residues = found
    return painting.showing(shown, _less_nested(ctx, place, shown, residues), place.region.rgb)


def atoms_of(ctx: ToolContext, place: Place) -> np.ndarray:
    """The drawn atoms of a region or a whole domain, a mask over its protein's."""
    found = _residues(ctx, place)
    if found is None:
        return np.zeros(0, bool)
    shown, residues = found
    return np.isin(shown.structure.residue_of, residues) & shown.active


def conformation(ctx: ToolContext, record: Record, number: int) -> tuple[str, str]:
    """Domain *number* of *record*'s conformation as its atoms stand now (the model or MD
    frame shown): its label and a tooltip with what it was read from."""
    from chemsuite.macromolecule.families import conformation as kinase

    shown = macromolecule_workspace(ctx).session().display(record.protein)
    domain = record.domains[number]
    if shown is None or record.family != "kinase" or not domain.anchors:
        return "", ""
    s = shown.structure
    index = s.indices(np.array(list(domain.anchors.values()), np.int64))
    found = {key: int(s.residue_of[i]) for key, i in zip(domain.anchors, index, strict=True)
             if i >= 0}  # fmt: skip
    state = kinase.classify(s, found, shown.xyz, shown.active)
    lines = []
    if state.spatial:
        lines.append(f"DFG Phe Cζ to αC-Glu(+4) Cα {state.d1:.1f} Å, to β3-Lys Cα "
                     f"{state.d2:.1f} Å")  # fmt: skip
    if state.cluster:
        lines.append(f"Dihedral distance to the nearest {state.spatial} centroid "
                     f"{state.distance:.2f} (noise past {kinase.NOISE})")  # fmt: skip
    if state.ac:
        lines.append(f"β3-Lys Cβ to αC-Glu Cβ {state.ac_distance:.1f} Å")
    if state.active:
        lines.append("BLAminus with αC in: the active conformation")
    if state.note:
        lines.append("⚠ " + state.note)
    lines.append("Modi & Dunbrack, PNAS 2019")
    return state.label, "\n".join(lines)


def is_stale(ctx: ToolContext, record: Record) -> bool:
    shown = macromolecule_workspace(ctx).session().display(record.protein)
    return shown is None or stale(record, shown.structure)


def residue_text(ctx: ToolContext, place: Place) -> str:
    """A region's residues as runs, with its generic labels (``D130–Y132 · 3.49–3.51``)
    when the family has them; a whole domain's first and last."""
    found = _residues(ctx, place)
    if found is None or not len(found[1]):
        return ""
    if place.region is None:
        return "–".join(runs(found[0].structure, found[1][[k]]) for k in (0, -1))
    text = runs(found[0].structure, found[1])
    tags = [tag for tag in place.region.labels if tag]
    if tags:
        text += f" · {tags[0]}" if len(tags) == 1 else f" · {tags[0]}–{tags[-1]}"
    return text


def _look_changed(ctx: ToolContext, callback: Callable[[], None]) -> Callable[[], None]:
    session = macromolecule_workspace(ctx).session()
    stops = [session.lookChanged.connect(callback), session.sceneChanged.connect(callback)]

    def stop() -> None:
        for one in stops:
            one()

    return stop


# -- the rows -----------------------------------------------------------------------------------
def attach(ctx: ToolContext, viewer: MacromoleculePanel) -> Callable[[], None]:
    """List what is found under the chains of *viewer*'s Structures list; returns what stops it
    (when the viewer closes)."""
    calls = Calls(
        search=lambda: family_regions(ctx),
        toggle=lambda place, on: toggle(ctx, place, on),
        showing=lambda place: showing(ctx, place),
        stale=lambda record: is_stale(ctx, record),
        residues=lambda place: residue_text(ctx, place),
        atoms=lambda place: atoms_of(ctx, place),
        look_changed=lambda callback: _look_changed(ctx, callback),
        conformation=lambda record, number: conformation(ctx, record, number),
    )
    return viewer.tree.annotate(_regions(ctx), calls)


def _viewer(ctx: ToolContext) -> MacromoleculePanel | None:
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    viewer = ctx.find_panel(TOOL_ID, front=False)
    return viewer if isinstance(viewer, MacromoleculePanel) else None


def family_regions(ctx: ToolContext):
    """Structure ▸ Annotate: search, then open the list on what was found."""

    def found() -> None:
        viewer = _viewer(ctx)
        if viewer is not None and _regions(ctx):
            viewer.structures.fold(False)
            viewer.tree.open_annotations()

    return run_search(ctx, found)
