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

from chemsuite.app.shell.jobs import QUICK
from chemsuite.core.wording import plural
from chemsuite.macromolecule.look.display import Display
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.structure.sequence import runs
from chemsuite.macromolecule.ui.regions import Calls, Place, outer_first
from chemsuite.macromolecule.workspace import painting, residue_groups
from chemsuite.macromolecule.workspace.regions import (
    FamilyRegions,
    Record,
    domain_residues,
    records_from,
    residues_of,
    stale,
)

from ..context import ViewerContext
from ..tool import TOOL_ID, macromolecule_workspace, say

if TYPE_CHECKING:
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel


def _regions(ctx: ViewerContext) -> FamilyRegions:
    return macromolecule_workspace(ctx).family_regions


# -- searching -----------------------------------------------------------------------------------
def run_search(ctx: ViewerContext, then: Callable[[], None] = lambda: None):
    """Search every protein in the viewer, in a quick job; the records found replace each
    protein's last ones, and *then* is called."""
    session = macromolecule_workspace(ctx).session()
    given = {d.id: d.structure for d in session.displays}
    if not given:
        say(ctx, "There is no protein to search")
        return None

    def work(job) -> dict[str, list[Record]]:
        from chemsuite.macromolecule.families import data, search

        families = {f.key: f for f in data.families()}
        out = {}
        for protein, structure in given.items():
            if job.cancel_token.cancelled:
                break
            hits = search.search(structure, cancel=lambda: job.cancel_token.cancelled)
            out[protein] = records_from(structure, protein, hits, families)
        return out

    def done(found: dict[str, list[Record]]) -> None:
        say(ctx, keep(ctx, given, found))
        then()

    return ctx.run("Searching for protein families…", work, done, lane=QUICK)


def keep(ctx: ViewerContext, given: dict[str, Structure], found: dict[str, list[Record]]) -> str:
    """Keep what a search *found*, for each protein whose structure is still the one it was
    given; returns what to say."""
    session = macromolecule_workspace(ctx).session()
    kept = _regions(ctx)
    domains = 0
    for protein, records in found.items():
        shown = session.display(protein)
        if shown is None or shown.structure is not given[protein]:
            continue  # changed or removed while it was searched: the result is not its own
        groups = residue_groups.lift(session, protein)  # the user's groups stay on top
        paint_all(ctx, kept.of(protein), False)  # the last search's colors given back
        kept.put(protein, records)
        paint_all(ctx, records, True)
        residue_groups.lay(session, groups)
        domains += sum(len(r.domains) for r in records)
    if not domains:
        return "No protein family found"
    titles = sorted({_in_a_sentence(r.title) for records in found.values() for r in records})
    return f"{plural(domains, ' and '.join(titles) + ' domain')} found"


def _in_a_sentence(title: str) -> str:
    """``Protein kinase`` as ``protein kinase``; ``GPCR class A`` and ``Ras-like`` as they are."""
    named = title[1:2].isupper() or title.startswith("Ras")
    return title if named else title[:1].lower() + title[1:]


# -- what the rows ask --------------------------------------------------------------------------
def _residues(ctx: ViewerContext, place: Place) -> tuple[Display, np.ndarray] | None:
    shown = macromolecule_workspace(ctx).session().display(place.record.protein)
    if shown is None:
        return None
    if place.region is None:
        return shown, domain_residues(shown.structure, place.record, place.domain)
    return shown, residues_of(shown.structure, place.region)


def places_of(record: Record) -> list[Place]:
    return [Place(record, number, region) for number, domain in enumerate(record.domains)
            for region in domain.regions]  # fmt: skip


def paint_all(ctx: ViewerContext, records: list[Record], on: bool) -> None:
    """Color (*on*) or give back every region of *records* that can be, outer ones first when
    coloring so smaller ones show over them."""
    usable = [r for r in records if not (on and is_stale(ctx, r))]  # colors go back from any
    places = [p for r in usable for p in places_of(r) if p.region.uids]
    for place in outer_first(places, on):
        if showing(ctx, place) != on:
            toggle(ctx, place, on)


def _layers(ctx: ViewerContext, place: Place) -> tuple[Display, list[painting.Layer]] | None:
    """The regions of *place*'s domain as its protein's ribbon has them now."""
    shown = macromolecule_workspace(ctx).session().display(place.record.protein)
    if shown is None:
        return None
    return shown, painting.read(shown, place.record.domains[place.domain].regions)


def _layer(layers: list[painting.Layer], place: Place) -> painting.Layer:
    return next(layer for layer in layers if layer.region.key == place.region.key)


def toggle(ctx: ViewerContext, place: Place, on: bool) -> None:
    """Color *place*'s ribbon (a smaller region that shows stays over it), or take the color
    away, each residue going back to the region under it."""
    session = macromolecule_workspace(ctx).session()
    found = _layers(ctx, place)
    if found is None:
        return
    shown, layers = found
    layer = _layer(layers, place)
    protein, rgb = place.record.protein, place.region.rgb
    if on:
        painting.show(session, protein, layer.clear, rgb)
    else:
        under = painting.under(shown, layers, place.region.key)
        painting.hide(session, protein, layer.residues, rgb, under)


def showing(ctx: ViewerContext, place: Place) -> bool:
    """Whether *place*'s color shows on its protein's ribbon: on every residue of it, apart from
    those of a smaller region (the APE in the activation loop) that shows its own."""
    found = _layers(ctx, place)
    return found is not None and _layer(found[1], place).on


def atoms_of(ctx: ViewerContext, place: Place) -> np.ndarray:
    """The drawn atoms of a region or a whole domain, a mask over its protein's."""
    found = _residues(ctx, place)
    if found is None:
        return np.zeros(0, bool)
    shown, residues = found
    return np.isin(shown.structure.residue_of, residues) & shown.active


def conformation(ctx: ViewerContext, record: Record, number: int) -> tuple[str, str]:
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
    state = kinase.classify(s, found, shown.xyz, shown.included)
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


def is_stale(ctx: ViewerContext, record: Record) -> bool:
    shown = macromolecule_workspace(ctx).session().display(record.protein)
    return shown is None or stale(record, shown.structure)


def residue_text(ctx: ViewerContext, place: Place) -> str:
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


def _look_changed(ctx: ViewerContext, callback: Callable[[], None]) -> Callable[[], None]:
    session = macromolecule_workspace(ctx).session()
    stops = [session.lookChanged.connect(callback), session.sceneChanged.connect(callback)]

    def stop() -> None:
        for one in stops:
            one()

    return stop


# -- the rows -----------------------------------------------------------------------------------
def attach(ctx: ViewerContext, viewer: MacromoleculePanel) -> Callable[[], None]:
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


def _viewer(ctx: ViewerContext) -> MacromoleculePanel | None:
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    viewer = ctx.find_panel(TOOL_ID, front=False)
    return viewer if isinstance(viewer, MacromoleculePanel) else None


def family_regions(ctx: ViewerContext):
    """Structure ▸ Annotate: search, then open the list on what was found."""

    def found() -> None:
        viewer = _viewer(ctx)
        if viewer is not None and _regions(ctx):
            viewer.structures.fold(False)
            viewer.tree.open_annotations()

    return run_search(ctx, found)
