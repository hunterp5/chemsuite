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
found kept with the document, listed in the Annotate section at the foot of the viewer's
proteins list and colored on the protein's ribbon (docs/FAMILY_PLAN.md, F2).

The search runs only when asked (the menu item, or Search in the section), as a quick job; a
result is kept only if the protein still has the structure the job was given, and every region
of what it found is colored at once, the last search's colors taken off first. What it found
is kept (``MacromoleculeWorkspace.family_regions``), never searched again on load.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import QUICK
from chemsuite.core.wording import plural
from chemsuite.macromolecule.look.display import Display
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.structure.sequence import one_letter
from chemsuite.macromolecule.ui.regions import Calls, Place, RegionsSection, outer_first
from chemsuite.macromolecule.workspace import painting
from chemsuite.macromolecule.workspace.regions import (
    FamilyRegions,
    Record,
    records_from,
    residues_of,
    stale,
)
from chemsuite.macromolecule.workspace.session import SET

from ..tool import TOOL_ID, macromolecule_workspace, say


def _regions(ctx: ToolContext) -> FamilyRegions:
    return macromolecule_workspace(ctx).family_regions


# -- searching -----------------------------------------------------------------------------------
def run_search(ctx: ToolContext):
    """Search every protein in the viewer, in a quick job; the records found replace each
    protein's last ones."""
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


# -- what the pane asks --------------------------------------------------------------------------
def _residues(ctx: ToolContext, protein: str, region) -> tuple[Display, np.ndarray] | None:
    shown = macromolecule_workspace(ctx).session().display(protein)
    if shown is None:
        return None
    return shown, residues_of(shown.structure, region)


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
    found = _residues(ctx, place.record.protein, place.region)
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
    found = _residues(ctx, place.record.protein, place.region)
    if found is None:
        return False
    shown, residues = found
    return painting.showing(shown, _less_nested(ctx, place, shown, residues), place.region.rgb)


def select(ctx: ToolContext, place) -> None:
    found = _residues(ctx, place.record.protein, place.region)
    if found is None:
        return
    shown, residues = found
    session = macromolecule_workspace(ctx).session()
    session.select({shown.id: np.isin(shown.structure.residue_of, residues) & shown.active}, SET)


def frame(ctx: ToolContext, place) -> None:
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    found = _residues(ctx, place.record.protein, place.region)
    viewer = ctx.find_panel(TOOL_ID, front=False)
    if found is None or not isinstance(viewer, MacromoleculePanel):
        return
    shown, residues = found
    viewer.frame_atoms(shown.xyz[painting.region_atoms(shown, residues)])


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


def residue_text(ctx: ToolContext, place) -> str:
    """The region's residues as runs, with its generic labels (``D130–Y132 · 3.49–3.51``)
    when the family has them."""
    found = _residues(ctx, place.record.protein, place.region)
    if found is None:
        return ""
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


# -- the section --------------------------------------------------------------------------------
def attach(ctx: ToolContext, viewer) -> Callable[[], None]:
    """Put the Annotate section at the foot of *viewer*'s proteins list; returns what
    takes it away again (when the viewer closes)."""
    calls = Calls(
        search=lambda: run_search(ctx),
        select=lambda place: select(ctx, place),
        frame=lambda place: frame(ctx, place),
        toggle=lambda place, on: toggle(ctx, place, on),
        showing=lambda place: showing(ctx, place),
        stale=lambda record: is_stale(ctx, record),
        residues=lambda place: residue_text(ctx, place),
        look_changed=lambda callback: _look_changed(ctx, callback),
        conformation=lambda record, number: conformation(ctx, record, number),
    )
    section = RegionsSection(_regions(ctx), calls)
    viewer.add_section(section)
    return section.close_section


def section_of(ctx: ToolContext) -> RegionsSection | None:
    """The open viewer's Annotate section, if any."""
    viewer = ctx.find_panel(TOOL_ID, front=False)
    found = viewer.findChildren(RegionsSection) if viewer is not None else []
    return found[0] if found else None


def family_regions(ctx: ToolContext):
    """Structure ▸ Annotate: search, unfold the section."""
    section = section_of(ctx)
    if section is not None:
        section.unfold(True)
    return run_search(ctx)
