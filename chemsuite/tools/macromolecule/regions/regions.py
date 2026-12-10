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
"""Tools ▸ Family Regions: each protein's chains searched for family members, the landmarks
found kept with the document, listed in the Family Regions pane and colored on the protein
(docs/FAMILY_PLAN.md, F2).

The search runs only when asked (Search in the pane, or opening the pane with nothing found
yet), as a quick job; a result is kept only if the protein still has the structure the job was
given. What it found is kept (``MacromoleculeWorkspace.family_regions``), never searched again
on load.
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
from chemsuite.macromolecule.workspace import painting
from chemsuite.macromolecule.workspace.regions import (
    FamilyRegions,
    Record,
    ident,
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
        kept.put(protein, records)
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


def _covered(ctx: ToolContext, place) -> tuple[dict[int, int], list[dict[int, int]]]:
    """What *place*'s paint covers, and what the other regions of its protein remember."""
    kept = _regions(ctx)
    record = place.record
    name = ident(record.protein, record.chain, place.domain, place.region.key)
    mine = kept.painted.setdefault(name, {})
    prefix = f"{record.protein}\x1f"
    others = [c for n, c in kept.painted.items() if n.startswith(prefix) and n != name]
    return mine, others


def toggle(ctx: ToolContext, place, on: bool) -> None:
    session = macromolecule_workspace(ctx).session()
    found = _residues(ctx, place.record.protein, place.region)
    if found is None:
        return
    _, residues = found
    mine, others = _covered(ctx, place)
    if on:
        painting.show(session, place.record.protein, residues, place.region.rgb, mine)
    else:
        painting.hide(session, place.record.protein, residues, place.region.rgb, mine, others)


def showing(ctx: ToolContext, place) -> bool:
    found = _residues(ctx, place.record.protein, place.region)
    return found is not None and painting.showing(found[0], found[1], place.region.rgb)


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


def is_stale(ctx: ToolContext, record: Record) -> bool:
    shown = macromolecule_workspace(ctx).session().display(record.protein)
    return shown is None or stale(record, shown.structure)


def residue_text(ctx: ToolContext, place) -> str:
    found = _residues(ctx, place.record.protein, place.region)
    return runs(found[0].structure, found[1]) if found is not None else ""


def _look_changed(ctx: ToolContext, callback: Callable[[], None]) -> Callable[[], None]:
    session = macromolecule_workspace(ctx).session()
    stops = [session.lookChanged.connect(callback), session.sceneChanged.connect(callback)]

    def stop() -> None:
        for one in stops:
            one()

    return stop


# -- the pane ------------------------------------------------------------------------------------
def _panel(ctx: ToolContext):
    from chemsuite.macromolecule.ui.regions import RegionsPanel

    panel = ctx.find_panel(RegionsPanel.tool_id)
    return panel if isinstance(panel, RegionsPanel) else None


def show_regions(ctx: ToolContext, search_now: bool = True):
    """Open the Family Regions pane (or bring the open one forward), beside the viewer; with
    nothing found yet, search."""
    from chemsuite.macromolecule.ui.regions import Calls, RegionsPanel

    panel = _panel(ctx)
    if panel is None:
        calls = Calls(
            search=lambda: run_search(ctx),
            select=lambda place: select(ctx, place),
            frame=lambda place: frame(ctx, place),
            toggle=lambda place, on: toggle(ctx, place, on),
            showing=lambda place: showing(ctx, place),
            stale=lambda record: is_stale(ctx, record),
            residues=lambda place: residue_text(ctx, place),
            look_changed=lambda callback: _look_changed(ctx, callback),
        )
        panel = RegionsPanel(_regions(ctx), calls)
        ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    if search_now and not _regions(ctx):
        run_search(ctx)
    return panel


def restore_regions(ctx: ToolContext, state: dict):
    return show_regions(ctx, search_now=False)
