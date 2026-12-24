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
"""Searching a protein for its pockets, and the pane that lists what was found.

The search itself is the Qt-free engine (``apps/viewer/pockets``), run here as a job: it is one
whole-dataset result, so a canceled search keeps nothing. What it finds replaces that protein's
last search on the document (``workspace/pockets.py``), and only if the protein is still the
structure the job was given — an edit under a running search makes its answer wrong, not old.

The result is stored and never worked out again: the clustering is measured
(`docs/pockets/p0-review.md`) and may change between versions, so a document opens with the
pockets it was saved with.
"""

from __future__ import annotations

from datetime import datetime

from chemsuite.apps.viewer.pockets import Options, find_pockets
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.apps.viewer.workspace.pockets import FoundPockets, record_of
from chemsuite.ui.shell.jobs import QUICK

from ..context import ViewerContext
from ..window import TOOL_ID, macromolecule_workspace, say


def kept_pockets(ctx: ViewerContext) -> FoundPockets:
    return macromolecule_workspace(ctx).pockets


def find(ctx: ViewerContext, protein: str, options: Options):
    """Search *protein* for its pockets in a quick job, and list what is found."""
    from ..prepare.prepare_dialog import included_of

    asset = ctx.store.assets.get(protein)
    searched = included_of(ctx, protein)  # what the proteins list's boxes leave in
    if asset is None or searched is None:
        say(ctx, "This protein is not in the document")
        return None
    given, name, model = asset.payload, asset.name, _model(ctx, protein)

    def work(job):
        return find_pockets(searched, options, model, stop=job.cancel_token.raise_if_canceled)

    def done(found) -> None:
        say(ctx, keep(ctx, protein, given, found))

    return ctx.run(f"Finding pockets in {name}…", work, done, lane=QUICK)


def keep(ctx: ViewerContext, protein: str, given: Structure, found) -> str:
    """Keep what a search *found* in *protein*, if its structure is still the one the job was
    given; what to say about it either way."""
    asset = ctx.store.assets.get(protein)
    name = asset.name if asset is not None else protein
    if asset is None or asset.payload is not given:
        return f"{name} changed while it was searched: search it again"
    if not len(found):
        return f"No pocket found in {name}"
    kept_pockets(ctx).put(record_of(protein, found, datetime.now().isoformat(timespec="seconds")))
    show_pockets(ctx)
    return f"{len(found)} pocket{'s' if len(found) != 1 else ''} in {name}"


def _model(ctx: ViewerContext, protein: str) -> int:
    """The model the viewer is showing of *protein* (0 where it is not open)."""
    workspace = macromolecule_workspace(ctx)
    shown = workspace.session().display(protein) if workspace.started else None
    return 0 if shown is None else int(shown.model)


# -- the pane ---------------------------------------------------------------------------------
def show_pockets(ctx: ViewerContext):
    """Open the Pockets pane beside the viewer, or bring the open one forward."""
    from chemsuite.apps.viewer.ui.pockets import PocketsPanel

    found = ctx.find_panel(PocketsPanel.tool_id)
    if found is not None:
        return found
    panel = PocketsPanel(
        macromolecule_workspace(ctx).session(),
        kept_pockets(ctx),
        search=lambda: open_find_pockets(ctx),
    )
    ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    return panel


def restore_pockets(ctx: ViewerContext, state: dict):
    return show_pockets(ctx)


def open_find_pockets(ctx: ViewerContext):
    from .pockets_dialog import open_find_pockets as show

    return show(ctx)
