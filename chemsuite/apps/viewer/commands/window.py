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
"""The Protein Viewer's window: opening it with everything its menus do, and what the commands
need of it (the session behind it, a parent for their dialogs, its status bar).

The structures, how they look, named selections, focus, labels, measurements and the view are the
viewer's own document (:class:`~chemsuite.apps.viewer.workspace.document.ViewerDocument`), with
its own undo and its own session file. What a menu entry runs is in :mod:`.structures`,
:mod:`.open_panes`, :mod:`.session_files` and the folder of its feature.
"""

from __future__ import annotations

from chemsuite.apps.viewer.workspace.workspace import MacromoleculeWorkspace
from chemsuite.ui.shell.jobs import QUICK

from .context import ViewerContext
from .follow import TableRow

TOOL_ID = "protein"
#: the viewer's own layout, saved with its window (``MacromoleculePanel.state``)
WINDOW_STATE = ("columns", "structures_folded", "sequence")
#: the viewer's window: this share of the main window, centered over it
WINDOW_SHARE = 0.85


def open_viewer(ctx: ViewerContext, state: dict | None = None):
    """Bring the open Protein Viewer forward, or open one (with *state* when reopening)."""
    from chemsuite.apps.viewer.ui.panel import (
        ALIGN,
        BUILD_SYSTEM,
        CLEAR,
        DOCK,
        DUPLICATE,
        EDITOR,
        EXTRACT,
        FETCH,
        FETCH_MAP,
        FIND_POCKETS,
        INSPECT,
        MINIMIZE,
        NEW,
        OPEN,
        OPEN_FILES,
        OPEN_MAP,
        OPEN_RECENT,
        PHARMACOPHORE,
        PHARMACOPHORES,
        POCKETS,
        PREPARE,
        PROFILE,
        REGIONS,
        REMOVE,
        RENAME,
        RESCORE,
        RESTRAINTS,
        SAVE_AS,
        SAVE_SESSION,
        SHOW_TABLE,
        SIMULATE,
        SIMULATIONS,
        STRAIN,
        SUPERPOSE,
        SURFACES,
        SYSTEMS,
        MacromoleculePanel,
    )

    from . import open_panes, panes, session_files, structures
    from .maps import fetch_map_dialog, open_map_dialog
    from .to_table import extract_ligands, interactions_to_table

    if state is None:
        panel = ctx.find_panel(TOOL_ID)
        if panel is not None:
            return panel
    workbench = macromolecule_workspace(ctx)
    commands = {
        OPEN: lambda: session_files.open_files(ctx),
        OPEN_FILES: lambda paths: session_files.open_files(ctx, paths),
        OPEN_RECENT: lambda path: session_files.open_files(ctx, [str(path)]),
        FETCH: lambda: structures.fetch_from_pdb(ctx),
        OPEN_MAP: lambda: open_map_dialog(ctx),
        FETCH_MAP: lambda: fetch_map_dialog(ctx),
        EXTRACT: lambda: ctx.with_table(lambda: extract_ligands(ctx)),
        PROFILE: lambda: ctx.with_table(lambda: interactions_to_table(ctx)),
        REMOVE: lambda protein: structures.remove_protein(ctx, protein),
        RENAME: lambda protein: session_files.rename_structure(ctx, protein),
        DUPLICATE: lambda protein: session_files.duplicate_structure(ctx, protein),
        NEW: lambda: session_files.new_session(ctx),
        SAVE_SESSION: lambda: session_files.save_session(ctx),
        SAVE_AS: lambda: session_files.save_session_as(ctx),
        CLEAR: lambda: session_files.clear_session(ctx),
        PREPARE: lambda: open_panes.open_prepare(ctx),
        INSPECT: lambda: open_panes.open_inspect(ctx),
        MINIMIZE: lambda: open_panes.open_minimize(ctx),
        SIMULATE: lambda: open_panes.open_simulate(ctx),
        SIMULATIONS: lambda: open_panes.show_simulations(ctx),
        SYSTEMS: lambda: open_panes.show_systems(ctx),
        BUILD_SYSTEM: lambda: open_panes.open_build(ctx),
        RESTRAINTS: lambda: open_panes.show_restraints(ctx),
        DOCK: lambda: open_panes.open_dock(ctx),
        RESCORE: lambda: open_panes.open_rescore(ctx),
        STRAIN: lambda: open_panes.open_strain(ctx),
        PHARMACOPHORE: lambda: open_panes.open_pharmacophore(ctx),
        PHARMACOPHORES: lambda: open_panes.show_pharmacophores(ctx),
        ALIGN: lambda: open_panes.open_align(ctx),
        SUPERPOSE: lambda: open_panes.open_superpose(ctx),
        REGIONS: lambda: open_panes.family_regions(ctx),
        FIND_POCKETS: lambda: open_panes.open_find_pockets(ctx),
        POCKETS: lambda: open_panes.show_pockets(ctx),
        SURFACES: lambda: open_panes.show_surfaces(ctx),
        EDITOR: lambda: open_panes.show_editor(ctx),
        SHOW_TABLE: lambda: ctx.with_table(lambda: show_table(ctx)),
    }

    def run(label, work, on_done, **options):  # surfaces and interactions: never hold up closing
        return ctx.run(label, work, on_done, **{"lane": QUICK, "background": True, **options})

    panel = MacromoleculePanel(
        ctx.store,
        session=workbench.session(),
        current=ctx.bridge.current,
        watch_current=ctx.bridge.watch_current,
        commands=commands,
        run=run,
        linked=TableRow(ctx.bridge),
        alignments=workbench.alignments,
        pharmacophores=workbench.pharmacophores,
        maps=workbench.maps,
        panes=lambda: panes.panes(ctx),
        jobs=ctx.jobs,
    )
    panel.set_view_state(workbench.view)
    if ctx.find_panel(open_panes.EDITOR_ID, front=False) is not None:
        panel.edit_bonds(True)  # the Editor pane outlived an earlier window of the viewer
    if state is not None:
        panel.set_state({k: v for k, v in state.items() if k in WINDOW_STATE})
    workbench.view_source = panel.view_state

    from .md import played, restraints
    from .regions import regions as family_regions_rows

    # a document reopened while a run played over a protein plays it again
    unwatch = workbench.session().proteinsChanged.connect(lambda: played.restore(ctx))
    played.restore(ctx)
    undraw = restraints.draw_on(ctx, panel.overlay)
    unregion = family_regions_rows.attach(ctx, panel)

    def closed() -> None:
        unwatch()
        undraw()
        unregion()
        if workbench.view_source == panel.view_state:
            workbench.set_view(panel.view_state())
            workbench.view_source = None
        panel.close_panel()

    # docks: what the viewer works out (a preparation report, docked poses) shows beside it,
    # and the workbench's status strip becomes the window's, so it reaches below those panes
    window = ctx.add_window(panel, panel.title(), menu_bar=panel.menu_bar, on_close=closed,
                            docks=True, status=panel.status, name=lambda: ctx.document.name,
                            modified=lambda: ctx.document.is_modified)  # fmt: skip
    if state is None:
        center_over(window, ctx.home_window)
    panel.setFocus()
    from .pharmacophore.annotations import viewer_opened

    viewer_opened(ctx)  # an open Pharmacophores panel puts its points on the new viewer
    return panel


def macromolecule_workspace(ctx: ViewerContext) -> MacromoleculeWorkspace:
    """The document's protein workspace (made, from what the document saved, when first
    asked for)."""
    return ctx.workspace


def center_over(window, parent) -> None:
    """Size *window* to most of *parent*'s size, centered over it."""
    frame = parent.geometry()
    width, height = int(frame.width() * WINDOW_SHARE), int(frame.height() * WINDOW_SHARE)
    window.setGeometry(frame.x() + (frame.width() - width) // 2,
                       frame.y() + (frame.height() - height) // 2, width, height)  # fmt: skip


def show_table(ctx: ViewerContext) -> None:
    """Bring the table forward (View ▸ Show Table)."""
    ctx.bridge.show()


def dialog_parent(ctx: ViewerContext):
    """The viewer's window when it is open (dialogs opened from it appear over it), else the
    document's."""
    panel = ctx.find_panel(TOOL_ID)
    return panel.window() if panel is not None else ctx.home_window


def say(ctx: ViewerContext, text: str) -> None:
    """Report *text* at the viewer's own foot, never in the table window's status bar; from a
    job, it is also the job's result in the viewer's Log. With the viewer closed, the last
    message shows when it next opens (:class:`~chemsuite.ui.shell.job_host.JobHost`)."""
    ctx.show_message(text)


def say_rows(ctx: ViewerContext, text: str) -> None:
    """Report *text*, about rows the viewer wrote to the table, in both windows: here, where it
    was asked for, and beside the table that changed."""
    say(ctx, text)
    ctx.bridge.tell(text)
