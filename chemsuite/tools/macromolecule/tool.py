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
"""The Macromolecule button on the menu bar: the Macromolecule Viewer, a workspace of its own
for macromolecules, in a window of its own. The table is only the way in: what the viewer does
(prepare, minimize, dock, rescore) is in the viewer's own menus.

Structures are opened and fetched from the viewer's File menu (this module hands it those
commands). A structure is stored in the document as an asset (kind ``protein``, a saved name;
see :mod:`chemsuite.macromolecule`). Loading one does not touch the table: its ligands become
rows, linked to it by the ``Protein`` column, only when asked (Ligands to Table, Add Ligand to
Table, Interactions to Table); the viewer then shows a row's ligand in its pocket when that row
is current. Reading, fetching and working out ligands' bond orders run in the background.

How the structures look, named selections, focus, labels, measurements and the view live in
the document's workspace
(:class:`~chemsuite.macromolecule.workspace.workspace.MacromoleculeWorkspace`, a document part
saved under ``protein_workspace``), not in the window: they are saved with the document whether
or not the viewer is open, and the window attaches to the workspace's session when it opens.
Documents saved before kept them with the window; they move into the workspace when the window
is restored.

The commands that work on structures alone are :mod:`.common`'s, run through a
:class:`~.document_host.DocumentHost`; the standalone viewer runs the same ones through its own
host. This module adds what makes rows and the document's window.
"""

from __future__ import annotations

from chemsuite.app.document.tools import Tool, ToolContext
from chemsuite.app.shell.jobs import QUICK

from .common import (
    INSPECT_ID,
    KIND,
    PHARMACOPHORES_ID,
    POSES_ID,
    PREPARE_ID,
    TOOL_ID,
    ccd,
    commands,
    open_inspect,
    open_prepare,
    show_pharmacophores,
)
from .common import dialog_parent as host_dialog_parent
from .document_host import WORKSPACE_KEY, DocumentHost, macromolecule_workspace
from .follow import TableRow

#: the viewer's window: this share of the main window, centred over it
WINDOW_SHARE = 0.85

__all__ = ["KIND", "TOOL_ID", "WORKSPACE_KEY", "ccd", "dialog_parent", "macromolecule_workspace"]


def open_viewer(ctx: ToolContext, state: dict | None = None):
    """Bring the open Macromolecule Viewer forward, or open one (with *state* when reopening)."""
    from chemsuite.macromolecule.ui.panel import (
        DOCK,
        EXTRACT,
        LIGAND,
        PROFILE,
        RESCORE,
        SHOW_TABLE,
        MacromoleculePanel,
    )

    from .to_table import add_ligand, extract_ligands, interactions_to_table

    if state is None:
        panel = ctx.find_panel(TOOL_ID)
        if panel is not None:
            return panel
    workbench = macromolecule_workspace(ctx)
    if state is not None and "session" in state:  # saved before the workspace kept it
        workbench.adopt(state)
    menu = commands(DocumentHost(ctx))
    menu |= {
        EXTRACT: lambda: extract_ligands(ctx),
        LIGAND: lambda protein, residue: add_ligand(ctx, protein, residue),
        PROFILE: lambda: interactions_to_table(ctx),
        DOCK: lambda: open_dock(ctx),
        RESCORE: lambda: open_rescore(ctx),
        SHOW_TABLE: lambda: show_table(ctx),
    }

    def run(label, work, on_done):  # surfaces and interactions: never hold up closing
        return ctx.run(label, work, on_done, lane=QUICK, background=True)

    panel = MacromoleculePanel(
        ctx.table,
        session=workbench.session(),
        current=ctx.current_oid,
        watch_current=ctx.watch_current,
        commands=menu,
        run=run,
        linked=TableRow(ctx),
        alignments=workbench.alignments,
        pharmacophores=workbench.pharmacophores,
    )
    panel.set_view_state(workbench.view)
    if state is not None:
        panel.set_state({k: v for k, v in state.items() if k in ("columns", "sequence")})
    workbench.view_source = panel.view_state

    def closed() -> None:
        if workbench.view_source == panel.view_state:
            workbench.set_view(panel.view_state())
            workbench.view_source = None
        panel.close_panel()

    # docks: what the viewer works out (a preparation report, docked poses) shows beside it
    window = ctx.add_window(panel, panel.title(), menu_bar=panel.menu_bar, on_close=closed,
                            docks=True)  # fmt: skip
    if state is None:
        centre_over(window, ctx.parent)
    panel.setFocus()
    return panel


def centre_over(window, parent) -> None:
    """Size *window* to most of *parent*'s size, centred over it."""
    frame = parent.geometry()
    width, height = int(frame.width() * WINDOW_SHARE), int(frame.height() * WINDOW_SHARE)
    window.setGeometry(frame.x() + (frame.width() - width) // 2,
                       frame.y() + (frame.height() - height) // 2, width, height)  # fmt: skip


def show_table(ctx: ToolContext) -> None:
    """Bring the document's table window forward (Window ▸ Show Table in the viewer)."""
    window = ctx.parent
    if window.isMinimized():
        window.showNormal()
    window.raise_()
    window.activateWindow()


def dialog_parent(ctx: ToolContext):
    """The viewer's window when it is open (dialogs opened from it appear over it), else the
    document's (:func:`.common.dialog_parent`, for the dialogs that work on rows)."""
    return host_dialog_parent(DocumentHost(ctx))


def open_dock(ctx: ToolContext):
    from .dock_dialog import open_dock as show

    return show(ctx)


def open_rescore(ctx: ToolContext):
    from .dock_dialog import open_rescore as show

    return show(ctx)


def restore_report(ctx: ToolContext, state: dict):
    from .prepare_dialog import open_report

    return open_report(DocumentHost(ctx), state)


def restore_poses(ctx: ToolContext, state: dict):
    from .dock import open_poses

    return open_poses(ctx, state)


def restore_pharmacophores(ctx: ToolContext, state: dict):
    from .pharmacophore import restore_pharmacophores as reopen

    return reopen(DocumentHost(ctx), state)


def restore_inspect(ctx: ToolContext, state: dict):
    from .inspect_dialog import open_saved

    return open_saved(DocumentHost(ctx), state)


TOOLS = [
    Tool(
        id=TOOL_ID,
        title="Macromolecule Viewer",
        menu=(),
        bar_button="&Macromolecule",
        open=open_viewer,
        restore=lambda ctx, state: open_viewer(ctx, state),
        requires=("gemmi",),
        shortcut="Ctrl+Shift+R",
        tip="A workspace for macromolecules: open or fetch structures, cartoon and surface, "
        "selections, interactions and ligand pockets",
    ),
    Tool(
        id=PREPARE_ID,
        title="Prepare…",
        menu=(),  # the viewer's own Tools menu holds it; this entry reopens its report panel
        open=lambda ctx: open_prepare(DocumentHost(ctx)),
        restore=restore_report,
        requires=("gemmi",),
        tip="Hydrogens, missing side chains, Asn/Gln/His flips, His tautomers and protonation "
        "states, applied as one undoable edit with a report of what was decided",
    ),
    Tool(
        id=INSPECT_ID,
        title="Inspect…",
        menu=(),  # the viewer's own Tools menu holds it; this entry reopens its panel
        open=lambda ctx: open_inspect(DocumentHost(ctx)),
        restore=restore_inspect,
        requires=("gemmi",),
        tip="Everything a preparation would find and decide, each issue to fix or leave and "
        "each choice to overrule, applied as one undoable edit",
    ),
    Tool(
        id=PHARMACOPHORES_ID,
        title="Pharmacophores",
        menu=(),  # the viewer's own Tools menu holds it; this entry reopens the panel
        open=lambda ctx: show_pharmacophores(DocumentHost(ctx)),
        restore=restore_pharmacophores,
        requires=("gemmi",),
        tip="The pharmacophores kept with the document, listed beside the pockets they were "
        "worked out in",
    ),
    Tool(
        id=POSES_ID,
        title="Poses",
        menu=(),  # this entry reopens the Poses panel with the document
        open=lambda ctx: None,
        restore=restore_poses,
        requires=("gemmi",),
        tip="The poses of the last docking run, beside the pocket they were docked into",
    ),
]
