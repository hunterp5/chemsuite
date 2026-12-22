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
"""The Protein button on the menu bar: the Protein Viewer, a workspace of its own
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
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from chemsuite.app.document.tools import Tool, ToolContext
from chemsuite.app.shell.jobs import QUICK, VIEWER
from chemsuite.core.table import Asset, PutAsset
from chemsuite.core.wording import plural
from chemsuite.macromolecule.chem import ligands
from chemsuite.macromolecule.structure import fetch as pdb
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.components import META_KEY, CcdCache
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

from .follow import TableRow
from .rows import PROTEIN_COLUMN, ligand_rows
from .rows import guessed as guessed_ligands

TOOL_ID = "protein"
#: Structure ▸ Prepare…, which also reopens its report panel
#: (``chemsuite.macromolecule.ui.report.TOOL_ID``, kept in step by the tests)
PREPARE_ID = "protein-prepare"
#: the Poses panel (``chemsuite.macromolecule.ui.poses.TOOL_ID``, kept in step by the tests)
POSES_ID = "protein-poses"
#: Structure ▸ Inspect… and its panel (``chemsuite.macromolecule.ui.inspector.TOOL_ID``)
INSPECT_ID = "protein-inspect"
#: the Pharmacophores panel (``chemsuite.macromolecule.ui.pharmacophores.TOOL_ID``)
PHARMACOPHORES_ID = "protein-pharmacophores"
#: the Surfaces pane (``chemsuite.macromolecule.ui.surfaces.TOOL_ID``)
SURFACES_ID = "protein-surfaces"
#: the Editor pane (``chemsuite.macromolecule.ui.editor.TOOL_ID``)
EDITOR_ID = "protein-editor"
#: the viewer's own layout, saved with its window (``MacromoleculePanel.state``)
WINDOW_STATE = ("columns", "structures_folded", "sequence")
#: the Simulations panel (``chemsuite.macromolecule.ui.md_runs.TOOL_ID``)
SIMULATIONS_ID = "protein-simulations"
#: the Systems panel (``chemsuite.macromolecule.ui.md_systems.TOOL_ID``)
SYSTEMS_ID = "protein-systems"
#: the Restraints panel (``chemsuite.macromolecule.ui.restraints.TOOL_ID``)
RESTRAINTS_ID = "protein-restraints"
#: the Trajectory Analysis panel (``chemsuite.macromolecule.ui.md_analysis.TOOL_ID``)
TRAJECTORY_ID = "protein-trajectory-analysis"
#: the document part holding the protein workspace
WORKSPACE_KEY = "protein_workspace"  # a saved name: kept, so every document opens
KIND = "protein"
#: the viewer's window: this share of the main window, centred over it
WINDOW_SHARE = 0.85
FILE_FILTER = "Structure files (*.pdb *.ent *.cif *.mmcif *.pdb.gz *.ent.gz *.cif.gz)"


def open_viewer(ctx: ToolContext, state: dict | None = None):
    """Bring the open Protein Viewer forward, or open one (with *state* when reopening)."""
    from chemsuite.macromolecule.ui.panel import (
        ALIGN,
        BUILD_SYSTEM,
        CLEAR,
        DOCK,
        DUPLICATE,
        EDITOR,
        EXTRACT,
        FETCH,
        FETCH_MAP,
        INSPECT,
        LIGAND,
        MINIMISE,
        OPEN,
        OPEN_MAP,
        PHARMACOPHORE,
        PHARMACOPHORES,
        PREPARE,
        PROFILE,
        REGIONS,
        REMOVE,
        RENAME,
        RESCORE,
        RESTRAINTS,
        SAVE_SESSION,
        SHOW_TABLE,
        SIMULATE,
        SIMULATIONS,
        SUPERPOSE,
        SURFACES,
        SYSTEMS,
        MacromoleculePanel,
    )

    from . import panes, session_files
    from .maps import fetch_map_dialog, open_map_dialog
    from .to_table import add_ligand, extract_ligands, interactions_to_table

    if state is None:
        panel = ctx.find_panel(TOOL_ID)
        if panel is not None:
            return panel
    workbench = macromolecule_workspace(ctx)
    if state is not None and "session" in state:  # saved before the workspace kept it
        workbench.adopt(state)
    commands = {
        OPEN: lambda: session_files.open_files(ctx),
        FETCH: lambda: fetch_from_pdb(ctx),
        OPEN_MAP: lambda: open_map_dialog(ctx),
        FETCH_MAP: lambda: fetch_map_dialog(ctx),
        EXTRACT: lambda: extract_ligands(ctx),
        LIGAND: lambda protein, residue: add_ligand(ctx, protein, residue),
        PROFILE: lambda: interactions_to_table(ctx),
        REMOVE: lambda protein: remove_protein(ctx, protein),
        RENAME: lambda protein: session_files.rename_structure(ctx, protein),
        DUPLICATE: lambda protein: session_files.duplicate_structure(ctx, protein),
        SAVE_SESSION: lambda: session_files.save_session(ctx),
        CLEAR: lambda: session_files.clear_session(ctx),
        PREPARE: lambda: open_prepare(ctx),
        INSPECT: lambda: open_inspect(ctx),
        MINIMISE: lambda: open_minimise(ctx),
        SIMULATE: lambda: open_simulate(ctx),
        SIMULATIONS: lambda: show_simulations(ctx),
        SYSTEMS: lambda: show_systems(ctx),
        BUILD_SYSTEM: lambda: open_build(ctx),
        RESTRAINTS: lambda: show_restraints(ctx),
        DOCK: lambda: open_dock(ctx),
        RESCORE: lambda: open_rescore(ctx),
        PHARMACOPHORE: lambda: open_pharmacophore(ctx),
        PHARMACOPHORES: lambda: show_pharmacophores(ctx),
        ALIGN: lambda: open_align(ctx),
        SUPERPOSE: lambda: open_superpose(ctx),
        REGIONS: lambda: family_regions(ctx),
        SURFACES: lambda: show_surfaces(ctx),
        EDITOR: lambda: show_editor(ctx),
        SHOW_TABLE: lambda: show_table(ctx),
    }

    def run(label, work, on_done):  # surfaces and interactions: never hold up closing
        return ctx.run(label, work, on_done, lane=QUICK, background=True)

    panel = MacromoleculePanel(
        ctx.table,
        session=workbench.session(),
        current=ctx.current_oid,
        watch_current=ctx.watch_current,
        commands=commands,
        run=run,
        linked=TableRow(ctx),
        alignments=workbench.alignments,
        pharmacophores=workbench.pharmacophores,
        maps=workbench.maps,
        panes=lambda: panes.panes(ctx),
        jobs=ctx.jobs,
    )
    panel.set_view_state(workbench.view)
    if ctx.find_panel(EDITOR_ID, front=False) is not None:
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
                            docks=True, status=panel.status)  # fmt: skip
    if state is None:
        centre_over(window, ctx.parent)
    panel.setFocus()
    from .pharmacophore.annotations import viewer_opened

    viewer_opened(ctx)  # an open Pharmacophores panel puts its points on the new viewer
    return panel


def macromolecule_workspace(ctx: ToolContext) -> MacromoleculeWorkspace:
    """The document's protein workspace (made, from what the document saved, when first
    asked for)."""
    rows = TableRow(ctx)

    def make(saved) -> MacromoleculeWorkspace:
        return MacromoleculeWorkspace(
            ctx.table, saved, relabel=rows.relabel, count_named=rows.naming
        )

    return ctx.document_part(WORKSPACE_KEY, make)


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
    document's."""
    panel = ctx.find_panel(TOOL_ID)
    return panel.window() if panel is not None else ctx.parent


def say(ctx: ToolContext, text: str) -> None:
    """Report *text* at the viewer's own foot, never in the table window's status bar; from a
    job, it is also the job's result in the viewer's Log. With the viewer closed, the last
    message shows when it next opens (:class:`~chemsuite.app.shell.job_host.JobHost`)."""
    ctx.show_message(text)


def say_rows(ctx: ToolContext, text: str) -> None:
    """Report *text*, about rows the viewer wrote to the table, in both windows: here, where it
    was asked for, and beside the table that changed."""
    say(ctx, text)
    ctx.tell_table(text)


def unique_id(ctx: ToolContext, name: str) -> str:
    """An asset id for a protein called ``name``: the name, or ``name-2``… when taken."""
    taken = set(ctx.table.assets)
    if name not in taken:
        return name
    n = 2
    while f"{name}-{n}" in taken:
        n += 1
    return f"{name}-{n}"


def ccd(ctx: ToolContext, offline: bool = False) -> CcdCache:
    """The Chemical Component Dictionary files kept on disk (``offline``: no downloads, for
    work on the GUI thread)."""
    return CcdCache(ctx.cache_folder("ccd"), offline=offline)


def ligand_work(ctx: ToolContext):
    """For a background job: the rows of a structure's ligands, the CCD asked when needed."""
    cache = ccd(ctx)

    def rows(structure: Structure, job) -> dict[str, list[str]]:
        return ligand_rows(structure, "", ccd=cache, cancel=job.cancel_token)

    return rows


def add_protein(
    ctx: ToolContext,
    structure: Structure,
    name: str,
    source: str,
    rows: dict[str, list[str]] | None = None,
) -> str:
    """Add the protein to the document (one undo step), show it, and return its id.

    The table is not touched: *rows* (from :func:`ligand_work`, worked out in the background)
    only say which ligands' bond orders are a guess, for the ⚠ in the proteins list."""
    protein = unique_id(ctx, name)
    if rows is None:
        rows = ligand_rows(structure, protein, ccd=ccd(ctx, offline=True))
    meta = {k: str(v) for k, v in structure.meta.items() if v and k != META_KEY}
    meta["source"] = source
    if guessed := guessed_ligands(rows):
        meta[ligands.GUESSED] = "\n".join(guessed)
    ctx.edit(f"Add {protein}",
             [PutAsset(protein, None, Asset(protein, KIND, protein, structure, meta))])  # fmt: skip
    count = len(rows[PROTEIN_COLUMN])
    open_viewer(ctx)
    say(ctx, f"Added {protein} ({structure.n_atoms:,} atoms, {plural(count, 'ligand')})")
    return protein


def open_protein(ctx: ToolContext, paths: list[str] | None = None):
    """Read protein files in the background and add each one."""
    if paths is None:
        from PySide6.QtWidgets import QFileDialog

        paths, _ = QFileDialog.getOpenFileNames(dialog_parent(ctx), "Open", "", FILE_FILTER)
    files = io.readable(paths)
    if not files:
        return None
    rows_of = ligand_work(ctx)

    def work(job):
        out = []
        for path in files:
            try:
                structure = io.read(path)
            except (io.ProteinFileError, OSError) as err:
                out.append((path, None, None, str(err)))
                continue
            out.append((path, structure, rows_of(structure, job), ""))
        return out

    def done(read) -> None:
        problems = []
        for path, structure, rows, error in read:
            if structure is None:
                problems.append(f"{Path(path).name}: {error}")
            else:
                name = pdb.name_of(structure, _stem(path))
                add_protein(ctx, structure, name, Path(path).name, rows)
        if problems:
            say(ctx, "Could not read " + "; ".join(problems))

    return ctx.run("Reading structures…", work, done)


def _stem(path: Path) -> str:
    name = Path(path).name
    for suffix in (".gz", ".cif", ".mmcif", ".pdb", ".ent"):
        name = name.removesuffix(suffix)
    return name


def fetch_from_pdb(ctx: ToolContext):
    from .dialogs import FetchDialog

    return ctx.show_dialog(FetchDialog(ctx))


KEEP_ROWS = "keep"
DELETE_ROWS = "delete"


def linked_rows(ctx: ToolContext, protein: str) -> np.ndarray:
    """The rows whose Protein is ``protein``."""
    table = ctx.table
    if PROTEIN_COLUMN not in table:
        return np.zeros(0, np.int64)
    values = table.read([PROTEIN_COLUMN])[PROTEIN_COLUMN]
    return table.oids[np.array([str(v) == protein for v in values.tolist()], bool)]


def remove_protein(ctx: ToolContext, protein: str, rows: str | None = None) -> bool:
    """Remove the protein, and its ligand rows unless ``rows`` is KEEP_ROWS (asked when None
    and it has rows), in one undo step. False when cancelled or there is no such protein."""
    asset = ctx.table.assets.get(protein)
    if asset is None or asset.kind != KIND:
        return False
    linked = linked_rows(ctx, protein)
    if rows is None and len(linked):
        rows = _ask_rows(ctx, asset.name, len(linked))
        if rows is None:
            return False
    deleting = rows != KEEP_ROWS
    ctx.remove_rows(linked if deleting else [], f"Delete {protein}",
                    extra_ops=[PutAsset(protein, asset, None)])  # fmt: skip
    gone = f" and {len(linked)} ligand row(s)" if deleting and len(linked) else ""
    say(ctx, f"Removed {protein}{gone}")
    return True


def _ask_rows(ctx: ToolContext, name: str, count: int) -> str | None:
    """Delete or keep the protein's ligand rows (None: cancel)."""
    from PySide6.QtWidgets import QMessageBox

    question = f"Remove {name} and its {count} ligand row(s)?"
    box = QMessageBox(
        QMessageBox.Icon.Question, "Delete Structure", question, parent=dialog_parent(ctx)
    )
    delete = box.addButton("Delete Rows", QMessageBox.ButtonRole.DestructiveRole)
    keep = box.addButton("Keep Rows", QMessageBox.ButtonRole.AcceptRole)
    box.addButton(QMessageBox.StandardButton.Cancel)
    box.setDefaultButton(delete)
    box.exec()
    clicked = box.clickedButton()
    return DELETE_ROWS if clicked is delete else KEEP_ROWS if clicked is keep else None


def open_prepare(ctx: ToolContext):
    from .prepare.prepare_dialog import open_prepare as show

    return show(ctx)


def open_minimise(ctx: ToolContext):
    from .md.minimise_dialog import open_minimise as show

    return show(ctx)


def open_simulate(ctx: ToolContext):
    from .md.simulate_dialog import open_simulate as show

    return show(ctx)


def show_simulations(ctx: ToolContext):
    from .md.simulate import show_simulations as show

    return show(ctx)


def restore_simulations(ctx: ToolContext, state: dict):
    from .md.simulate import restore_simulations as reopen

    return reopen(ctx, state)


def open_build(ctx: ToolContext):
    from .md.build_dialog import open_build as open_

    return open_(ctx)


def show_systems(ctx: ToolContext):
    from .md.system import show_systems as show

    return show(ctx)


def restore_systems(ctx: ToolContext, state: dict):
    from .md.system import restore_systems as reopen

    return reopen(ctx, state)


def show_restraints(ctx: ToolContext):
    from .md.restraints import show_restraints as show

    return show(ctx)


def restore_restraints(ctx: ToolContext, state: dict):
    from .md.restraints import restore_restraints as reopen

    return reopen(ctx, state)


def show_analysis(ctx: ToolContext):
    from .md.analysis.pane import show_analysis as show

    return show(ctx)


def restore_analysis(ctx: ToolContext, state: dict):
    from .md.analysis.pane import restore_analysis as reopen

    return reopen(ctx, state)


def family_regions(ctx: ToolContext):
    from .regions.regions import family_regions as run

    return run(ctx)


def open_dock(ctx: ToolContext):
    from .dock.dock_dialog import open_dock as show

    return show(ctx)


def open_rescore(ctx: ToolContext):
    from .dock.dock_dialog import open_rescore as show

    return show(ctx)


def open_align(ctx: ToolContext):
    from .align.align_dialog import open_align as show

    return show(ctx)


def open_superpose(ctx: ToolContext):
    from .align.superpose_dialog import open_superpose as show

    return show(ctx)


def restore_report(ctx: ToolContext, state: dict):
    from .prepare.prepare_dialog import open_report

    return open_report(ctx, state)


def restore_poses(ctx: ToolContext, state: dict):
    from .dock.dock import open_poses

    return open_poses(ctx, state)


def open_pharmacophore(ctx: ToolContext):
    from .pharmacophore.pharmacophore_dialog import open_pharmacophore_dialog

    return open_pharmacophore_dialog(ctx)


def show_pharmacophores(ctx: ToolContext):
    from .pharmacophore.pharmacophore import open_pharmacophores

    return open_pharmacophores(ctx)


def show_surfaces(ctx: ToolContext):
    from .surfaces import open_surfaces

    return open_surfaces(ctx)


def restore_surfaces(ctx: ToolContext, state: dict):
    return show_surfaces(ctx)


def show_editor(ctx: ToolContext, state: dict | None = None):
    from .editor import open_editor

    return open_editor(ctx, state)


def restore_editor(ctx: ToolContext, state: dict):
    return show_editor(ctx, state)


def restore_pharmacophores(ctx: ToolContext, state: dict):
    from .pharmacophore.pharmacophore import restore_pharmacophores as reopen

    return reopen(ctx, state)


def open_inspect(ctx: ToolContext):
    from .prepare.inspect_dialog import open_inspect as show

    return show(ctx)


def restore_inspect(ctx: ToolContext, state: dict):
    from .prepare.inspect_dialog import open_saved

    return open_saved(ctx, state)


TOOLS = [
    Tool(
        id=TOOL_ID,
        title="Protein Viewer",
        menu=(),
        bar_button="&Protein",
        open=open_viewer,
        restore=lambda ctx, state: open_viewer(ctx, state),
        requires=("gemmi",),
        app=VIEWER,
        shortcut="Ctrl+Shift+R",
        tip="A workspace for macromolecules: open or fetch structures, cartoon and surface, "
        "selections, interactions and ligand pockets",
    ),
    Tool(
        id=PREPARE_ID,
        title="Prepare…",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens its report panel
        open=open_prepare,
        restore=restore_report,
        requires=("gemmi",),
        app=VIEWER,
        tip="Hydrogens, missing side chains, Asn/Gln/His flips, His tautomers and protonation "
        "states, applied as one undoable edit with a report of what was decided",
    ),
    Tool(
        id=INSPECT_ID,
        title="Inspect…",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens its panel
        open=open_inspect,
        restore=restore_inspect,
        requires=("gemmi",),
        app=VIEWER,
        tip="Everything a preparation would find and decide, each issue to fix or leave and "
        "each choice to overrule, applied as one undoable edit",
    ),
    Tool(
        id=PHARMACOPHORES_ID,
        title="Pharmacophores",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the panel
        open=show_pharmacophores,
        restore=restore_pharmacophores,
        requires=("gemmi",),
        app=VIEWER,
        tip="The pharmacophores kept with the document, listed beside the pockets they were "
        "worked out in",
    ),
    Tool(
        id=SURFACES_ID,
        title="Surfaces",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the pane
        open=show_surfaces,
        restore=restore_surfaces,
        requires=("gemmi",),
        app=VIEWER,
        tip="The surfaces of the document's proteins: whole proteins, chains, selections and "
        "ligand pockets, each shown, colored and made on its own",
    ),
    Tool(
        id=EDITOR_ID,
        title="Editor",
        menu=(),  # the viewer's Edit menu holds it; this entry reopens the pane
        open=show_editor,
        restore=restore_editor,
        requires=("gemmi",),
        app=VIEWER,
        tip="Edit the structure in hand: the selected atoms' element and charge, a functional "
        "group in place of an atom, and the order of a bond clicked in the view",
    ),
    Tool(
        id=POSES_ID,
        title="Poses",
        menu=(),  # this entry reopens the Poses panel with the document
        open=lambda ctx: None,
        restore=restore_poses,
        requires=("gemmi",),
        app=VIEWER,
        tip="The poses of the last docking run, beside the pocket they were docked into",
    ),
    Tool(
        id=SIMULATIONS_ID,
        title="Simulations",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the panel
        open=show_simulations,
        restore=restore_simulations,
        requires=("gemmi",),
        app=VIEWER,
        tip="The molecular dynamics runs made in this document, and how each went",
    ),
    Tool(
        id=SYSTEMS_ID,
        title="Systems",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the panel
        open=show_systems,
        restore=restore_systems,
        requires=("gemmi",),
        app=VIEWER,
        tip="The solvated systems built in this document, ready to simulate",
    ),
    Tool(
        id=RESTRAINTS_ID,
        title="Restraints",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the panel
        open=show_restraints,
        restore=restore_restraints,
        requires=("gemmi",),
        app=VIEWER,
        tip="Atoms held in place, frozen or held at a distance in the MD runs of their protein",
    ),
    Tool(
        id=TRAJECTORY_ID,
        title="Trajectory Analysis",
        menu=(),  # Analyze… in the Simulations panel opens it; this entry reopens the panel
        open=show_analysis,
        restore=restore_analysis,
        requires=("gemmi",),
        app=VIEWER,
        tip="What is measured in the MD runs of each protein: RMSD, RMSF, distances, angles, "
        "dihedrals and the ligand's overview, as tables and plots",
    ),
]
