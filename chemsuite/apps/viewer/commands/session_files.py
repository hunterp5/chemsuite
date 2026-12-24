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
"""The viewer's workspace as a whole, and each structure in it, on the document's side:

- File ▸ New, Open… and Open Recent (structure files and session files),
  Save, Save As…, Clear Session…;
- a structure's Rename…, Duplicate and Delete… (the list's right-click menu).

Each change to the structures is one undo step. Session files themselves are
:mod:`chemsuite.apps.viewer.workspace.file`.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace
from pathlib import Path

from chemsuite.apps.viewer.workspace import file as session_file
from chemsuite.apps.viewer.workspace.session import DERIVED_FROM
from chemsuite.bridge.protocols import RemoveLinked
from chemsuite.core.assets import PutAsset
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import ask

from .context import ViewerContext
from .structures import DELETE_ROWS, FILE_FILTER, KEEP_ROWS, KIND, open_protein
from .window import TOOL_ID, dialog_parent, macromolecule_workspace, open_viewer, say

SESSION_FILTER = "Sessions (*.cspx)"
#: how a session file joins structures already open
REPLACE, ADD = "replace", "add"


def structures(ctx: ViewerContext) -> dict:
    """The document's structures, by id, in order."""
    return {id: a for id, a in ctx.store.assets.items() if a.kind == KIND}


# -- File ▸ Open… --------------------------------------------------------------------------------
def open_files(ctx: ViewerContext, paths: list[str] | None = None):
    """Open structure files and session files (asked for when *paths* is None)."""
    if paths is None:
        from PySide6.QtWidgets import QFileDialog

        both = f"Structures and sessions ({_patterns(FILE_FILTER)} *.cspx)"
        paths, _ = QFileDialog.getOpenFileNames(
            dialog_parent(ctx), "Open", "", f"{both};;{FILE_FILTER};;{SESSION_FILTER}"
        )
    sessions = [p for p in paths if session_file.is_session(p)]
    others = [p for p in paths if not session_file.is_session(p)]

    def next_one() -> None:  # one at a time: each may take the place of the session before
        if sessions:
            open_session(ctx, sessions.pop(0), then=next_one)
        elif others:
            open_protein(ctx, others)

    next_one()


def _patterns(dialog_filter: str) -> str:
    return dialog_filter[dialog_filter.index("(") + 1 : dialog_filter.rindex(")")]


def open_session(
    ctx: ViewerContext,
    path: str,
    how: str | None = None,
    then: Callable[[], None] = lambda: None,
):
    """Read the session file at *path* in the background, then open it: in place of the session
    here (*how* REPLACE), its structures beside these (ADD), or as asked when there are some
    (None). *then* runs once it is open, or was not opened."""

    def work(job) -> session_file.Session | str:
        try:
            return session_file.read(path)
        except (session_file.SessionFileError, OSError) as error:
            return str(error)  # a file that is not one: said, not a crash box

    def done(found: session_file.Session | str) -> None:
        if place(found):
            then()

    def place(found: session_file.Session | str) -> bool:
        name = Path(path).name
        if isinstance(found, str):
            say(ctx, f"Could not open {name}: {found}")
            return True
        chosen = how
        if chosen is None:
            chosen = _ask_how(ctx, name) if structures(ctx) else REPLACE
        if chosen == ADD:
            add_session(ctx, found, name)
            ctx.remember_files([path])
        elif chosen == REPLACE:
            written = _written(path)
            if not may_leave(ctx):
                return True
            if not ctx.document.claim(Path(path)):
                say(ctx, f"{name} is open in another window")
                return True
            if _written(path) != written:  # it was this session's own file, saved just now
                ctx.document.unclaim()
                open_session(ctx, path, REPLACE, then)
                return False
            replace_session(ctx, found, Path(path))
            say(ctx, f"Opened {name}: {plural(len(found.assets), 'structure')}")
            ctx.remember_files([path])
        return True

    return ctx.run(f"Opening {Path(path).name}…", work, done)


def _written(path: str) -> int:
    """When the file at *path* was last written (0: it is gone)."""
    try:
        return Path(path).stat().st_mtime_ns
    except OSError:
        return 0


def new_session(ctx: ViewerContext) -> bool:
    """File ▸ New: an empty session (the table's rows stay). False when canceled."""
    if not may_leave(ctx):
        return False
    replace_session(ctx, session_file.Session((), None), None)
    say(ctx, "")
    return True


def replace_session(ctx: ViewerContext, found: session_file.Session, path: Path | None) -> None:
    """Show *found* in place of the session here, whose jobs end (not what the viewer makes ahead
    to draw, which it drops itself)."""
    for job in ctx.jobs.runner.jobs_of(ctx.home_window):
        if not job.background:
            job.cancel()
    ctx.document.open(found, path)
    panel = open_viewer(ctx)
    if ctx.workspace.view:
        panel.set_view_state(ctx.workspace.view)
    else:  # none was saved: it takes the window's
        ctx.workspace.view = panel.view_state()
    ctx.restore_window()


def may_leave(ctx: ViewerContext, *, jobs: bool = True) -> bool:
    """Ask whether to stop the viewer's jobs (unless they were asked about: *jobs* False), then
    whether to save: False when canceled."""
    running = ctx.jobs.runner.jobs_of(ctx.home_window) if jobs else []
    working = [job for job in running if not job.background]
    if working and not ask.confirm(
        dialog_parent(ctx),
        "Stop Jobs",
        f"Stop {plural(len(working), 'job')} of this session?",
        "Stop",
    ):
        return False
    document = ctx.document
    if not document.is_modified:
        return True
    name = f"“{document.name}”" if document.path is not None else "this session"
    answer = ask.save_changes(dialog_parent(ctx), name)
    return answer == ask.DISCARD or (answer == ask.SAVE and save_session(ctx))


def add_session(ctx: ViewerContext, found: session_file.Session, name: str) -> None:
    """Add a session's structures (one undo step) and its state beside those here."""
    taken = set(ctx.store.assets)

    def unique(wanted: str) -> str:
        found_id, n = wanted, 2
        while found_id in taken:
            found_id, n = f"{wanted}-{n}", n + 1
        return found_id

    incoming = [a for a in found.assets if a.kind == KIND]
    ids = session_file.new_ids([a.id for a in incoming], unique)
    assets = session_file.remap_assets(incoming, ids)
    ctx.edit(f"Add {name}", [PutAsset(a.id, None, a) for a in assets])
    if found.state is not None:
        ctx.workspace.take(session_file.remap(found.state, ids), replace=False)
    open_viewer(ctx)
    say(ctx, f"Added {name}: {plural(len(assets), 'structure')}")


def _ask_how(ctx: ViewerContext, name: str) -> str | None:
    """Replace the structures open, or add the session's beside them (None: cancel)."""
    from PySide6.QtWidgets import QMessageBox

    box = QMessageBox(
        QMessageBox.Icon.Question,
        "Open Session",
        f"Open {name} in place of the structures here, or beside them?",
        parent=dialog_parent(ctx),
    )
    replacing = box.addButton("Replace", QMessageBox.ButtonRole.DestructiveRole)
    adding = box.addButton("Add", QMessageBox.ButtonRole.AcceptRole)
    box.addButton(QMessageBox.StandardButton.Cancel)
    box.setDefaultButton(adding)
    box.exec()
    clicked = box.clickedButton()
    return REPLACE if clicked is replacing else ADD if clicked is adding else None


# -- File ▸ Save and Save As… --------------------------------------------------------------------
def save_session(ctx: ViewerContext, path: str | Path | None = None) -> bool:
    """File ▸ Save: write the session to *path*, else to its own file, else to one asked for.
    Waits for it; False when canceled or it could not be written."""
    path = path or ctx.document.path
    return write_session(ctx, Path(path)) if path else save_session_as(ctx)


def save_session_as(ctx: ViewerContext) -> bool:
    """File ▸ Save As…: ask for the file, then write the session to it."""
    from PySide6.QtWidgets import QFileDialog

    start = ctx.document.path or "session.cspx"
    path, _ = QFileDialog.getSaveFileName(dialog_parent(ctx), "Save As", str(start),
                                          SESSION_FILTER)  # fmt: skip
    return write_session(ctx, Path(path)) if path else False


def write_session(ctx: ViewerContext, path: Path) -> bool:
    if not session_file.is_session(path):
        path = path.with_name(path.name + session_file.SUFFIX)
    document = ctx.document
    if not document.claim(path):
        say(ctx, f"{path.name} is open in another window: save under another name")
        return False
    now = document.snapshot()
    saved: list[bool] = []

    def work(job) -> None:
        session_file.save(path, now.assets, now.state, job.cancel_token)

    def done(_result: None) -> None:
        document.mark_saved(now, path)
        say(ctx, f"Saved {path.name}")
        saved.append(True)
        ctx.remember_files([path])

    ctx.jobs.run(f"Saving {path.name}…", work, done, wait=True)
    if not saved:
        document.unclaim()
    return bool(saved)


# -- File ▸ Clear Session… -----------------------------------------------------------------------
def clear_session(ctx: ViewerContext, rows: str | None = None) -> bool:
    """Remove every structure, and their ligand rows unless *rows* is KEEP_ROWS (asked once
    when None and there are some), in one undo step; the focus, named selections, labels and
    measurements go too. False when canceled or there is nothing to clear."""
    here = structures(ctx)
    if not here:
        return False
    linked = ctx.bridge.linked_count(here)
    if rows is None and linked:
        rows = _ask_rows(ctx, len(here), linked)
        if rows is None:
            return False
    deleting = rows != KEEP_ROWS
    macromolecule_workspace(ctx).clear()
    removing = [PutAsset(id, asset, None) for id, asset in here.items()]
    ctx.edit("Clear session", removing, rows=RemoveLinked(tuple(here)) if deleting else None)
    gone = f" and {linked} ligand row(s)" if deleting and linked else ""
    say(ctx, f"Cleared {len(here)} structure(s){gone}")
    return True


def _ask_rows(ctx: ViewerContext, count: int, rows: int) -> str | None:
    from PySide6.QtWidgets import QMessageBox

    box = QMessageBox(
        QMessageBox.Icon.Question,
        "Clear Session",
        f"Remove {count} structure(s) and their {rows} ligand row(s)?",
        parent=dialog_parent(ctx),
    )
    delete = box.addButton("Delete Rows", QMessageBox.ButtonRole.DestructiveRole)
    keep = box.addButton("Keep Rows", QMessageBox.ButtonRole.AcceptRole)
    box.addButton(QMessageBox.StandardButton.Cancel)
    box.setDefaultButton(delete)
    box.exec()
    clicked = box.clickedButton()
    return DELETE_ROWS if clicked is delete else KEEP_ROWS if clicked is keep else None


# -- a structure's Rename… and Duplicate ---------------------------------------------------------
def rename_structure(ctx: ViewerContext, id: str, name: str | None = None) -> bool:
    """Give structure *id* a new name (asked for when None), one undo step. The id, which the
    table's rows link to, stays."""
    asset = structures(ctx).get(id)
    if asset is None:
        return False
    if name is None:
        from PySide6.QtWidgets import QInputDialog

        name, ok = QInputDialog.getText(dialog_parent(ctx), "Rename", "Name", text=asset.name)
        if not ok:
            return False
    name = name.strip()
    if not name or name == asset.name:
        return False
    ctx.edit(f"Rename {asset.name}", [PutAsset(id, asset, replace(asset, name=name))])
    return True


def duplicate_structure(ctx: ViewerContext, id: str) -> str:
    """Add a copy of structure *id* that looks as it does (one undo step), with its
    preparation record. Returns the copy's id ("" when there is no such structure)."""
    asset = structures(ctx).get(id)
    if asset is None:
        return ""
    new = ctx.store.unique_asset_id(f"{asset.name}-copy")
    workspace = macromolecule_workspace(ctx)
    meta = {k: v for k, v in asset.meta.items() if k != DERIVED_FROM}
    workspace.session().copy_look(id, new)
    workspace.pockets.follow(id, new)  # the same geometry: the same pockets, on the same uids
    ctx.edit(f"Duplicate {asset.name}",
             [PutAsset(new, None, replace(asset, id=new, name=new, meta=meta))])  # fmt: skip
    record = workspace.prepared(id)
    if record is not None:
        workspace.set_prepared(replace(record, protein=new))
    return new


__all__ = [
    "ADD",
    "REPLACE",
    "TOOL_ID",
    "clear_session",
    "duplicate_structure",
    "open_files",
    "open_session",
    "rename_structure",
    "save_session",
]
