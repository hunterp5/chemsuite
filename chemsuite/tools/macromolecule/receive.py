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
"""What the standalone viewer sends, taken into a table document (the bridge's side of
``Send to chemsuite``):

- a hand-off file (:mod:`chemsuite.macromolecule.workspace.handoff`): rows added in one undo
  step with the structures they name; a structure the document already holds, byte for byte,
  is reused, and one whose id is taken is renamed, in the rows' ``Protein`` cells too;
- a session file (``.cspx``): its structures and how they looked, into the document's
  workspace, then the viewer opened over them.

The app dispatches here by suffix (``Tool.opens``) and never imports this module. A file in
the hand-off folder is deleted once taken.
"""

from __future__ import annotations

from pathlib import Path

from chemsuite.app.document.tools import ToolContext
from chemsuite.core.assets import PutAsset
from chemsuite.macromolecule.workspace import file as session_file
from chemsuite.macromolecule.workspace import handoff

from .common import KIND
from .document_host import DocumentHost

#: the file kinds this side takes
OPENS = (handoff.SUFFIX, session_file.SUFFIX)


def handoff_folder(ctx: ToolContext) -> Path:
    return ctx.cache_folder(handoff.FOLDER)


def receive(ctx: ToolContext, path: str | Path):
    """Take the hand-off or session file at *path* into *ctx*'s document, in the background.
    Returns the job."""
    path = Path(path)
    if handoff.is_handoff(path):
        return _receive_rows(ctx, path)
    return _receive_session(ctx, path)


def _receive_rows(ctx: ToolContext, path: Path):
    def work(job) -> handoff.Rows | str:
        try:
            return handoff.read(path)
        except (handoff.HandoffError, OSError) as error:
            return str(error)

    def done(found: handoff.Rows | str) -> None:
        _done_with(ctx, path)
        if isinstance(found, str):
            ctx.show_message(f"Could not take the rows sent: {found}")
            return
        add_rows(ctx, found)

    return ctx.run("Receiving rows…", work, done)


def add_rows(ctx: ToolContext, rows: handoff.Rows) -> int:
    """Add *rows* and the structures they name as one undo step; returns how many rows."""
    table = ctx.table
    held = {k: a for k, a in table.assets.items() if a.kind == KIND}
    merged = handoff.merge(rows, held, table.unique_asset_id)
    ops = [PutAsset(a.id, None, a) for a in merged.added]
    if not len(rows):
        ctx.show_message("Nothing was sent")
        return 0
    ctx.add_rows(merged.cells, rows.label, structures=rows.structures, extra_ops=ops)
    renamed = ", ".join(f"{old} as {new}" for old, new in merged.renamed.items())
    note = f" ({renamed}: the id was taken)" if renamed else ""
    count = len(rows)
    ctx.show_message(f"Received {count} row{'s' if count != 1 else ''}{note}")
    return count


def _receive_session(ctx: ToolContext, path: Path):
    from .session_files import ADD, REPLACE, structures, take_session

    host = DocumentHost(ctx)

    def work(job) -> session_file.Session | str:
        try:
            return session_file.read(path)
        except (session_file.SessionFileError, OSError) as error:
            return str(error)

    def done(found: session_file.Session | str) -> None:
        name = path.name if not handoff.owned(path, handoff_folder(ctx)) else "the session sent"
        _done_with(ctx, path)
        if isinstance(found, str):
            ctx.show_message(f"Could not open {name}: {found}")
            return
        take_session(host, found, ADD if structures(host) else REPLACE, name)

    return ctx.run(f"Opening {path.name}…", work, done)


def _done_with(ctx: ToolContext, path: Path) -> None:
    """A hand-off is the receiver's to delete once taken (read or not); a user's own file is
    never touched."""
    if handoff.owned(path, handoff_folder(ctx)):
        path.unlink(missing_ok=True)
