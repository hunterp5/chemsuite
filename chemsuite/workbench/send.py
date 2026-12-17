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
"""Send to chemsuite: what the standalone viewer hands to chemsuite's table window.

The Send menu lists chemsuite's open documents (asked for as the menu opens) and New Document.
What it sends is written to a file in the hand-off folder, in the background, and chemsuite is
asked to take it into the document picked (:mod:`chemsuite.app.document.receiving`). When
chemsuite is not running it is started with the file to take, into a new document.

- **Ligands**: a row per ligand of each structure, with the structures they name.
- **Interactions**: the same rows with each ligand's interactions counted, by kind, and the
  residues named.
- **Session**: the whole session, into a new document's workspace.
"""

from __future__ import annotations

import logging
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtWidgets import QMenu

from chemsuite.app.shell import instance
from chemsuite.app.shell.startup import TABLE_APP
from chemsuite.core.assets import Asset
from chemsuite.core.jobs import CancelToken
from chemsuite.macromolecule.structure import store as structure_store
from chemsuite.macromolecule.structure.components import CcdCache
from chemsuite.macromolecule.workspace import file as session_file
from chemsuite.macromolecule.workspace import handoff
from chemsuite.tools.macromolecule import common
from chemsuite.tools.macromolecule.rows import LIGAND_COLUMN, PROTEIN_COLUMN, ligand_rows

if TYPE_CHECKING:
    from .window import ViewerWindow

log = logging.getLogger(__name__)

NEW = "new"
TABLE_MODULE = "chemsuite.app.main"  # what starts chemsuite's table window
RECEIVE_FLAG = "--receive"
DOCUMENTS_MS = 800  # the Send menu waits this long for chemsuite's list of documents


# -- what is sent (no Qt; run in a job) ----------------------------------------------------------
def ligands(
    assets: Sequence[Asset], ccd: CcdCache | None = None, cancel: CancelToken | None = None
) -> handoff.Rows:
    """A row per ligand of each structure in *assets*, with the structures that have one."""
    cells: dict[str, list[str]] = {}
    for asset in assets:
        found = ligand_rows(structure_store.as_structure(asset.payload), asset.id, ccd=ccd,
                            cancel=cancel)  # fmt: skip
        for column, values in found.items():
            cells.setdefault(column, []).extend(values)
    named = set(handoff.proteins_named(cells, PROTEIN_COLUMN))
    return handoff.Rows(cells, "Ligands from the Macromolecule Viewer", (LIGAND_COLUMN,),
                        PROTEIN_COLUMN, tuple(a for a in assets if a.id in named))  # fmt: skip


def interactions(
    assets: Sequence[Asset],
    ccd: CcdCache | None = None,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> handoff.Rows:
    """:func:`ligands`, each row with its interactions counted by kind and the residues
    named (the columns Interactions to Table writes)."""
    from chemsuite.macromolecule.chem import profile
    from chemsuite.tools.macromolecule.rows import LIGAND_ID_COLUMN, mol_of

    rows = ligands(assets, ccd, cancel)
    by_id = {a.id: structure_store.as_structure(a.payload) for a in rows.assets}
    cells = rows.cells
    each = zip(cells.get(PROTEIN_COLUMN, []), cells.get(LIGAND_ID_COLUMN, []),
               cells.get(LIGAND_COLUMN, []), strict=True)  # fmt: skip
    asked = [profile.Row(by_id[p], label, mol_of(block)) for p, label, block in each]
    found = profile.for_rows(asked, progress=progress, cancel=cancel)
    for k, title in enumerate(profile.COUNT_COLUMNS.values()):
        cells[title] = [str(p.counts[k]) if p else "" for p in found]
    cells[profile.CONTACTS_COLUMN] = [p.contacts if p else "" for p in found]
    return handoff.Rows(cells, "Interactions from the Macromolecule Viewer", rows.structures,
                        rows.link, rows.assets)  # fmt: skip


# -- the menu ------------------------------------------------------------------------------------
def destinations() -> list[tuple[str, str]]:
    """(title, id) of each place rows can go: New Document, then chemsuite's open documents
    (none when chemsuite is not running or does not answer in time)."""
    found: list[tuple[str, str]] = [("New Document", NEW)]
    try:
        documents = instance.ask(TABLE_APP, {"op": "documents"}, DOCUMENTS_MS) or []
    except RuntimeError:
        documents = []
    for entry in documents:
        if isinstance(entry, dict) and entry.get("id") and entry.get("name"):
            found.append((str(entry["name"]), str(entry["id"])))
    return found


def add_send_menu(window: ViewerWindow) -> QMenu:
    """The window's Send menu, filled as it opens (chemsuite's documents change)."""
    menu = window.panel.menu_bar.addMenu("Send")

    def fill() -> None:
        menu.clear()
        shown = bool(window.document.store.assets)
        places = destinations()
        for title, what in (("Ligands to", LIGANDS), ("Interactions to", INTERACTIONS)):
            sub = menu.addMenu(title)
            sub.setEnabled(shown)
            for i, (name, into) in enumerate(places):
                sub.addAction(name, lambda w=what, t=into: send(window, w, t))
                if i == 0 and len(places) > 1:
                    sub.addSeparator()
        menu.addSeparator()
        session = menu.addAction("Session to New Document", lambda: send(window, SESSION, NEW))
        session.setEnabled(shown)

    menu.aboutToShow.connect(fill)
    return menu


LIGANDS, INTERACTIONS, SESSION = "ligands", "interactions", "session"


# -- sending -------------------------------------------------------------------------------------
def send(window: ViewerWindow, what: str, into: str) -> None:
    """Write *what* (LIGANDS, INTERACTIONS or SESSION) to a hand-off file in the background,
    then have chemsuite take it into the document *into* names (NEW: a new one)."""
    host = window.host
    folder = host.cache_folder(handoff.FOLDER)
    assets = tuple(a for a in host.store.assets.values() if a.kind == common.KIND)
    if not assets:
        return
    cache = common.ccd(host)
    snapshot = window.document.capture() if what == SESSION else None

    def work(job) -> Path:
        if snapshot is not None:
            path = handoff.new_path(folder, session_file.SUFFIX)
            window.document.write(path, snapshot, job.cancel_token)
            return path
        if what == INTERACTIONS:
            rows = interactions(assets, cache, job.report, job.cancel_token)
        else:
            rows = ligands(assets, cache, job.cancel_token)
        path = handoff.new_path(folder)
        handoff.write(path, rows)
        return path

    def done(path: Path) -> None:
        deliver(window, path, into)

    labels = {LIGANDS: "Reading ligands…", INTERACTIONS: "Finding interactions…"}
    host.run(labels.get(what, "Packing the session…"), work, done)


def deliver(window: ViewerWindow, path: Path, into: str) -> None:
    """Ask chemsuite to take *path*; start it with the file when it is not running."""
    try:
        taken = instance.ask(TABLE_APP, {"op": "receive", "path": str(path), "into": into})
    except RuntimeError as error:
        path.unlink(missing_ok=True)
        window.host.show_message(f"chemsuite could not take it: {error}")
        return
    if taken is not None:
        window.host.show_message(f"Sent to {taken} in chemsuite")
        return
    if instance.launch(TABLE_MODULE, [RECEIVE_FLAG, str(path)]):
        window.host.show_message("Starting chemsuite…")
    else:
        path.unlink(missing_ok=True)
        window.host.show_message("Could not start chemsuite")
