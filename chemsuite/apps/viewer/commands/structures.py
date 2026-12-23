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
"""Opening, fetching, adding and removing the viewer's structures.

A structure is stored in the viewer's document as an asset (kind ``protein``, a saved name; see
:mod:`chemsuite.apps.viewer`). Loading one does not touch the table: its ligands become rows,
linked to it by the ``Protein`` column, only when asked (Ligands to Table, Add Ligand to Table,
Interactions to Table); the viewer then shows a row's ligand in its pocket when that row is
current. Reading, fetching and working out ligands' bond orders run in the background.
"""

from __future__ import annotations

from pathlib import Path

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.structure import fetch as pdb
from chemsuite.apps.viewer.structure import io
from chemsuite.apps.viewer.structure.components import META_KEY, CcdCache
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.bridge.columns import PROTEIN_COLUMN
from chemsuite.bridge.protocols import RemoveLinked
from chemsuite.core.assets import Asset, PutAsset
from chemsuite.core.wording import plural

from .context import ViewerContext
from .rows import guessed as guessed_ligands
from .rows import ligand_rows
from .window import dialog_parent, open_viewer, say

KIND = "protein"
FILE_FILTER = "Structure files (*.pdb *.ent *.cif *.mmcif *.pdb.gz *.ent.gz *.cif.gz)"
KEEP_ROWS = "keep"
DELETE_ROWS = "delete"


def unique_id(ctx: ViewerContext, name: str) -> str:
    """An asset id for a protein called ``name``: the name, or ``name-2``… when taken."""
    taken = set(ctx.store.assets)
    if name not in taken:
        return name
    n = 2
    while f"{name}-{n}" in taken:
        n += 1
    return f"{name}-{n}"


def ccd(ctx: ViewerContext, offline: bool = False) -> CcdCache:
    """The Chemical Component Dictionary files kept on disk (``offline``: no downloads, for
    work on the GUI thread)."""
    return CcdCache(ctx.cache_folder("ccd"), offline=offline)


def ligand_work(ctx: ViewerContext):
    """For a background job: the rows of a structure's ligands, the CCD asked when needed."""
    cache = ccd(ctx)

    def rows(structure: Structure, job) -> dict[str, list[str]]:
        return ligand_rows(structure, "", ccd=cache, cancel=job.cancel_token)

    return rows


def add_protein(
    ctx: ViewerContext,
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
        meta[molecules.GUESSED] = "\n".join(guessed)
    ctx.edit(f"Add {protein}",
             [PutAsset(protein, None, Asset(protein, KIND, protein, structure, meta))])  # fmt: skip
    count = len(rows[PROTEIN_COLUMN])
    open_viewer(ctx)
    say(ctx, f"Added {protein} ({structure.n_atoms:,} atoms, {plural(count, 'ligand')})")
    return protein


def open_protein(ctx: ViewerContext, paths: list[str] | None = None):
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
        ctx.remember_files([path for path, found, *_ in read if found is not None])

    return ctx.run("Reading structures…", work, done)


def _stem(path: Path) -> str:
    name = Path(path).name
    for suffix in (".gz", ".cif", ".mmcif", ".pdb", ".ent"):
        name = name.removesuffix(suffix)
    return name


def fetch_from_pdb(ctx: ViewerContext):
    from .dialogs import FetchDialog

    return ctx.show_dialog(FetchDialog(ctx))


def remove_protein(ctx: ViewerContext, protein: str, rows: str | None = None) -> bool:
    """Remove the protein, and its ligand rows unless ``rows`` is KEEP_ROWS (asked when None
    and it has rows), in one undo step. False when canceled or there is no such protein."""
    asset = ctx.store.assets.get(protein)
    if asset is None or asset.kind != KIND:
        return False
    linked = ctx.bridge.linked_count((protein,))
    if rows is None and linked:
        rows = _ask_rows(ctx, asset.name, linked)
        if rows is None:
            return False
    deleting = rows != KEEP_ROWS
    ctx.edit(f"Delete {protein}", [PutAsset(protein, asset, None)],
             rows=RemoveLinked((protein,)) if deleting else None)  # fmt: skip
    gone = f" and {linked} ligand row(s)" if deleting and linked else ""
    say(ctx, f"Removed {protein}{gone}")
    return True


def _ask_rows(ctx: ViewerContext, name: str, count: int) -> str | None:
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
