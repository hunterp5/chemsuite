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
"""The workbench's commands that work on structures, for any host (:mod:`.host`): opening and
fetching structures, removing one, and the menu entries that open the tools' dialogs.

The Macromolecule Viewer in a table document (:mod:`.tool`) and the standalone viewer both build
their menus from :func:`commands`; the table document adds what makes rows.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING, Protocol

import numpy as np

from chemsuite.core.assets import Asset, PutAsset
from chemsuite.core.wording import plural
from chemsuite.macromolecule.chem import ligands
from chemsuite.macromolecule.structure import fetch as pdb
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.components import META_KEY, CcdCache
from chemsuite.macromolecule.structure.model import Structure

from .rows import PROTEIN_COLUMN, ligand_rows
from .rows import guessed as guessed_ligands

if TYPE_CHECKING:
    from chemsuite.app.document.tools import ToolContext

    from .host import WorkbenchHost

TOOL_ID = "protein"
#: Tools ▸ Prepare…, which also reopens its report panel
#: (``chemsuite.macromolecule.ui.report.TOOL_ID``, kept in step by the tests)
PREPARE_ID = "protein-prepare"
#: the Poses panel (``chemsuite.macromolecule.ui.poses.TOOL_ID``, kept in step by the tests)
POSES_ID = "protein-poses"
#: Tools ▸ Inspect… and its panel (``chemsuite.macromolecule.ui.inspector.TOOL_ID``)
INSPECT_ID = "protein-inspect"
#: the Pharmacophores panel (``chemsuite.macromolecule.ui.pharmacophores.TOOL_ID``)
PHARMACOPHORES_ID = "protein-pharmacophores"
KIND = "protein"
FILE_FILTER = "Structure files (*.pdb *.ent *.cif *.mmcif *.pdb.gz *.ent.gz *.cif.gz)"
#: what to do with a removed protein's ligand rows (a table document only)
KEEP_ROWS = "keep"
DELETE_ROWS = "delete"


class Caches(Protocol):
    def cache_folder(self, name: str) -> Path: ...


def commands(host: WorkbenchHost) -> dict[str, Callable[..., object]]:
    """The viewer's menu commands that work on structures alone, by the panel's keys."""
    from chemsuite.macromolecule.ui import panel as keys

    from . import session_files

    return {
        keys.OPEN: lambda: session_files.open_files(host),
        keys.FETCH: lambda: fetch_from_pdb(host),
        keys.REMOVE: lambda protein: remove_protein(host, protein),
        keys.RENAME: lambda protein: session_files.rename_structure(host, protein),
        keys.DUPLICATE: lambda protein: session_files.duplicate_structure(host, protein),
        keys.SAVE_SESSION: lambda: session_files.save_session(host),
        keys.CLEAR: lambda: session_files.clear_session(host),
        keys.PREPARE: lambda: open_prepare(host),
        keys.INSPECT: lambda: open_inspect(host),
        keys.MINIMISE: lambda: open_minimise(host),
        keys.PHARMACOPHORE: lambda: open_pharmacophore(host),
        keys.PHARMACOPHORES: lambda: show_pharmacophores(host),
        keys.ALIGN: lambda: open_align(host),
        keys.SUPERPOSE: lambda: open_superpose(host),
    }


def dialog_parent(host: WorkbenchHost):
    """The viewer's window when it is open (dialogs opened from it appear over it), else the
    host's."""
    panel = host.find_panel(TOOL_ID)
    return panel.window() if panel is not None else host.parent


def unique_id(host: WorkbenchHost, name: str) -> str:
    """An asset id for a protein called ``name``: the name, or ``name-2``… when taken."""
    taken = set(host.store.assets)
    if name not in taken:
        return name
    n = 2
    while f"{name}-{n}" in taken:
        n += 1
    return f"{name}-{n}"


def ccd(host: Caches, offline: bool = False) -> CcdCache:
    """The Chemical Component Dictionary files kept on disk (``offline``: no downloads, for
    work on the GUI thread)."""
    return CcdCache(host.cache_folder("ccd"), offline=offline)


def ligand_work(host: WorkbenchHost):
    """For a background job: the rows of a structure's ligands, the CCD asked when needed."""
    cache = ccd(host)

    def rows(structure: Structure, job) -> dict[str, list[str]]:
        return ligand_rows(structure, "", ccd=cache, cancel=job.cancel_token)

    return rows


def add_protein(
    host: WorkbenchHost,
    structure: Structure,
    name: str,
    source: str,
    rows: dict[str, list[str]] | None = None,
) -> str:
    """Add the protein (one undo step), show it, and return its id.

    No row is made: *rows* (from :func:`ligand_work`, worked out in the background) only say
    which ligands' bond orders are a guess, for the ⚠ in the proteins list."""
    protein = unique_id(host, name)
    if rows is None:
        rows = ligand_rows(structure, protein, ccd=ccd(host, offline=True))
    meta = {k: str(v) for k, v in structure.meta.items() if v and k != META_KEY}
    meta["source"] = source
    if guessed := guessed_ligands(rows):
        meta[ligands.GUESSED] = "\n".join(guessed)
    asset = Asset(protein, KIND, protein, structure, meta)
    host.edit(f"Add {protein}", [PutAsset(protein, None, asset)])
    count = len(rows[PROTEIN_COLUMN])
    host.show_message(f"Added {protein} ({structure.n_atoms:,} atoms, {plural(count, 'ligand')})")
    host.viewer()
    return protein


def open_protein(host: WorkbenchHost, paths: list[str] | None = None):
    """Read protein files in the background and add each one."""
    if paths is None:
        from PySide6.QtWidgets import QFileDialog

        paths, _ = QFileDialog.getOpenFileNames(dialog_parent(host), "Open", "", FILE_FILTER)
    files = io.readable(paths)
    if not files:
        return None
    rows_of = ligand_work(host)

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
                add_protein(host, structure, name, Path(path).name, rows)
        if problems:
            host.show_message("Could not read " + "; ".join(problems))

    return host.run("Reading structures…", work, done)


def _stem(path: Path) -> str:
    name = Path(path).name
    for suffix in (".gz", ".cif", ".mmcif", ".pdb", ".ent"):
        name = name.removesuffix(suffix)
    return name


def fetch_from_pdb(host: WorkbenchHost):
    from .dialogs import FetchDialog

    return host.show_dialog(FetchDialog(host))


def linked_rows(ctx: ToolContext, protein: str) -> np.ndarray:
    """The rows of a table document whose Protein is ``protein``."""
    table = ctx.table
    if PROTEIN_COLUMN not in table:
        return np.zeros(0, np.int64)
    values = table.read([PROTEIN_COLUMN])[PROTEIN_COLUMN]
    return table.oids[np.array([str(v) == protein for v in values.tolist()], bool)]


def remove_protein(host: WorkbenchHost, protein: str, rows: str | None = None) -> bool:
    """Remove the protein in one undo step. In a table document its ligand rows go too unless
    ``rows`` is KEEP_ROWS (asked when None and it has rows). False when cancelled or there is
    no such protein."""
    asset = host.store.assets.get(protein)
    if asset is None or asset.kind != KIND:
        return False
    removing = [PutAsset(protein, asset, None)]
    if host.ctx is None:
        host.edit(f"Delete {protein}", removing)
        host.show_message(f"Removed {protein}")
        return True
    linked = linked_rows(host.ctx, protein)
    if rows is None and len(linked):
        rows = _ask_rows(host, asset.name, len(linked))
        if rows is None:
            return False
    deleting = rows != KEEP_ROWS
    host.ctx.remove_rows(linked if deleting else [], f"Delete {protein}", extra_ops=removing)
    gone = f" and {len(linked)} ligand row(s)" if deleting and len(linked) else ""
    host.show_message(f"Removed {protein}{gone}")
    return True


def _ask_rows(host: WorkbenchHost, name: str, count: int) -> str | None:
    """Delete or keep the protein's ligand rows (None: cancel)."""
    from PySide6.QtWidgets import QMessageBox

    question = f"Remove {name} and its {count} ligand row(s)?"
    box = QMessageBox(
        QMessageBox.Icon.Question, "Delete Structure", question, parent=dialog_parent(host)
    )
    delete = box.addButton("Delete Rows", QMessageBox.ButtonRole.DestructiveRole)
    keep = box.addButton("Keep Rows", QMessageBox.ButtonRole.AcceptRole)
    box.addButton(QMessageBox.StandardButton.Cancel)
    box.setDefaultButton(delete)
    box.exec()
    clicked = box.clickedButton()
    return DELETE_ROWS if clicked is delete else KEEP_ROWS if clicked is keep else None


# -- the Tools menu ------------------------------------------------------------------------------
def open_prepare(host: WorkbenchHost):
    from .prepare_dialog import open_prepare as show

    return show(host)


def open_minimise(host: WorkbenchHost):
    from .minimise_dialog import open_minimise as show

    return show(host)


def open_align(host: WorkbenchHost):
    from .align_dialog import open_align as show

    return show(host)


def open_superpose(host: WorkbenchHost):
    from .superpose_dialog import open_superpose as show

    return show(host)


def open_pharmacophore(host: WorkbenchHost):
    from .pharmacophore_dialog import open_pharmacophore_dialog

    return open_pharmacophore_dialog(host)


def show_pharmacophores(host: WorkbenchHost):
    from .pharmacophore import open_pharmacophores

    return open_pharmacophores(host)


def open_inspect(host: WorkbenchHost):
    from .inspect_dialog import open_inspect as show

    return show(host)
