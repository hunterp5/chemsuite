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
"""File ▸ Export ▸ Pharmacophore and Import Pharmacophore, in the viewer's own File menu.

The viewer holds the document's pharmacophores already
(:class:`~chemsuite.apps.viewer.workspace.pharmacophores.Pharmacophores`, handed to the panel)
and the formats are the Qt-free engine's
(:mod:`chemsuite.apps.viewer.pharmacophore.formats`), so this needs nothing of the table and nothing
of a tool: it sits beside ``save_structures`` and ``save_selection`` in
:mod:`~chemsuite.apps.viewer.ui.menubar`, reports through the viewer's status line as they do,
and takes an explicit *path* so a test can skip the dialog.

**An imported hypothesis lands on the protein the viewer has in hand** — the focused one, or
the only one shown — in the frame the file's own coordinates are in, which is right for a file
written from that structure and is why Superpose exists for one that was not (the user's call,
2026-12-08).
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtWidgets import QFileDialog

from chemsuite.apps.viewer.pharmacophore import formats
from chemsuite.core.wording import plural

from ..workspace.pharmacophores import Kept


def exportable(panel) -> list[Kept]:
    """The pharmacophores of proteins the viewer is showing: what File ▸ Export ▸ Pharmacophore
    lists, in the order the panel lists them."""
    if panel.pharmacophores is None:
        return []
    here = {shown.id for shown in panel.session.displays}
    return [one for one in panel.pharmacophores if one.protein in here]


def protein_in_hand(panel) -> tuple[str, str]:
    """The protein an imported hypothesis is kept with, or why there is none: the focused
    ligand's protein, or the only one shown."""
    session = panel.session
    focused = session.focused_protein()
    if focused is not None:
        return focused, ""
    visible = [shown for shown in session.displays if shown.visible]
    if len(visible) == 1:
        return visible[0].id, ""
    if not visible:
        return "", "Show a protein in the viewer first"
    return "", "Focus a ligand in the protein to import onto"


def export(panel, id: str, path: str | None = None) -> str:
    """Write the pharmacophore *id* to a file the user picks; returns the status line, which is
    also shown in the viewer."""
    kept = None if panel.pharmacophores is None else panel.pharmacophores.get(id)
    if kept is None:
        return _say(panel, "That pharmacophore is no longer kept")
    if path is None:
        path, chosen = QFileDialog.getSaveFileName(
            panel, "Export Pharmacophore", f"{kept.name}.ph4", formats.SAVE_FILTER
        )
        if not path:
            return ""
        path = _suffixed(path, chosen)
    try:
        notes = formats.write(path, kept.hypothesis)
    except (OSError, ValueError) as error:
        return _say(panel, f"Could not export {kept.name}: {_why(error)}")
    said = f"Exported {kept.name} to {Path(path).name}"
    return _say(panel, "; ".join((said, *notes)))


def import_file(panel, path: str | None = None, then: Callable[[], object] | None = None) -> str:
    """Read a pharmacophore from a file the user picks and keep it with the protein in hand;
    returns the status line. *then* is called when one was kept (the Pharmacophores panel)."""
    protein, why = protein_in_hand(panel)
    if why:
        return _say(panel, why)
    if panel.pharmacophores is None:
        return _say(panel, "This document keeps no pharmacophores")
    if path is None:
        path, _ = QFileDialog.getOpenFileName(
            panel, "Import Pharmacophore", "", formats.OPEN_FILTER
        )
        if not path:
            return ""
    try:
        found = formats.read(path)
    except (OSError, ValueError) as error:
        return _say(panel, f"Could not read {Path(path).name}: {_why(error)}")
    if not found.features:
        return _say(panel, f"{Path(path).name} holds no features we know")
    kept = panel.pharmacophores.add(protein, found)
    if then is not None:
        then()
    counted = plural(len(kept.hypothesis.features), "feature")
    return _say(panel, f"Imported {kept.name} ({counted}) onto {protein}")


def _suffixed(path: str, chosen: str) -> str:
    """The path with a suffix: the one the user typed, or the one the chosen file type means."""
    if Path(path).suffix.lower() in formats.SUFFIXES:
        return path
    for suffix, name in formats.SUFFIXES.items():
        if name in chosen.lower():
            return path + suffix
    return path + ".ph4"


def _why(error: Exception) -> str:
    """What to tell the user: the system's own words for a file that would not open, and the
    reader's sentence for a file that is not a pharmacophore."""
    if isinstance(error, OSError) and error.strerror:
        return error.strerror
    return str(error)


def _say(panel, text: str) -> str:
    panel.status.setText(text)
    return text
