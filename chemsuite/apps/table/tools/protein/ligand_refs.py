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

"""The viewer's ligands, in their bound poses, for the table's tools that take a reference
(Chemistry ▸ 3D ▸ Superpose). The viewer has them only while it is open."""

from __future__ import annotations

from collections.abc import Callable

from rdkit import Chem

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.bridge.link import BridgeError
from chemsuite.bridge.protocols import LigandRef
from chemsuite.core.mols import mol_from_blob

from .table_host import linked_session


def ligand_refs(ctx: ToolContext) -> list[LigandRef]:
    """Every ligand of every protein in the open viewer, in order."""
    viewer = linked_session(ctx).companion.viewer
    try:
        return viewer.ligand_refs() if viewer is not None else []
    except BridgeError:  # it went as it was asked
        return []


def ligand_mol(ctx: ToolContext, ref: LigandRef) -> Chem.Mol | None:
    """The ligand's heavy atoms in their pose; None if the viewer, the protein or the ligand has
    gone."""
    viewer = linked_session(ctx).companion.viewer
    try:
        blob = viewer.ligand(ref.protein, ref.label) if viewer is not None else None
    except BridgeError:
        return None
    return mol_from_blob(blob) if blob is not None else None


def is_closed(ctx: ToolContext) -> bool:
    """Whether the document has a session whose viewer is not open: its ligands are to be had by
    opening it (:func:`open_viewer`)."""
    session = linked_session(ctx)
    return session.companion.viewer is None and session.path is not None


def open_viewer(ctx: ToolContext) -> None:
    linked_session(ctx).show()


def watch_viewer(ctx: ToolContext, callback: Callable[[], None]) -> Callable[[], None]:
    """Call *callback* when the viewer comes, goes or opens another session; returns what stops
    it."""
    return linked_session(ctx).watch(callback)
