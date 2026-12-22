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

"""The workbench follows the table's current row: its own pose, or the ligand it names.

A row's pose is its ``Ligand`` when that is 3D and is not just the protein's residue (a ligand
moved in the sketcher, or docked); otherwise the residue its ``Ligand ID`` names is focused. A pose
taken from an MD run (its ``MD Run`` and ``Frame``) shows that frame instead while the protein
plays the run: there the ligand residue is the pose.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping
from typing import TYPE_CHECKING

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.core.table import Changed
from chemsuite.core.table.events import CellsChanged
from chemsuite.macromolecule.chem import ligands, poses
from chemsuite.macromolecule.workspace import played

from .rows import (
    FRAME_COLUMN,
    LIGAND_COLUMN,
    LIGAND_ID_COLUMN,
    PROTEIN_COLUMN,
    ROW_COLUMNS,
    RUN_COLUMN,
    mol_of,
)

if TYPE_CHECKING:
    from chemsuite.macromolecule.workspace.session import WorkbenchSession


class TableRow:
    """The document's current row, for the workbench (a :class:`~chemsuite.macromolecule.ui.host.
    LinkedRow`)."""

    columns = ROW_COLUMNS

    def __init__(self, ctx: ToolContext) -> None:
        self._ctx = ctx

    def watch(self, callback: Callable[[np.ndarray], None]) -> Callable[[], None]:
        """Call *callback* with the rows whose :attr:`columns` cells changed."""
        columns = frozenset(self.columns)

        def on_event(event: object) -> None:
            if isinstance(event, Changed):
                edited = [c.oids for c in event.changes
                          if isinstance(c, CellsChanged) and c.column in columns]  # fmt: skip
                if edited:
                    callback(np.unique(np.concatenate(edited)))

        return self._ctx.table.subscribe(on_event)

    def follow(self, session: WorkbenchSession, oid: int | None) -> bool:
        table = self._ctx.table
        if oid is None or PROTEIN_COLUMN not in table or oid not in table.oids:
            return False
        protein = str(table.cell(PROTEIN_COLUMN, oid) or "")
        shown = session.display(protein)
        if shown is None:
            _leave_pose(session)
            return False
        label = str(table.cell(LIGAND_ID_COLUMN, oid) or "") if LIGAND_ID_COLUMN in table else ""
        residue = ligands.residue_named(shown.structure, label) if label else -1
        frame = self._frame(session, protein, oid)
        if frame is not None and residue >= 0:
            played.set_frame(session, protein, frame)
            session.set_visible(protein, True)
            session.focus(protein, residue)
            return True
        pose = self._pose(oid)
        if pose is not None and (residue < 0 or not poses.same_pose(
                shown.structure, residue, pose, shown.included, shown.model)):  # fmt: skip
            session.set_visible(protein, True)
            return session.show_pose(protein, pose, oid)
        if residue < 0:
            _leave_pose(session)
            return False
        session.set_visible(protein, True)
        if session.pose is not None or session.focused_residue() != (protein, residue):
            session.focus(protein, residue)
        return True

    def missing(self, session: WorkbenchSession, oid: int | None) -> str:
        table = self._ctx.table
        if oid is None or PROTEIN_COLUMN not in table or oid not in table.oids:
            return ""
        protein = str(table.cell(PROTEIN_COLUMN, oid) or "")
        return protein if protein and session.display(protein) is None else ""

    def relabel(self, protein: str, labels: Mapping[str, str]) -> list:
        oids, names = self._named(protein, labels)
        new = [labels[name] for name in names]
        return self._ctx.cell_ops(LIGAND_ID_COLUMN, oids, new) if len(oids) else []

    def naming(self, protein: str, labels: Collection[str]) -> int:
        return len(self._named(protein, labels)[0])

    def _named(self, protein: str, labels: Collection[str]) -> tuple[np.ndarray, list[str]]:
        """The rows linked to *protein* whose Ligand ID is one of *labels*, and those IDs."""
        table = self._ctx.table
        if PROTEIN_COLUMN not in table or LIGAND_ID_COLUMN not in table:
            return np.zeros(0, np.int64), []
        read = table.read([PROTEIN_COLUMN, LIGAND_ID_COLUMN])
        proteins = [str(v) for v in read[PROTEIN_COLUMN].tolist()]
        ids = [str(v) for v in read[LIGAND_ID_COLUMN].tolist()]
        keep = [i for i, (p, name) in enumerate(zip(proteins, ids, strict=True))
                if p == protein and name in labels]  # fmt: skip
        return table.oids[np.array(keep, np.int64)], [ids[i] for i in keep]

    def _frame(self, session: WorkbenchSession, protein: str, oid: int) -> int | None:
        """The frame of the run *protein* plays that this row's pose came from, or None."""
        table = self._ctx.table
        if RUN_COLUMN not in table or FRAME_COLUMN not in table:
            return None
        run = str(table.cell(RUN_COLUMN, oid) or "")
        shown = session.display(protein)
        if not run or shown is None or played.playing(session, run) != protein:
            return None
        try:
            frame = int(float(str(table.cell(FRAME_COLUMN, oid)))) - 1
        except ValueError:
            return None
        return frame if 0 <= frame < shown.n_frames else None

    def _pose(self, oid: int):
        table = self._ctx.table
        if LIGAND_COLUMN not in table or table.kind(LIGAND_COLUMN) != "structure":
            return None
        (given,) = self._ctx.structure_inputs(LIGAND_COLUMN, [oid])
        return poses.pose_of(mol_of(given))


def _leave_pose(session: WorkbenchSession) -> None:
    """A row that shows nothing here takes away another row's pose."""
    if session.pose is not None:
        session.clear_focus()
