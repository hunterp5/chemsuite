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

from chemsuite.apps.viewer.ligands import molecules, poses
from chemsuite.apps.viewer.workspace import played
from chemsuite.bridge.columns import ROW_COLUMNS, mol_of

if TYPE_CHECKING:
    from chemsuite.apps.viewer.workspace.session import WorkbenchSession
    from chemsuite.bridge.protocols import Bridge, LinkedLigand


class TableRow:
    """The document's current row, for the workbench (a :class:`~chemsuite.apps.viewer.ui.host.
    LinkedRow`)."""

    columns = ROW_COLUMNS

    def __init__(self, bridge: Bridge) -> None:
        self._bridge = bridge

    def watch(self, callback: Callable[[np.ndarray], None]) -> Callable[[], None]:
        """Call *callback* with the rows whose :attr:`columns` cells changed."""
        return self._bridge.watch_linked(callback)

    def follow(self, session: WorkbenchSession, oid: int | None) -> bool:
        row = self._bridge.row(oid) if oid is not None else None
        if row is None or row.protein is None:
            return False
        protein = row.protein
        shown = session.display(protein)
        if shown is None:
            _leave_pose(session)
            return False
        residue = molecules.residue_named(shown.structure, row.label) if row.label else -1
        frame = _frame(session, row)
        if frame is not None and residue >= 0:
            played.set_frame(session, protein, frame)
            session.set_visible(protein, True)
            session.focus(protein, residue)
            return True
        pose = poses.pose_of(mol_of(row.ligand))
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
        row = self._bridge.row(oid) if oid is not None else None
        if row is None or not row.protein:
            return ""
        return row.protein if session.display(row.protein) is None else ""

    def relabel(self, protein: str, labels: Mapping[str, str], step: str) -> None:
        self._bridge.relabel(protein, labels, step)

    def naming(self, protein: str, labels: Collection[str]) -> int:
        return self._bridge.naming(protein, labels)


def _frame(session: WorkbenchSession, row: LinkedLigand) -> int | None:
    """The frame of the run the row's protein plays that its pose came from, or None."""
    shown = session.display(row.protein or "")
    if not row.run or row.frame is None or shown is None:
        return None
    if played.playing(session, row.run) != row.protein:
        return None
    return row.frame if 0 <= row.frame < shown.n_frames else None


def _leave_pose(session: WorkbenchSession) -> None:
    """A row that shows nothing here takes away another row's pose."""
    if session.pose is not None:
        session.clear_focus()
