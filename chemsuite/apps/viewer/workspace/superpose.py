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
"""Moving a protein (Superpose Proteins…) and what lies in its frame, as one undoable step.

The protein's structure is replaced by its moved copy, and its docking runs, pharmacophores,
density maps and found pockets move with it (:class:`MoveRuns`, :class:`MoveHypotheses`,
:class:`MoveMaps` and :class:`MovePockets`, ops of the same edit, so Undo puts them all back).
The rows a table links to the protein are the bridge's to move
(``apps/viewer/commands/align/superpose.py``). Labels, measurements and the focus name atoms by
uid, so they follow the atoms without being touched.

A pose is moved by rewriting the coordinates in its molblock, so it keeps exactly the atoms,
bonds and properties it had.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

import numpy as np

from chemsuite.core.assets import PutAsset
from chemsuite.core.history import Op

from .pharmacophores import Kept
from .poses import DockedPoses

if TYPE_CHECKING:
    from .workspace import MacromoleculeWorkspace


@dataclass(eq=False)
class MoveRuns(Op):
    """Set one protein's docking runs (*new*), with *old* to put back: the workspace keeps
    them, not the document, so the op holds the workspace and ignores its target."""

    workspace: MacromoleculeWorkspace
    protein: str
    old: tuple[DockedPoses, ...]
    new: tuple[DockedPoses, ...]
    structural: bool = field(default=False)

    def apply(self, target: object) -> None:
        self.workspace.put_runs(self.protein, self.new)

    def inverse(self) -> Op:
        return MoveRuns(self.workspace, self.protein, self.new, self.old)

    @property
    def nbytes(self) -> int:
        return sum(len(p.molblock) for run in self.new for p in run.poses)


@dataclass(eq=False)
class MoveHypotheses(Op):
    """Set one protein's pharmacophores (*new*), with *old* to put back: the workspace keeps
    them, not the document, so the op holds the workspace and ignores its target."""

    workspace: MacromoleculeWorkspace
    protein: str
    old: tuple[Kept, ...]
    new: tuple[Kept, ...]
    structural: bool = field(default=False)

    def apply(self, target: object) -> None:
        self.workspace.pharmacophores.put_of(self.protein, self.new)

    def inverse(self) -> Op:
        return MoveHypotheses(self.workspace, self.protein, self.new, self.old)

    @property
    def nbytes(self) -> int:
        return sum(len(one.hypothesis.features) * 64 for one in self.new)


@dataclass(eq=False)
class MoveMaps(Op):
    """Move one protein's density maps (*keys*) by *transform*, and back by its inverse. By key,
    not by putting back a tuple, so a map removed after the move stays removed when the move
    is undone."""

    workspace: MacromoleculeWorkspace
    keys: tuple[str, ...]
    transform: np.ndarray
    structural: bool = field(default=False)

    def apply(self, target: object) -> None:
        self.workspace.maps.move(self.keys, self.transform)

    def inverse(self) -> Op:
        return MoveMaps(self.workspace, self.keys, np.linalg.inv(self.transform))

    @property
    def nbytes(self) -> int:
        return 128 + 16 * len(self.keys)


@dataclass(eq=False)
class MovePockets(Op):
    """Move the alpha spheres of one protein's found pockets by *transform*, and back by its
    inverse: the surface and the search box a pocket gives stay on the pocket. Its lining is
    uids and needs no moving."""

    workspace: MacromoleculeWorkspace
    protein: str
    transform: np.ndarray

    def apply(self, target: object) -> None:
        self.workspace.pockets.move(self.protein, self.transform)

    def inverse(self) -> Op:
        return MovePockets(self.workspace, self.protein, np.linalg.inv(self.transform))

    @property
    def nbytes(self) -> int:
        record = self.workspace.pockets.of(self.protein)
        spheres = sum(kept.pocket.spheres for kept in record.found) if record else 0
        return 256 + 24 * spheres


@dataclass(eq=False)
class MoveSurfaces(Op):
    """Move what one protein's surfaces are cut around by *transform*, and back by its inverse:
    a pocket's wall stays on the pocket. It moves the surfaces there are when it is applied, so
    undoing a superpose takes a pocket made since with it."""

    workspace: MacromoleculeWorkspace
    protein: str
    transform: np.ndarray

    def apply(self, target: object) -> None:
        self.workspace.session().surfaces.move(self.protein, self.transform)

    def inverse(self) -> Op:
        return MoveSurfaces(self.workspace, self.protein, np.linalg.inv(self.transform))

    @property
    def nbytes(self) -> int:
        return 256


def moved_xyz(xyz: np.ndarray, transform: np.ndarray) -> np.ndarray:
    return np.asarray(xyz, dtype=np.float64) @ transform[:3, :3].T + transform[:3, 3]


def moved_molblock(molblock: str, transform: np.ndarray) -> str:
    """*molblock* with every atom's coordinates moved by the 4×4 *transform* (V2000 or V3000);
    anything else in it is kept as it was."""
    lines = molblock.split("\n")
    if len(lines) > 3 and "V3000" not in lines[3]:
        try:
            count = int(lines[3][:3])
        except ValueError:
            return molblock
        for k in range(4, min(4 + count, len(lines))):
            line = lines[k]
            try:
                x, y, z = float(line[0:10]), float(line[10:20]), float(line[20:30])
            except ValueError:
                return molblock
            nx, ny, nz = moved_xyz(np.array([x, y, z]), transform)
            lines[k] = f"{nx:10.4f}{ny:10.4f}{nz:10.4f}{line[30:]}"
        return "\n".join(lines)
    inside = False
    for k, line in enumerate(lines):
        if line.startswith("M  V30 BEGIN ATOM"):
            inside = True
        elif line.startswith("M  V30 END ATOM"):
            inside = False
        elif inside and line.startswith("M  V30 "):
            words = line[len("M  V30 ") :].split()  # index, element, x, y, z, ...
            if len(words) < 5:
                continue
            try:
                xyz = np.array([float(w) for w in words[2:5]])
            except ValueError:
                return molblock
            nx, ny, nz = moved_xyz(xyz, transform)
            kept = [*words[:2], f"{nx:.4f}", f"{ny:.4f}", f"{nz:.4f}", *words[5:]]
            lines[k] = "M  V30 " + " ".join(kept)
    return "\n".join(lines)


def moved_runs(runs: tuple[DockedPoses, ...], transform: np.ndarray) -> tuple[DockedPoses, ...]:
    return tuple(
        replace(
            run,
            poses=tuple(
                replace(pose, molblock=moved_molblock(pose.molblock, transform))
                for pose in run.poses
            ),
        )  # fmt: skip
        for run in runs
    )


def move_ops(workspace: MacromoleculeWorkspace, protein: str, transform: np.ndarray) -> list[Op]:
    """The ops that move *protein* (every model), its docking runs and its pharmacophores by
    *transform*; none when the protein is not in the document."""
    from chemsuite.apps.viewer.align.superpose import transformed
    from chemsuite.apps.viewer.structure import store as structure_store

    asset = workspace.store.assets.get(protein)
    if asset is None:
        return []
    moved = transformed(structure_store.as_structure(asset.payload), transform)
    ops: list[Op] = [PutAsset(protein, asset, replace(asset, payload=moved))]
    runs = workspace.runs(protein)
    if runs:
        ops.append(MoveRuns(workspace, protein, runs, moved_runs(runs, transform)))
    kept = workspace.pharmacophores.of(protein)
    if kept:
        moved_kept = tuple(one.moved(transform) for one in kept)
        ops.append(MoveHypotheses(workspace, protein, kept, moved_kept))
    maps = tuple(record.key for record in workspace.maps.of(protein))
    if maps:
        ops.append(MoveMaps(workspace, maps, np.asarray(transform, np.float64)))
    if protein in workspace.pockets:
        ops.append(MovePockets(workspace, protein, np.asarray(transform, np.float64)))
    ops.append(MoveSurfaces(workspace, protein, np.asarray(transform, np.float64)))
    return ops
