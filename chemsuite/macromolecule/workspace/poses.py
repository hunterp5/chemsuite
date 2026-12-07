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
"""The poses a docking run produced, kept with the document.

A docking run is work done in the Macromolecule Viewer, so its poses stay there: the Poses panel
lists them beside the pocket they were docked into, and they reach the table only when the
chemist asks for them (Poses to Table). Before this they went straight into the table, which
put a pocket's results in another window and filled the table with rows nobody had asked for.

Each :class:`Pose` holds its own 3D molblock, so a pose can be drawn, scored again or copied
to the table without the docking run. :class:`DockedPoses` is one run against one protein,
numbered in the order it was made and recording how it was scored. Every run is kept, a
rescore included, so a dock and its rescore can be compared; the chemist removes the runs they
no longer want. The saved form is plain JSON (as :mod:`.reports` is), under ``poses`` of the
protein workspace's state: each protein's runs, oldest first. A run whose protein has gone is
dropped on the way out.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

#: what a run was: a dock, or a rescore of poses that already existed
DOCKED, RESCORED = "docked", "rescored"


def _number(value: Any, fallback: float = 0.0) -> float:
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value)
    return fallback


@dataclass(frozen=True)
class Pose:
    """One pose of one ligand: its scores and the pose itself."""

    ligand: str  # the row it was docked from, as the table names it
    rank: int  # 1 is Vina's best
    affinity: float  # kcal/mol
    rmsd_lb: float
    rmsd_ub: float
    molblock: str  # the pose in 3D
    #: where this pose put the receptor's flexible side chains, as their own PDBQT
    #: (``dock.pdbqt.side_chain_blocks``); empty when the receptor was rigid
    sidechains: str = ""

    def to_json(self) -> dict[str, Any]:
        """The pose by name. A pose was once saved as a list of six, which
        :meth:`from_json` still reads, but a named form can grow a field without
        shutting out every document saved before it."""
        saved: dict[str, Any] = {
            "ligand": self.ligand,
            "rank": self.rank,
            "affinity": self.affinity,
            "rmsd_lb": self.rmsd_lb,
            "rmsd_ub": self.rmsd_ub,
            "molblock": self.molblock,
        }
        if self.sidechains:
            saved["sidechains"] = self.sidechains
        return saved

    @classmethod
    def from_json(cls, saved: Any) -> Pose | None:
        if isinstance(saved, list):  # a document from before poses were saved by name
            if len(saved) != 6:
                return None
            keys = ("ligand", "rank", "affinity", "rmsd_lb", "rmsd_ub", "molblock")
            saved = dict(zip(keys, saved, strict=True))
        if not isinstance(saved, dict):
            return None
        ligand, rank = saved.get("ligand"), saved.get("rank")
        molblock, sidechains = saved.get("molblock"), saved.get("sidechains", "")
        if not isinstance(ligand, str) or not isinstance(molblock, str):
            return None
        if not isinstance(rank, int) or isinstance(rank, bool):
            return None
        if not isinstance(sidechains, str):
            return None
        return cls(
            ligand,
            rank,
            _number(saved.get("affinity")),
            _number(saved.get("rmsd_lb")),
            _number(saved.get("rmsd_ub")),
            molblock,
            sidechains,
        )


@dataclass(frozen=True)
class DockedPoses:
    """One docking run against one protein."""

    protein: str
    poses: tuple[Pose, ...]
    kind: str = DOCKED  # DOCKED or RESCORED
    #: the ligands that could not be docked, and the rows that held no structure
    failed: int = 0
    skipped: int = 0
    #: the scoring function (``vina.Options.scoring``), "" when not recorded
    scoring: str = ""
    #: the run's number among its protein's runs, from 1 (0: not yet kept)
    number: int = 0
    #: the side chains Vina was allowed to turn, by residue label (``A/MET 790``), as
    #: ``PreparedRecord`` names residues: a label survives an edit where an index does not
    flexible: tuple[str, ...] = ()
    #: the protein's own ligand redocked as a control, by residue label; "" when none was
    control: str = ""
    #: how far the control's best pose landed from the crystal pose (Å); -1 when not measured
    control_rmsd: float = -1.0

    @property
    def label(self) -> str:
        """What the run is called: "Run 2 · Rescored (vinardo)", or with flexible side chains
        "Run 3 · Docked (vina, flexible)"."""
        what = "Rescored" if self.kind == RESCORED else "Docked"
        how = [self.scoring] if self.scoring else []
        if self.flexible:
            how.append("flexible")
        return f"Run {self.number} · {what}" + (f" ({', '.join(how)})" if how else "")

    @property
    def control_pose(self) -> str:
        """The control's result as a line ("A/ATP 355 redocked 1.24 Å"); "" when the run had
        no control, or the control could not be measured."""
        if not self.control:
            return ""
        if self.control_rmsd < 0:
            return f"{self.control} could not be measured"
        return f"{self.control} redocked {self.control_rmsd:.2f} Å"

    def flexible_on(self, s: Any) -> list[int]:
        """The flexible side chains by residue index in *s*; a label *s* no longer has is
        passed over, as ``PreparedRecord.states_on`` does."""
        where = {s.residue_label(r): r for r in range(s.n_residues)}
        return [where[label] for label in self.flexible if label in where]

    @property
    def ligands(self) -> tuple[str, ...]:
        """The ligands with a pose, in the order they were docked."""
        return tuple(dict.fromkeys(pose.ligand for pose in self.poses))

    @property
    def best(self) -> float | None:
        """The best (lowest) affinity of the run, if it produced anything."""
        return min((pose.affinity for pose in self.poses), default=None)

    def to_json(self) -> dict[str, Any]:
        return {
            "protein": self.protein,
            "kind": self.kind,
            "failed": self.failed,
            "skipped": self.skipped,
            "scoring": self.scoring,
            "number": self.number,
            "flexible": list(self.flexible),
            "control": self.control,
            "control_rmsd": self.control_rmsd,
            "poses": [pose.to_json() for pose in self.poses],
        }

    @classmethod
    def from_json(cls, saved: Any) -> DockedPoses | None:
        """The run *saved* held, or None when it is not one."""
        if not isinstance(saved, dict) or not isinstance(saved.get("protein"), str):
            return None
        poses = saved.get("poses")
        if not isinstance(poses, list):
            return None
        made = [Pose.from_json(pose) for pose in poses]
        if any(pose is None for pose in made):
            return None
        kind = saved.get("kind")
        scoring = saved.get("scoring")
        counts = [saved.get("failed"), saved.get("skipped"), saved.get("number")]
        failed, skipped, number = (max(n, 0) if isinstance(n, int) and not isinstance(n, bool)
                                   else 0 for n in counts)  # fmt: skip
        flexible = saved.get("flexible")
        control = saved.get("control")
        rmsd = _number(saved.get("control_rmsd"), -1.0)
        return cls(
            saved["protein"],
            tuple(pose for pose in made if pose is not None),
            kind if kind in (DOCKED, RESCORED) else DOCKED,
            failed,
            skipped,
            scoring if isinstance(scoring, str) else "",
            number,
            tuple(str(label) for label in flexible) if isinstance(flexible, list) else (),
            control if isinstance(control, str) else "",
            rmsd,
        )


def runs_from_json(saved: Any) -> list[DockedPoses]:
    """A protein's saved runs, oldest first, each with a number (a document from before runs
    were kept side by side saved one run, not a list)."""
    found = [DockedPoses.from_json(run) for run in (saved if isinstance(saved, list) else [saved])]
    runs: list[DockedPoses] = []
    for run in found:
        if run is None:
            continue
        taken = {kept.number for kept in runs}
        if run.number <= 0 or run.number in taken:
            run = replace(run, number=max(taken, default=0) + 1)
        runs.append(run)
    return runs
