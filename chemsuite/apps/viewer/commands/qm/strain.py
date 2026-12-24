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

"""Simulation ▸ Ligand Strain…: what a docked geometry costs the ligand (``docs/QM_PLAN.md``).

The number answers the question nothing else in chemsuite answers of a pose: **is this geometry
physically reasonable, or has the ligand been bent into the site?** It is GFN2-xTB, local, in the
gas phase, and it is a strain *energy* and not a ΔG.

**It is a column on the run, not a run of its own.** MM/GBSA rescoring makes a new run because its
number replaces the affinity and re-ranks the poses (:mod:`..dock.gbsa`); a strain does neither.
The poses keep the rank and the affinity they were docked with, and the chemist reads the two
numbers together — a pose that scores well and is badly strained is exactly what this is for.

Each pose is measured on its own, and **a pose xtb cannot do honestly is refused by name** and
counted while the rest go on: one unreadable ligand in a set must not lose the others. Cancelling
keeps the poses already measured, as every per-row tool does.
"""

from __future__ import annotations

import itertools
import logging
import threading
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from rdkit import Chem

from chemsuite.apps.viewer.qm import config, install, run, strain
from chemsuite.apps.viewer.qm.errors import NotInstalled, QmError
from chemsuite.apps.viewer.qm.program import Program
from chemsuite.apps.viewer.workspace.poses import DockedPoses, PoseStrain
from chemsuite.core.jobs import Canceled, CancelToken
from chemsuite.core.jobs.parallel import child_workers, ordered_map
from chemsuite.core.wording import plural
from chemsuite.ui.shell.settings_hub import settings_hub

from ..context import ViewerContext
from ..dock import dock
from ..window import macromolecule_workspace, say

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class StrainSettings:
    """What to ask of xtb for a strain.

    The method and the solvent are not among them: GFN2 in the gas phase is what
    ``docs/qm/x0-review.md`` measured and what every strain in a document has to be, or the
    numbers in one document cannot be read against each other. GFN-FF correlated at 0.94 but
    disagreed by 4.5 kcal/mol, so it is not offered as a strain method at all.
    """

    level: str = run.NORMAL
    #: what is done to the pose before its energy is taken: the heavy atoms are restrained and
    #: everything else settles, which is what ``docs/qm/x1-review.md`` measured and chose. Not
    #: a field of the dialog, for the same reason the method and the solvent are not.
    prepare: str = strain.RESTRAINED
    #: how hard the heavy atoms are held (Eh/Bohr²)
    force_constant: float = strain.FORCE_CONSTANT

    def options(self) -> run.Options:
        return run.Options(method=run.GFN2, solvent=run.GAS, level=self.level)


_last = StrainSettings()


def last_settings() -> StrainSettings:
    return _last


def remember(settings: StrainSettings) -> None:
    global _last
    _last = settings


# -- the engine ----------------------------------------------------------------------------------
def folder(ctx: ViewerContext) -> Path:
    """Where a downloaded xtb is unpacked, this application's own cache."""
    return ctx.cache_folder(install.RELEASE)


def program(ctx: ViewerContext, threads: int = 1) -> Program:
    """The xtb to run: the path set in Settings, chemsuite's downloaded copy, or one on
    ``PATH``. Raises :class:`~...qm.errors.NotInstalled` when there is none."""
    return config.program(settings_hub().settings, folder(ctx), threads=threads)


def problem(ctx: ViewerContext) -> str:
    """Why a strain cannot be measured here, or ``""``. Starts no process."""
    try:
        program(ctx)
    except NotInstalled as absent:
        return f"{absent} Settings ▸ External is where it is set up or downloaded."
    return ""


# -- the poses -------------------------------------------------------------------------------
def molecule_of(ligand: str, molblock: str) -> Chem.Mol:
    """A pose as a molecule, with the hydrogens docking gave it.

    Not :func:`..dock.gbsa.ligand_of`, which kekulizes and insists on whole bond orders because
    a force field needs them. A tight-binding method reads nothing from bond orders — it builds
    its Hamiltonian from the elements and where they are — so a pose whose bond orders were
    guessed is not penalized for the guess, and nothing here looks at them. What it does need is
    every hydrogen, which :func:`...qm.molecule.prepared` refuses the molecule for by name.
    """
    mol = Chem.MolFromMolBlock(molblock, removeHs=False)
    if mol is None or not mol.GetNumAtoms():
        raise QmError(f"{ligand}: its pose could not be read")
    if mol.GetNumConformers() == 0:
        raise QmError(f"{ligand}: its pose has no coordinates")
    return mol


def strain_of(
    ligand: str,
    molblock: str,
    engine: Program,
    settings: StrainSettings,
    cancel: CancelToken | None = None,
) -> PoseStrain:
    """One pose's strain, as the document keeps it."""
    mol = molecule_of(ligand, molblock)
    found, _relaxed = strain.local(
        mol,
        engine,
        settings.options(),
        cancel,
        prepare=settings.prepare,
        force_constant=settings.force_constant,
    )
    return PoseStrain(
        kcal=found.kcal,
        moved=found.moved,
        settled=found.settled,
        method=found.method,
        solvent=found.solvent,
        prepared=found.prepared,
        force_constant=found.force_constant,
    )


@dataclass
class Measured:
    """What a measurement came back with, finished or canceled partway.

    *strains* is by the pose's place in the run, so the run can be rebuilt however its poses are
    ordered; *refused* holds the poses xtb could not do honestly, each with what it was told.
    """

    strains: dict[int, PoseStrain] = field(default_factory=dict)
    refused: list[tuple[str, str]] = field(default_factory=list)

    @property
    def worst(self) -> float | None:
        """The largest strain measured, which is the one worth saying out loud."""
        return max((found.kcal for found in self.strains.values()), default=None)


def chosen_poses(run_poses: DockedPoses, only: Sequence[int] | None = None) -> list[int]:
    """Which poses to measure, by their place in *run_poses*: all of them, or *only*."""
    if only is None:
        return list(range(len(run_poses.poses)))
    return [index for index in dict.fromkeys(only) if 0 <= index < len(run_poses.poses)]


def best_per_ligand(run_poses: DockedPoses) -> list[int]:
    """The best-ranked pose of each ligand, by its place in *run_poses*.

    A whole run of nine poses a ligand costs nine strains a ligand; a chemist comparing ligands
    wants the pose they would look at, which is the one the engine put first.
    """
    best: dict[str, tuple[int, int]] = {}
    for index, pose in enumerate(run_poses.poses):
        held = best.get(pose.ligand)
        if held is None or pose.rank < held[1]:
            best[pose.ligand] = (index, pose.rank)
    return sorted(index for index, _rank in best.values())


def measure_poses(
    ctx: ViewerContext,
    run_poses: DockedPoses,
    only: Sequence[int] | None = None,
    settings: StrainSettings | None = None,
):
    """Measure the strain of *run_poses*' poses and keep it with them, as a job.

    None when there is nothing to measure, or when xtb is not set up — the dialog says so before
    this is reached (:func:`problem`), and a command invoked another way must not start a job
    that cannot run.
    """
    chosen = chosen_poses(run_poses, only)
    if not chosen or problem(ctx):
        return None
    asked = settings or last_settings()
    remember(asked)
    engine = program(ctx)
    protein, number = run_poses.protein, run_poses.number
    work_items = [(index, run_poses.poses[index]) for index in chosen]
    counter, lock = itertools.count(1), threading.Lock()

    def work(job) -> Measured:
        made = Measured()

        def counted(_result) -> None:
            with lock:
                job.report(next(counter), len(work_items))

        def one(item) -> tuple[int, PoseStrain | None, str]:
            index, pose = item
            try:
                return index, strain_of(pose.ligand, pose.molblock, engine, asked,
                                        job.cancel_token), ""  # fmt: skip
            except QmError as refused:
                log.info("no strain for %s pose %s: %s", pose.ligand, pose.rank, refused)
                return index, None, str(refused)

        # xtb is one thread per calculation (gate 4), so the poses fill the machine instead,
        # the way ``dock.run`` lets Vina's ligands fill it
        with ThreadPoolExecutor(max(1, child_workers())) as pool:
            results = ordered_map(one, work_items, pool, cancel=job.cancel_token,
                                  finished=counted)  # fmt: skip
            try:
                for index, found, refused in results:
                    if found is not None:
                        made.strains[index] = found
                    else:
                        made.refused.append((run_poses.poses[index].ligand, refused))
            except Canceled as stop:
                raise Canceled(made) from stop
        return made

    def done(made: Measured) -> None:
        if made is None:  # canceled before a single pose was finished
            return
        workspace = macromolecule_workspace(ctx)
        kept = workspace.docked(protein, number)
        if kept is None:  # the run, or its protein, is gone: the chemist asked for it to go
            say(ctx, f"{protein}'s run {number} is no longer in this document")
            return
        if made.strains and workspace.replace_docked(kept.with_strain(made.strains)):
            dock.show_runs(ctx, protein, number)
        say(ctx, summary(made))

    return ctx.run(
        f"Measuring the strain of {plural(len(work_items), 'pose')}…",
        work,
        done,
        keep_partial=True,
    )


def summary(made: Measured) -> str:
    """What the status bar says a measurement came to."""
    if not made.strains:
        return "No pose's strain could be measured"
    said = f"{plural(len(made.strains), 'pose')} measured"
    worst = made.worst
    if worst is not None:
        said += f", worst {worst:.1f} kcal/mol"
    if made.refused:
        said += f", {len(made.refused)} that xtb could not do"
    return said
