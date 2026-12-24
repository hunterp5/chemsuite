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
"""Docking many ligands with either engine: progress, cancel, and the ligands that finished kept.

Each ligand is one :class:`Docked` — its poses, or why it has none — in the order they were
given. Which program docks them is the *options* a run is given: the bundled Vina's
(:class:`~.vina.Options`), or gnina's (:class:`~.gnina.Options`) with the
:class:`~.gnina.Program` to run it. The receptor is written once for the whole run
(:func:`~.vina.written`), and both engines are handed the same PDBQT.

**How many run at once is the engine's to say** (:func:`engine_workers`). Vina runs
single-threaded (``--cpu 1``), so its ligands run beside each other, one per hardware thread
but one (:func:`~chemsuite.core.jobs.parallel.child_workers`); gnina's run **one at a time**,
because they share one GPU. A cancel stops the rest either way and raises
:class:`~chemsuite.core.jobs.Canceled` carrying what was finished.

The two engines do not agree on what the best pose is, either: Vina's order is its energy and
gnina's is whatever ``--pose_sort_order`` it was given, so anything that sorts poses afresh
sorts them with :func:`best_first`.
"""

from __future__ import annotations

import itertools
import threading
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from rdkit import Chem

from chemsuite.core.jobs import Canceled, CancelToken, Progress
from chemsuite.core.jobs.parallel import child_workers, ordered_map

from . import gnina
from .box import Box
from .pdbqt import PdbqtError, Receptor
from .vina import Options, Pose, VinaError, Written, dock_one, score_only, written

#: what a run can be asked of: the bundled Vina's settings or gnina's
Settings = Options | gnina.Options


@dataclass(frozen=True)
class Docked:
    """What came of one ligand."""

    index: int  # where it was in the input
    poses: tuple[Pose, ...] = ()
    error: str = ""

    @property
    def best(self) -> Pose | None:
        return self.poses[0] if self.poses else None


@dataclass(frozen=True)
class Job:
    """Everything one ligand needs, so a worker takes a single argument."""

    index: int
    mol: Chem.Mol
    receptor: Receptor
    box: Box | None
    options: Settings
    cache: Path | None = None
    rescore: bool = False
    cancel: CancelToken | None = field(default=None, compare=False)
    #: the receptor the run wrote once, for this ligand to be docked against
    files: Written | None = field(default=None, compare=False)
    #: the gnina to run, when :attr:`options` are gnina's; None for the bundled Vina
    program: gnina.Program | None = field(default=None, compare=False)


def engine_workers(options: Settings | None, asked: int | None = None) -> int:
    """How many of this engine may run beside each other; *asked* overrides it.

    **Gnina runs one at a time.** Its work is on the GPU, which is one device that it offers
    no way to share: a second process takes a second copy of the network's memory on the same
    card and the two contend for it, so a library is docked ligand after ligand. That holds
    for ``--no_gpu`` too, where nothing is measured yet (``docs/dock/g0-review.md`` timed one
    CPU ligand, not several at once).

    Vina is a single-threaded program per ligand, so its ligands fill the machine
    (:func:`~chemsuite.core.jobs.parallel.child_workers`).
    """
    if asked:
        return asked
    return 1 if isinstance(options, gnina.Options) else child_workers()


def best_first(poses: Sequence[Pose], options: Settings | None = None) -> list[Pose]:
    """*poses* in the order this engine calls best first.

    Vina ranks by energy, lowest first. Gnina ranks by whatever ``--pose_sort_order`` it was
    given: ``CNNscore`` and ``CNNaffinity`` are higher-is-better and ``Energy`` is Vina's own
    measure again. A pose missing the number it would be sorted on goes last.
    """
    if isinstance(options, gnina.Options):
        if options.pose_sort_order == gnina.BY_CNN_SCORE:
            return sorted(poses, key=lambda pose: _higher_better(pose.cnn_score))
        if options.pose_sort_order == gnina.BY_CNN_AFFINITY:
            return sorted(poses, key=lambda pose: _higher_better(pose.cnn_affinity))
    return sorted(poses, key=lambda pose: pose.affinity)


def _higher_better(value: float | None) -> tuple[int, float]:
    """A sort key for a number whose larger value is the better one; None sorts last."""
    return (1, 0.0) if value is None else (0, -float(value))


def _one(job: Job) -> Docked:
    try:
        if isinstance(job.options, gnina.Options):
            return _one_gnina(job, job.options)
        if job.rescore:
            affinity = score_only(job.receptor, job.mol, job.box, job.options, job.cancel,
                                  job.cache, files=job.files)  # fmt: skip
            return Docked(job.index, (Pose(job.mol, 1, affinity),))
        if job.box is None:
            raise VinaError("Docking needs a search box.")
        poses = dock_one(job.receptor, job.mol, job.box, job.options, job.cancel, job.cache,
                         files=job.files)  # fmt: skip
        return Docked(job.index, tuple(poses))
    except (VinaError, gnina.GninaError, PdbqtError) as err:
        return Docked(job.index, error=str(err))


def _one_gnina(job: Job, options: gnina.Options) -> Docked:
    """One ligand through gnina. Its ``score_only`` gives back a whole pose, with the network's
    two numbers on it, where Vina's gives an energy alone."""
    if job.rescore:
        pose = gnina.score_only(job.receptor, job.mol, job.box, options, job.cancel,
                                job.program, files=job.files)  # fmt: skip
        return Docked(job.index, (pose,))
    if job.box is None:
        raise gnina.GninaError("Docking needs a search box.")
    poses = gnina.dock_one(job.receptor, job.mol, job.box, options, job.cancel, job.program,
                           files=job.files)  # fmt: skip
    return Docked(job.index, tuple(poses))


def dock_many(
    receptor: Receptor,
    mols: Sequence[Chem.Mol],
    box: Box,
    options: Settings | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
    cache: Path | None = None,
    workers: int | None = None,
    program: gnina.Program | None = None,
) -> list[Docked]:
    """Dock every molecule of *mols* into *receptor* inside *box*, in order.

    *options* choose the engine, and *program* is the gnina to run when they are gnina's.

    Raises :class:`~chemsuite.core.jobs.Canceled` with the ligands already finished as its
    ``partial``, so the caller can keep those rows.
    """
    return _many(receptor, mols, box, options, progress, cancel, cache, workers, False, program)


def rescore_many(
    receptor: Receptor,
    mols: Sequence[Chem.Mol],
    box: Box | None = None,
    options: Settings | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
    cache: Path | None = None,
    workers: int | None = None,
    program: gnina.Program | None = None,
) -> list[Docked]:
    """Score every pose of *mols* where it already sits: one :class:`Pose` each.

    Through gnina that pose carries the network's two numbers as well, which is the affordable
    way to use it: scoring a pose costs about 1.5 s against a minute to dock one
    (``docs/dock/g0-review.md``).
    """
    return _many(receptor, mols, box, options, progress, cancel, cache, workers, True, program)


def _many(
    receptor: Receptor,
    mols: Sequence[Chem.Mol],
    box: Box | None,
    options: Settings | None,
    progress: Progress | None,
    cancel: CancelToken | None,
    cache: Path | None,
    workers: int | None,
    rescore: bool,
    program: gnina.Program | None = None,
) -> list[Docked]:
    settings: Settings = options or Options()
    done: list[Docked] = []
    total = len(mols)
    if not total:
        return done

    counter = itertools.count(1)
    lock = threading.Lock()

    def counted(_result: Docked) -> None:
        if progress is not None:
            with lock:
                progress(next(counter), total)

    # the receptor is written once, not once a ligand: it is the whole protein, and a library
    # wrote the same file again for every ligand in it
    with written(receptor) as files:
        jobs = [
            Job(i, mol, receptor, box, settings, cache, rescore, cancel, files, program)
            for i, mol in enumerate(mols)
        ]
        # both engines are child programs, so threads are enough to run what may run at once
        with ThreadPoolExecutor(engine_workers(settings, workers)) as pool:
            results = ordered_map(_one, jobs, pool, cancel=cancel, finished=counted)
            try:
                for result in results:
                    done.append(result)
            except Canceled as stop:
                raise Canceled(done) from stop
    return done
