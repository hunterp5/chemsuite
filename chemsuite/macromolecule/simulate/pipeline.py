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

"""A prepared complex run from start to end: the one chain the app and the gate share.

:func:`run_complex` minimizes the complex in implicit solvent, solvates it, finds the contacts
that hold each transition metal (D6, stage 1) and runs the dynamics, writing into one folder:

- ``trajectory.dcd``, the frames (:mod:`.trajectory` reads them with no OpenMM);
- ``system.json``, the solvated system, which the frames' atoms are (for playing and analysis);
- ``start.npy``, its positions when the dynamics began (Å, float32), the reference a frame is
  compared with;
- ``run.json``, what was run and how it went (:class:`MdRun`), written when the run ends or is
  stopped;
- ``request.json``, what the dynamics were asked to do (the force field, protocol, metal
  contacts and restraints), and ``checkpoint.xml`` with ``checkpoint.json``, the State
  production last saved and how far it had got: together they let :func:`resume_run` go on
  with a stopped run, or extend a finished one, appending to its frames (MD_PLAN, D5).
"""

from __future__ import annotations

import json
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.macromolecule.structure.model import Structure

from .dynamics import EQUILIBRATE, HEAT, MINIMIZE, PRODUCE, MdResult, MdSpec
from .minimise import free_atoms, metal_contacts, minimise
from .restraints import RestraintSpec, RunRestraint, for_run
from .runner import Checkpointing, Resumed, Simulator
from .solvate import Solvated, SolvationSpec
from .spec import (
    EXPLICIT,
    TIP3P,
    TRANSITION_METALS,
    ForceFieldSpec,
    MinimiseSettings,
    SpecError,
    SystemSpec,
)
from .trajectory import TrajectoryError, count_frames, truncate

TRAJECTORY, SYSTEM, START, RUN = "trajectory.dcd", "system.json", "start.npy", "run.json"
REQUEST, STATE, CHECKPOINT = "request.json", "checkpoint.xml", "checkpoint.json"
#: the water model a run solvates with (the gate measured TIP3P with ff14SB)
WATER = TIP3P  # a run's water when it names none
#: the steps before the dynamics, as :data:`Advance` names them
SOLVATE = "solvate"

#: what a run reports as it goes: (step, ps done of the whole run, ps the whole run lasts,
#: energy in kJ/mol, temperature in K). The minimization and solvation report 0 ps.
Advance = Callable[[str, float, float, float, float], None]


@dataclass(frozen=True)
class MdRun:
    """A run of a complex, done or stopped: where its files are and how it went. *result* is
    None when it stopped before the dynamics wrote anything."""

    folder: Path
    protocol: MdSpec
    solvation: SolvationSpec = field(default_factory=SolvationSpec)
    added: Solvated = field(default_factory=Solvated)
    complex_atoms: int = 0
    net_charge: float = 0.0
    result: MdResult | None = None

    @property
    def trajectory(self) -> Path:
        return self.folder / TRAJECTORY

    @property
    def stopped(self) -> bool:
        return self.result is None or self.result.stopped

    @property
    def produced_ps(self) -> float:
        """How much production the frames hold."""
        return self.result.trajectory.length_ps if self.result is not None else 0.0

    def warnings(self) -> list[str]:
        if self.result is None:
            return ["Stopped before the dynamics began: nothing was written"]
        return self.result.warnings(self.protocol.temperature)

    def to_json(self) -> dict[str, Any]:
        return {
            "folder": str(self.folder),
            "protocol": self.protocol.to_json(),
            "solvation": self.solvation.to_json(),
            "added": self.added.to_json(),
            "complex_atoms": self.complex_atoms,
            "net_charge": self.net_charge,
            "result": None if self.result is None else self.result.to_json(),
        }

    @classmethod
    def from_json(cls, saved: Any) -> MdRun | None:
        """The run *saved* holds, or None when it is not one."""
        if not isinstance(saved, dict) or not isinstance(saved.get("folder"), str):
            return None
        try:
            protocol = MdSpec.from_json(saved.get("protocol"))
            solvation = SolvationSpec.from_json(saved.get("solvation", {}))
        except SpecError:
            return None
        atoms, charge = saved.get("complex_atoms", 0), saved.get("net_charge", 0.0)
        return cls(
            Path(saved["folder"]),
            protocol,
            solvation,
            Solvated.from_json(saved.get("added")),
            int(atoms) if isinstance(atoms, int) and not isinstance(atoms, bool) else 0,
            float(charge) if isinstance(charge, (int, float)) and not isinstance(charge, bool)
            else 0.0,
            MdResult.from_json(saved.get("result")),
        )  # fmt: skip


@dataclass(frozen=True)
class Checkpoint:
    """Where a run's production last saved itself: the frames written then, the step reached
    and its time (ps of production)."""

    frames: int
    step: int
    time_ps: float


def checkpointing(folder: Path) -> Checkpointing:
    return Checkpointing(folder / STATE, folder / CHECKPOINT)


def resumable(folder: Path | str) -> Checkpoint | None:
    """The checkpoint a run in *folder* can go on from, or None: one made before checkpoints
    (D5), stopped before production, or whose files are gone or damaged."""
    folder = Path(folder)
    if not all((folder / name).is_file() for name in (REQUEST, STATE, SYSTEM, START,
                                                      TRAJECTORY)):  # fmt: skip
        return None
    try:
        saved = json.loads((folder / CHECKPOINT).read_text(encoding="utf-8"))
        frames, step = saved["frames"], saved["step"]
        if type(frames) is not int or type(step) is not int or frames < 0 or step < 0:
            return None
        if count_frames(folder / TRAJECTORY) < frames:
            return None
        return Checkpoint(frames, step, float(saved.get("time_ps", 0.0)))
    except (OSError, ValueError, KeyError, TypeError, TrajectoryError):
        return None


def read_run(folder: Path | str) -> MdRun | None:
    """The run whose files are in *folder*, or None when its ``run.json`` is missing or not
    understood."""
    path = Path(folder) / RUN
    try:
        return MdRun.from_json(json.loads(path.read_text(encoding="utf-8")))
    except (OSError, ValueError):
        return None


def progress_of(protocol: MdSpec, step: str, time_ps: float) -> float:
    """ps of the whole run done, from a step's own *time_ps* (each step counts from zero)."""
    before = {
        HEAT: 0.0,
        EQUILIBRATE: protocol.heat_ps,
        PRODUCE: protocol.heat_ps + protocol.equilibrate_ps,
    }
    if step not in before:
        return 0.0
    return min(before[step] + time_ps, protocol.total_ps)


def run_complex(
    worker: Simulator,
    s: Structure,
    system: SystemSpec,
    protocol: MdSpec,
    folder: Path | str,
    *,
    built: Iterable[int] = (),
    model: int = 0,
    protein: str = "",
    settings: MinimiseSettings | None = None,
    solvation: SolvationSpec | None = None,
    forcefield: ForceFieldSpec | None = None,
    restraints: Sequence[RestraintSpec] = (),
    device: int = -1,
    progress: Advance | None = None,
    cancel: CancelToken | None = None,
) -> MdRun:
    """Minimize, solvate and run *s*'s *model* as *system* (:func:`.build.system_spec`), its
    files in *folder*. *built* are the uids Prepare built, free to move; *protein* is what the
    document calls the structure, which the trajectory names. *restraints* are the chemist's own,
    by uid, held through the dynamics (the minimization before solvation holds every deposited
    heavy atom already). *forcefield* is the run's (its protein, small-molecule and water
    force fields; ``settings``' protein with TIP3P when None): the minimization before solvation
    uses it too, in ``settings``' implicit solvent. The dynamics run on ``settings.platform``,
    GPU *device*, and save a checkpoint as production goes (:func:`resume_run`).

    Raises :class:`~.build.BuildError` or :class:`~.runner.SimulateError` with what stopped
    it. Cancelling raises :class:`~chemsuite.core.jobs.Cancelled` carrying the :class:`MdRun`
    of what had been written (its ``result`` None before the dynamics began).
    """
    settings = settings or MinimiseSettings()
    solvation = solvation or SolvationSpec()
    implicit = settings.forcefield()
    water = replace(forcefield or ForceFieldSpec(protein=implicit.protein, water=WATER),
                    solvent=EXPLICIT)  # fmt: skip
    if forcefield is not None:  # the run's own force fields, minimized in implicit solvent
        implicit = replace(water, solvent=implicit.solvent)
    if why := protocol.water_problem(water.water):
        raise SpecError(why)
    for_run(restraints, system.uid)  # an atom a restraint names is missing: say so at once
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    total = protocol.total_ps
    run = MdRun(folder, protocol, solvation)

    def say(step: str, done_ps: float = 0.0, energy: float = 0.0, temperature: float = 0.0):
        if progress is not None:
            progress(step, done_ps, total, energy, temperature)

    def stopped(made: MdRun) -> Cancelled:
        _write(made)
        return Cancelled(made)

    say(MINIMIZE)
    try:
        relaxed = minimise(worker, s, system, implicit, settings.protocol(),
                           built=built, model=model, platform=settings.platform,
                           cancel=cancel)  # fmt: skip
    except Cancelled:
        raise stopped(run) from None
    charged = relaxed.system
    start = np.array(relaxed.result.xyz)
    run = replace(run, complex_atoms=charged.n_atoms, net_charge=float(charged.net_charge))

    say(SOLVATE)
    try:
        solvated, xyz, added = worker.solvate(charged, water, start, solvation, cancel=cancel)
    except Cancelled:
        raise stopped(run) from None
    run = replace(run, added=added)
    held_by_user = for_run(restraints, solvated.uid)  # the complex's atoms keep their uids
    (folder / SYSTEM).write_text(json.dumps(solvated.to_json()), encoding="utf-8")
    np.save(folder / START, xyz.astype(np.float32))

    def report(step: str, time_ps: float, energy: float, temperature: float) -> None:
        say(step, progress_of(protocol, step, time_ps), energy, temperature)

    # each transition metal held by the contacts it has after minimization (D6, stage 1)
    held = metal_contacts(charged, start, free_atoms(charged, built), TRANSITION_METALS)
    (folder / REQUEST).write_text(json.dumps({
        "forcefield": water.to_json(),
        "protocol": protocol.to_json(),
        "complex_atoms": charged.n_atoms,
        "metal_contacts": [[int(i), int(j)] for i, j in held],
        "restraints": [r.to_json() for r in held_by_user],
        "run": run.to_json(),  # the box, for a run whose run.json was never written
    }), encoding="utf-8")  # fmt: skip
    try:
        result = worker.md(solvated, water, xyz, protocol, folder / TRAJECTORY,
                           platform=settings.platform, device=device,
                           complex_atoms=charged.n_atoms, metal_contacts=held,
                           restraints=held_by_user, checkpoint=checkpointing(folder),
                           progress=report, cancel=cancel)  # fmt: skip
    except Cancelled as cancelled:
        partial = cancelled.partial
        raise stopped(replace(run, result=_named(partial, protein))) from None
    run = replace(run, result=_named(result, protein))
    _write(run)
    return run


def resume_run(
    worker: Simulator,
    folder: Path | str,
    produce_ps: float = 0.0,
    *,
    protein: str = "",
    platform: str = "",
    device: int = -1,
    progress: Advance | None = None,
    cancel: CancelToken | None = None,
) -> MdRun:
    """Go on with the run in *folder* from its checkpoint, to *produce_ps* of production in all
    (0: what it was asked for; more extends it), on *platform* and GPU *device*. Frames written
    after the checkpoint are cut off first; the new ones join the same trajectory, and the
    production step is added to the run's phases.

    Raises :exc:`~.spec.SpecError` when there is no checkpoint to go on from, and as
    :func:`run_complex` otherwise; cancelling raises :class:`~chemsuite.core.jobs.Cancelled`
    carrying the :class:`MdRun` as far as it got.
    """
    folder = Path(folder)
    at = resumable(folder)
    if at is None:
        raise SpecError("This run has no checkpoint to go on from")
    saved = json.loads((folder / REQUEST).read_text(encoding="utf-8"))
    system = SystemSpec.from_json(json.loads((folder / SYSTEM).read_text(encoding="utf-8")))
    water = ForceFieldSpec.from_json(saved["forcefield"])
    protocol = MdSpec.from_json(saved["protocol"])
    if produce_ps > 0:
        protocol = replace(protocol, produce_ps=produce_ps)
    if at.time_ps >= protocol.produce_ps:
        raise SpecError("This run has reached the production asked for: extend it instead")
    before = read_run(folder) or MdRun.from_json(saved.get("run")) or MdRun(folder, protocol)
    before = replace(before, folder=folder, protocol=protocol)
    old = before.result
    name = old.trajectory.protein if old is not None and old.trajectory.protein else protein
    truncate(folder / TRAJECTORY, at.frames)
    total = protocol.total_ps

    def report(step: str, time_ps: float, energy: float, temperature: float) -> None:
        if progress is not None:
            progress(step, progress_of(protocol, step, time_ps), total, energy, temperature)

    held = [RunRestraint.from_json(r) for r in saved.get("restraints", [])]
    contacts = [(int(i), int(j)) for i, j in saved.get("metal_contacts", [])]
    try:
        result = worker.md(system, water, np.load(folder / START), protocol,
                           folder / TRAJECTORY, platform=platform, device=device,
                           complex_atoms=int(saved.get("complex_atoms", 0)),
                           metal_contacts=contacts, restraints=held,
                           checkpoint=checkpointing(folder), resume=Resumed(at.frames, at.step),
                           progress=report, cancel=cancel)  # fmt: skip
    except Cancelled as cancelled:
        partial = _joined(old, cancelled.partial, name)
        made = replace(before, result=partial if partial is not None else old)
        _write(made)
        raise Cancelled(made) from None
    made = replace(before, result=_joined(old, result, name))
    _write(made)
    return made


def _joined(old: MdResult | None, new: Any, protein: str) -> MdResult | None:
    """*new*, a resumed run's result, after *old*: the phases of both, the frames *new*
    counted in the file (all of them), the protein the run was of."""
    named = _named(new, protein)
    if named is None or old is None:
        return named
    return replace(named, phases=old.phases + named.phases)


def _named(result: Any, protein: str) -> MdResult | None:
    """*result* with its trajectory naming the protein it started from."""
    if not isinstance(result, MdResult):
        return None
    return replace(result, trajectory=replace(result.trajectory, protein=protein))


def _write(run: MdRun) -> None:
    (run.folder / RUN).write_text(json.dumps(run.to_json()), encoding="utf-8")
