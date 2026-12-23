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
- ``build.json``, how the system was built (:class:`BuiltSystem`): the force fields, the box
  asked for and what solvation added, the metal contacts;
- ``run.json``, what was run and how it went (:class:`MdRun`), written when the run ends or is
  stopped;
- ``request.json``, what the dynamics were asked to do (the force field, protocol, metal
  contacts and restraints), and ``checkpoint.xml`` with ``checkpoint.json``, the State
  production last saved and how far it had got: together they let :func:`resume_run` go on
  with a stopped run, or extend a finished one, appending to its frames (MD_PLAN, D5).
"""

from __future__ import annotations

import json
import shutil
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.core.jobs import Canceled, CancelToken

from . import build, periodic
from .dynamics import EQUILIBRATE, HEAT, MINIMIZE, PRODUCE, MdResult, MdSpec
from .minimize import free_atoms, metal_contacts
from .minimize import minimize as relax
from .restraints import RestraintSpec, RunRestraint, for_run
from .runner import Checkpointing, Resumed, Simulator
from .solvate import ALIGNABLE, Solvated, SolvationSpec
from .spec import (
    EXPLICIT,
    TIP3P,
    TRANSITION_METALS,
    ForceFieldSpec,
    MinimizeSettings,
    SpecError,
    SystemSpec,
)
from .trajectory import TrajectoryError, count_frames, truncate

TRAJECTORY, SYSTEM, START, RUN = "trajectory.dcd", "system.json", "start.npy", "run.json"
REQUEST, STATE, CHECKPOINT = "request.json", "checkpoint.xml", "checkpoint.json"
BUILD = "build.json"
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


@dataclass(frozen=True)
class BuiltSystem:
    """A complex minimized and solvated, ready to run (:func:`build_system`): where its files
    are and what went into them. The files are the run's own: ``system.json``, ``start.npy`` and
    ``build.json`` (this record)."""

    folder: Path
    forcefield: ForceFieldSpec  # explicit solvent: the force fields the run uses
    solvation: SolvationSpec
    added: Solvated
    complex_atoms: int
    net_charge: float
    #: the (metal, atom) pairs that hold each transition metal, after minimization (D6)
    metal_contacts: tuple[tuple[int, int], ...] = ()
    minimized: bool = True
    #: how close the complex came to its own nearest periodic image as built (Å; 0: not known,
    #: a system built before S6)
    nearest_image: float = 0.0

    def to_json(self) -> dict[str, Any]:
        return {
            "forcefield": self.forcefield.to_json(),
            "solvation": self.solvation.to_json(),
            "added": self.added.to_json(),
            "complex_atoms": self.complex_atoms,
            "net_charge": self.net_charge,
            "metal_contacts": [[i, j] for i, j in self.metal_contacts],
            "minimized": self.minimized,
            "nearest_image": self.nearest_image,
        }

    @classmethod
    def from_json(cls, folder: Path | str, saved: Any) -> BuiltSystem | None:
        """The system *saved* describes, its files in *folder*; None when it is not one."""
        if not isinstance(saved, dict):
            return None
        try:
            forcefield = ForceFieldSpec.from_json(saved.get("forcefield"))
            solvation = SolvationSpec.from_json(saved.get("solvation", {}))
        except SpecError:
            return None
        atoms, charge = saved.get("complex_atoms"), saved.get("net_charge", 0.0)
        if type(atoms) is not int or atoms <= 0 or isinstance(charge, bool):
            return None
        pairs = saved.get("metal_contacts", [])
        contacts = tuple(
            (int(p[0]), int(p[1])) for p in pairs
            if isinstance(p, list) and len(p) == 2 and all(type(v) is int for v in p)
        ) if isinstance(pairs, list) else ()  # fmt: skip
        minimized = saved.get("minimized", True)
        near = saved.get("nearest_image", 0.0)
        near_ok = isinstance(near, (int, float)) and not isinstance(near, bool) and near >= 0
        return cls(
            Path(folder), forcefield, solvation, Solvated.from_json(saved.get("added")), atoms,
            float(charge) if isinstance(charge, (int, float)) else 0.0, contacts,
            minimized if isinstance(minimized, bool) else True,
            float(near) if near_ok else 0.0,
        )  # fmt: skip


def read_built(folder: Path | str) -> BuiltSystem | None:
    """The system built in *folder*, or None when its files are missing or not understood."""
    folder = Path(folder)
    if not all((folder / name).is_file() for name in (BUILD, SYSTEM, START)):
        return None
    try:
        saved = json.loads((folder / BUILD).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return BuiltSystem.from_json(folder, saved)


def read_system(folder: Path | str) -> tuple[SystemSpec, np.ndarray]:
    """The system in *folder* and its starting positions (Å). Raises OSError when a file is
    missing and ValueError (:class:`~.spec.SpecError` among them) when one is not a system."""
    folder = Path(folder)
    system = SystemSpec.from_json(json.loads((folder / SYSTEM).read_text(encoding="utf-8")))
    xyz = np.load(folder / START, allow_pickle=False).astype(np.float64)
    if xyz.shape != (system.n_atoms, 3):
        raise ValueError(f"{START} holds {len(xyz)} positions for {system.n_atoms} atoms")
    return system, xyz


def build_system(
    worker: Simulator,
    s: Structure,
    system: SystemSpec,
    folder: Path | str,
    *,
    built: Iterable[int] = (),
    model: int = 0,
    settings: MinimizeSettings | None = None,
    solvation: SolvationSpec | None = None,
    forcefield: ForceFieldSpec | None = None,
    minimize: bool = True,
    progress: Callable[[str], None] | None = None,
    cancel: CancelToken | None = None,
) -> BuiltSystem:
    """Minimize *s*'s *model* as *system* in implicit solvent and put it in a box of water with
    ions, its files in *folder*: what a run starts from, which can be looked at before it runs.

    *built* are the uids Prepare built, free to move. *forcefield* gives the run's force fields
    (``settings``' protein with TIP3P when None); the minimization uses them too, in
    ``settings``' implicit solvent, on ``settings.platform``. Without *minimize* the complex goes
    into the box as Prepare left it (the run's own minimization still comes first). *progress*
    is told each step as it starts (:data:`~.dynamics.MINIMIZE`, :data:`SOLVATE`).

    Raises :class:`~.build.BuildError` or :class:`~.runner.SimulateError` with what stopped it.
    Canceling raises :class:`~chemsuite.core.jobs.Canceled` carrying ``(complex_atoms,
    net_charge)`` once the complex is charged, or None before.
    """
    settings = settings or MinimizeSettings()
    solvation = solvation or SolvationSpec()
    implicit = settings.forcefield()
    water = replace(forcefield or ForceFieldSpec(protein=implicit.protein, water=WATER),
                    solvent=EXPLICIT)  # fmt: skip
    if forcefield is not None:  # the run's own force fields, minimized in implicit solvent
        implicit = replace(water, solvent=implicit.solvent)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    if progress is not None:
        progress(MINIMIZE)
    if minimize:
        relaxed = relax(worker, s, system, implicit, settings.protocol(), built=built,
                           model=model, platform=settings.platform, cancel=cancel)  # fmt: skip
        charged, start = relaxed.system, np.array(relaxed.result.xyz)
    else:
        charged = worker.charges(system, implicit, cancel=cancel)
        start = build.positions(s, charged, model)
    made = (charged.n_atoms, float(charged.net_charge))
    if progress is not None:
        progress(SOLVATE)
    if solvation.align and solvation.shape in ALIGNABLE:  # the complex's long axis on the box's
        rotation, center = periodic.aligning(start)
        start = (start - center) @ rotation.T + center
    vectors = periodic.box_for(solvation, start)
    try:
        solvated, xyz, added = worker.solvate(charged, water, start, solvation, vectors=vectors,
                                              cancel=cancel)  # fmt: skip
    except Canceled:
        raise Canceled(made) from None
    # each transition metal held by the contacts it has after minimization (D6, stage 1)
    held = metal_contacts(charged, start, free_atoms(charged, built), TRANSITION_METALS)
    out = BuiltSystem(folder, water, solvation, added, charged.n_atoms,
                      float(charged.net_charge), tuple(held), minimize,
                      periodic.nearest_image_distance(start, vectors))  # fmt: skip
    (folder / SYSTEM).write_text(json.dumps(solvated.to_json()), encoding="utf-8")
    np.save(folder / START, xyz.astype(np.float32))
    (folder / BUILD).write_text(json.dumps(out.to_json()), encoding="utf-8")
    return out


def run_built(
    worker: Simulator,
    system: BuiltSystem,
    protocol: MdSpec,
    folder: Path | str,
    *,
    protein: str = "",
    platform: str = "",
    restraints: Sequence[RestraintSpec] = (),
    device: int = -1,
    progress: Advance | None = None,
    cancel: CancelToken | None = None,
) -> MdRun:
    """Run the built *system* (:func:`build_system`) under *protocol*, its files in *folder*
    (the system's own folder, or a new one its files are copied into). *protein* is what the
    document calls the structure, which the trajectory names; *restraints* are the chemist's
    own, by uid, held through the dynamics. The run goes on *platform*, GPU *device*, and
    saves a checkpoint as production goes (:func:`resume_run`).

    Raises :class:`~.spec.SpecError` when the protocol cannot run in the system's water, and as
    :func:`run_complex` otherwise.
    """
    if why := protocol.water_problem(system.forcefield.water):
        raise SpecError(why)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    if folder.resolve() != system.folder.resolve():
        for name in (SYSTEM, START, BUILD):
            shutil.copyfile(system.folder / name, folder / name)
    solvated, xyz = read_system(folder)
    held_by_user = for_run(restraints, solvated.uid)  # the complex's atoms keep their uids
    run = MdRun(folder, protocol, system.solvation, system.added, system.complex_atoms,
                system.net_charge)  # fmt: skip
    total = protocol.total_ps

    def report(step: str, time_ps: float, energy: float, temperature: float) -> None:
        if progress is not None:
            progress(step, progress_of(protocol, step, time_ps), total, energy, temperature)

    (folder / REQUEST).write_text(json.dumps({
        "forcefield": system.forcefield.to_json(),
        "protocol": protocol.to_json(),
        "complex_atoms": system.complex_atoms,
        "metal_contacts": [[int(i), int(j)] for i, j in system.metal_contacts],
        "restraints": [r.to_json() for r in held_by_user],
        "run": run.to_json(),  # the box, for a run whose run.json was never written
    }), encoding="utf-8")  # fmt: skip
    try:
        result = worker.md(solvated, system.forcefield, xyz, protocol, folder / TRAJECTORY,
                           platform=platform, device=device,
                           complex_atoms=system.complex_atoms,
                           metal_contacts=system.metal_contacts, restraints=held_by_user,
                           checkpoint=checkpointing(folder), progress=report,
                           cancel=cancel)  # fmt: skip
    except Canceled as canceled:
        made = replace(run, result=_named(canceled.partial, protein))
        _write(made)
        raise Canceled(made) from None
    run = replace(run, result=_named(result, protein))
    _write(run)
    return run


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
    settings: MinimizeSettings | None = None,
    solvation: SolvationSpec | None = None,
    forcefield: ForceFieldSpec | None = None,
    restraints: Sequence[RestraintSpec] = (),
    device: int = -1,
    progress: Advance | None = None,
    cancel: CancelToken | None = None,
) -> MdRun:
    """Minimize, solvate and run *s*'s *model* as *system* (:func:`.build.system_spec`), its
    files in *folder*: :func:`build_system` then :func:`run_built`, in one folder. *built* are
    the uids Prepare built, free to move; *protein* is what the document calls the structure,
    which the trajectory names. *restraints* are the chemist's own, by uid, held through the
    dynamics (the minimization before solvation holds every deposited heavy atom already).
    *forcefield* is the run's (``settings``' protein with TIP3P when None). The dynamics run on
    ``settings.platform``, GPU *device*, and save a checkpoint as production goes
    (:func:`resume_run`).

    Raises :class:`~.build.BuildError` or :class:`~.runner.SimulateError` with what stopped
    it. Canceling raises :class:`~chemsuite.core.jobs.Canceled` carrying the :class:`MdRun`
    of what had been written (its ``result`` None before the dynamics began).
    """
    settings = settings or MinimizeSettings()
    solvation = solvation or SolvationSpec()
    water = forcefield or ForceFieldSpec(protein=settings.forcefield().protein, water=WATER)
    if why := protocol.water_problem(water.water):
        raise SpecError(why)
    for_run(restraints, system.uid)  # an atom a restraint names is missing: say so at once
    folder = Path(folder)
    total = protocol.total_ps

    def say(step: str) -> None:
        if progress is not None:
            progress(step, 0.0, total, 0.0, 0.0)

    try:
        made = build_system(worker, s, system, folder, built=built, model=model,
                            settings=settings, solvation=solvation, forcefield=forcefield,
                            progress=say, cancel=cancel)  # fmt: skip
    except Canceled as stopped:
        atoms, charge = stopped.partial if isinstance(stopped.partial, tuple) else (0, 0.0)
        run = MdRun(folder, protocol, solvation, complex_atoms=atoms, net_charge=charge)
        _write(run)
        raise Canceled(run) from None
    return run_built(worker, made, protocol, folder, protein=protein, platform=settings.platform,
                     restraints=restraints, device=device, progress=progress,
                     cancel=cancel)  # fmt: skip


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
    :func:`run_complex` otherwise; canceling raises :class:`~chemsuite.core.jobs.Canceled`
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
    except Canceled as canceled:
        partial = _joined(old, canceled.partial, name)
        made = replace(before, result=partial if partial is not None else old)
        _write(made)
        raise Canceled(made) from None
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
