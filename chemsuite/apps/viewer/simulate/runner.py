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

"""Driving the OpenMM worker (:mod:`.worker`) from the app.

One warm worker per interpreter (:func:`worker_for`), so OpenMM, OpenFF and the force fields
load once per session and a system built for one request is reused by the next. A cancelled
minimisation is asked to stop between iterations and comes back with where it got to.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.core.jobs.lines import LineWorker, WarmWorkers, WorkerError, child_environment
from chemsuite.core.wsl import windows_to_wsl

from . import worker as worker_script
from .config import Interpreter
from .dynamics import MdResult, MdSpec, Phase, metal_sites
from .gbsa import Energy, GbsaResult, GbsaSpec, assemble, nonpolar, split
from .restraints import RunRestraint
from .solvate import Solvated, SolvationSpec
from .spec import VALIDATED_METALS, ForceFieldSpec, MinimiseSpec, SystemSpec
from .trajectory import ADDED, Trajectory, count_frames

#: seconds the worker may stay silent: starting (OpenMM and its plugins load), answering hello
#: (a context is made on every platform, which compiles kernels on a GPU the first time), and
#: computing (a build of a large system, or a stage's context, sends nothing meanwhile)
#: Each is a limit on *silence*, not on how long the work may take: every event line resets it
#: (``LineWorker._await``). So a run of hours needs no larger number — it needs only to keep
#: reporting, which is why ``MdSpec.report_ps`` must stay well inside this and why the silent
#: stretches are the ones that matter: solvation, and a minimization, both of which are a single
#: blocking call into OpenMM.
START_TIMEOUT_S = 180.0
HELLO_TIMEOUT_S = 300.0
WORK_TIMEOUT_S = 1800.0

#: what minimisation reports as it goes: (stage, iteration, energy in kJ/mol)
Progress = Callable[[str, int, float], None]
#: what a run reports as it goes: (step, picoseconds done, energy in kJ/mol, temperature in K)
Running = Callable[[str, float, float, float], None]


class SimulateError(WorkerError):
    """The OpenMM worker could not be started, died, or could not do what was asked."""


@dataclass(frozen=True)
class Platform:
    name: str
    works: bool
    detail: str  # the device, or why a context could not be made
    devices: tuple[str, ...] = ()  # each GPU it can run on, by its index (none for the CPU)


@dataclass(frozen=True)
class Checkpointing:
    """Where a run's production saves its state as it goes: the OpenMM State (XML) and how far
    it had got (JSON: frames, step, time_ps)."""

    state: Path
    info: Path


@dataclass(frozen=True)
class Resumed:
    """Where a run goes on from: the frames written and the step reached at its checkpoint."""

    frames: int
    step: int


@dataclass(frozen=True)
class Hello:
    python: str
    versions: dict[str, str]
    platforms: tuple[Platform, ...]

    @property
    def missing(self) -> list[str]:
        """The packages a minimisation needs that the environment lacks."""
        need = ("openmmforcefields", "openff-toolkit", "openff-nagl", "openff-nagl-models", "rdkit")
        return [name for name in need if not self.versions.get(name)]


@dataclass(frozen=True)
class StageRun:
    name: str
    energy_before: float  # kJ/mol, restraints left out
    energy_after: float
    iterations: int
    seconds: float


@dataclass(frozen=True)
class Minimised:
    xyz: np.ndarray  # (n, 3) Å, in the spec's atom order
    stages: tuple[StageRun, ...]
    energy_before: float
    energy_after: float
    max_force: float  # kJ/mol/nm
    max_force_atom: int  # an index into the spec's atoms
    platform: str
    stopped: bool  # asked to stop before the last stage ended
    rmsd: float = 0.0  # Å, the held heavy atoms from where they started


class Simulator(LineWorker):
    """One OpenMM worker process."""

    error = SimulateError

    def __init__(self, where: Interpreter) -> None:
        self.where = where
        super().__init__(
            worker_script.command(where.python, where.wsl, where.launcher),
            name="The OpenMM worker",
            env=None if where.wsl else child_environment(where.python),
            start_timeout=START_TIMEOUT_S,
            preamble=worker_script.preamble(),
        )

    def hello(self, cancel: CancelToken | None = None) -> Hello:
        """The versions and the platforms that work. Builds nothing."""
        reply = self._ok(self.request("hello", timeout=HELLO_TIMEOUT_S, cancel=cancel))
        platforms = tuple(_platform_of(p) for p in reply["platforms"])
        versions = {str(k): str(v) for k, v in reply["versions"].items()}
        found = Hello(str(reply["python"]), versions, platforms)
        _SEEN[self.where] = found
        return found

    def charges(
        self, system: SystemSpec, forcefield: ForceFieldSpec, cancel: CancelToken | None = None
    ) -> SystemSpec:
        """*system* with every small molecule given its partial charges (those it has kept)."""
        if system.charged:
            return system
        body = {"system": system.to_json(), "small_molecule": forcefield.small_molecule}
        reply = self._ok(self.request("charges", body, timeout=WORK_TIMEOUT_S, cancel=cancel))
        for found in reply["charges"]:
            system = system.with_charges(
                int(found["residue"]), tuple(float(q) for q in found["charges"]),
                str(found["model"]),
            )  # fmt: skip
        return system

    def build(
        self, system: SystemSpec, forcefield: ForceFieldSpec, cancel: CancelToken | None = None
    ) -> int:
        """Build the OpenMM system (kept by the worker); its number of particles. Raises
        :class:`~.build.BuildError` with what the force field could not cover."""
        body = {"system": system.to_json(), "forcefield": forcefield.to_json()}
        reply = self._ok(self.request("build", body, timeout=WORK_TIMEOUT_S, cancel=cancel))
        return int(reply["particles"])

    def gbsa(
        self,
        system: SystemSpec,
        forcefield: ForceFieldSpec,
        xyz: np.ndarray,
        ligand: int,
        protocol: GbsaSpec | None = None,
        *,
        platform: str = "",
        device: int = -1,
        cancel: CancelToken | None = None,
    ) -> GbsaResult:
        """The MM/GBSA binding energy of residue *ligand* in *system* at *xyz* (Å, the spec's
        order), in kcal/mol (``docs/GBSA_PLAN.md``).

        The complex is split here (:func:`.gbsa.split`), so all three parts carry one set of
        parameters and every small molecule keeps the charges the ``charges`` op computed. The
        worker returns the MM and GB terms; the nonpolar one is measured here, from chemsuite's
        own surface (:func:`.gbsa.nonpolar`), because the worker's interpreter has no numba.

        **The number is not a ΔG**: no entropy term is in it. :data:`.gbsa.LABEL` is what the
        app shows it as.
        """
        protocol = protocol or GbsaSpec()
        xyz = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
        if len(xyz) != system.n_atoms:
            raise SimulateError(f"{len(xyz)} positions for {system.n_atoms} atoms")
        parts = split(system, ligand)
        body = {
            "parts": {
                which: {
                    "system": part.spec.to_json(),
                    "positions": xyz[list(part.atoms)].reshape(-1).tolist(),
                }
                for which, part in zip(("complex", "receptor", "ligand"), parts, strict=True)
            },
            "forcefield": forcefield.to_json(),
            "platform": platform,
            "device": int(device),
        }
        reply = self._ok(self.request("gbsa", body, timeout=WORK_TIMEOUT_S, cancel=cancel))
        mm = tuple(Energy.from_json(reply[which]) for which in ("complex", "receptor", "ligand"))
        surface = nonpolar(xyz, parts, protocol.surface_tension)
        return assemble(mm, surface, parts[2].spec)

    def minimise(
        self,
        system: SystemSpec,
        forcefield: ForceFieldSpec,
        xyz: np.ndarray,
        protocol: MinimiseSpec | None = None,
        *,
        platform: str = "",
        free: Sequence[int] = (),
        contacts: Sequence[tuple[int, int]] = (),
        kept_out: Sequence[tuple[int, int]] = (),
        progress: Progress | None = None,
        cancel: CancelToken | None = None,
    ) -> Minimised:
        """Minimise *system* from *xyz* (Å, the spec's order), stage by stage, every heavy atom
        held to where it started but the *free* ones (indices: the atoms Prepare built), and
        each metal's *contacts* (index pairs) held at their starting distance and the pairs in
        *kept_out* no closer than they start. Cancelling stops it between iterations:
        :class:`Cancelled` carries what it got to (or None)."""
        body = {
            "system": system.to_json(),
            "forcefield": forcefield.to_json(),
            "positions": np.asarray(xyz, dtype=np.float64).reshape(-1).tolist(),
            "protocol": (protocol or MinimiseSpec()).to_json(),
            "platform": platform,
            "free": sorted(int(i) for i in free),
            "contacts": sorted([int(i), int(j)] for i, j in contacts),
            "kept_out": sorted([int(i), int(j)] for i, j in kept_out),
        }

        def event(found: dict) -> None:
            if progress is not None:
                progress(str(found["stage"]), int(found["iteration"]), float(found["energy"]))

        try:
            reply = self.request("minimise", body, timeout=WORK_TIMEOUT_S, cancel=cancel,
                                 events=event, stoppable=True)  # fmt: skip
        except Cancelled as stopped:
            partial = stopped.partial
            raise Cancelled(
                _minimised(partial) if isinstance(partial, dict) and partial.get("ok") else None
            ) from None
        return _minimised(self._ok(reply))

    def solvate(
        self,
        system: SystemSpec,
        forcefield: ForceFieldSpec,
        xyz: np.ndarray,
        solvation: SolvationSpec | None = None,
        cancel: CancelToken | None = None,
        vectors: np.ndarray | None = None,
    ) -> tuple[SystemSpec, np.ndarray, Solvated]:
        """*system* put in a box of water with counter-ions: the solvated spec, its positions
        (Å, in the new spec's order) and what was added. *vectors* (3, 3, Å) are the box's
        (:func:`~.periodic.box_for`); without them the worker sizes it as *solvation* says.

        The original atoms keep their order and come first, so their uids still name them and
        everything after is an atom the run added (:data:`~.trajectory.ADDED`).
        """
        body = {
            "system": system.to_json(),
            "forcefield": forcefield.to_json(),
            "solvation": (solvation or SolvationSpec()).to_json(),
            "positions": np.asarray(xyz, dtype=np.float64).reshape(-1).tolist(),
        }
        if vectors is not None:
            body["vectors"] = np.asarray(vectors, dtype=np.float64).reshape(9).tolist()
        reply = self._ok(self.request("solvate", body, timeout=WORK_TIMEOUT_S, cancel=cancel))
        solvated = SystemSpec.from_json(reply["system"])
        positions = np.asarray(reply["positions"], dtype=np.float64).reshape(-1, 3)
        if len(positions) != solvated.n_atoms:
            raise SimulateError(
                f"The worker solvated {solvated.n_atoms} atoms but sent {len(positions)} positions."
            )
        return solvated, positions, Solvated.from_json(reply["added"])

    def md(
        self,
        system: SystemSpec,
        forcefield: ForceFieldSpec,
        xyz: np.ndarray,
        protocol: MdSpec,
        trajectory: Path | str,
        *,
        platform: str = "",
        free: Sequence[int] = (),
        complex_atoms: int = 0,
        metal_contacts: Sequence[tuple[int, int]] = (),
        restraints: Sequence[RunRestraint] = (),
        device: int = -1,
        checkpoint: Checkpointing | None = None,
        resume: Resumed | None = None,
        progress: Running | None = None,
        cancel: CancelToken | None = None,
    ) -> MdResult:
        """Run *system* from *xyz* (Å), writing frames to *trajectory*.

        *free* are atoms left out of the equilibration restraints (those Prepare built), and
        *complex_atoms* how many atoms the system had before solvation, which is what
        ``protocol.strip`` keeps. *metal_contacts* are the (metal, atom) pairs that hold each
        transition metal (:func:`.minimise.metal_contacts` with
        :data:`.spec.TRANSITION_METALS`, on the complex: its atoms keep their indices when
        solvated). *restraints* are the chemist's own (:func:`.restraints.for_run`), on for
        the whole run. *device* is the GPU's index on *platform* (-1 the platform's choice).
        *checkpoint* names the files production saves its state to as it goes; *resume* goes
        on from those, skipping straight to production with *xyz* still the positions the
        dynamics first began from (the restraints' references). Cancelling stops the run at
        its next report:
        :class:`~chemsuite.core.jobs.Cancelled` carries the :class:`~.dynamics.MdResult` of
        what had been written.
        """
        protocol_json = protocol.to_json()
        protocol_json["complex_atoms"] = int(complex_atoms)
        protocol_json["validated_metals"] = sorted(VALIDATED_METALS.get(protocol.metal_model, ()))
        body = {
            "system": system.to_json(),
            "forcefield": forcefield.to_json(),
            "positions": np.asarray(xyz, dtype=np.float64).reshape(-1).tolist(),
            "protocol": protocol_json,
            "platform": platform,
            "free": sorted(int(i) for i in free),
            "metal_contacts": [[int(i), int(j)] for i, j in metal_contacts],
            "user_restraints": [r.to_json() for r in restraints],
            "device": int(device),
            # the worker writes the file: in WSL, through the Windows drive it is mounted on
            "trajectory": self._path(trajectory),
        }
        if checkpoint is not None:
            body["checkpoint"] = {"state": self._path(checkpoint.state),
                                  "info": self._path(checkpoint.info)}  # fmt: skip
        if resume is not None:
            body["resume"] = {"frames": int(resume.frames), "step": int(resume.step)}

        def event(found: dict) -> None:
            if progress is not None:
                progress(
                    str(found["stage"]), float(found["time_ps"]), float(found["energy"]),
                    float(found["temperature"]),
                )  # fmt: skip

        made = _trajectory_of(system, trajectory, protocol, complex_atoms)
        try:
            reply = self.request("md", body, timeout=WORK_TIMEOUT_S, cancel=cancel,
                                 events=event, stoppable=True)  # fmt: skip
        except Cancelled as stopped:
            partial = stopped.partial
            whole = isinstance(partial, dict) and partial.get("ok")
            raise Cancelled(_md_result(partial, made) if whole else None) from None
        return _md_result(self._ok(reply), made)

    def _path(self, path: Path | str) -> str:
        """*path* as the worker reaches it: in WSL, through the drive it is mounted on."""
        return windows_to_wsl(path) if self.where.wsl else str(path)

    def _ok(self, reply: dict) -> dict:
        if reply.get("ok"):
            return reply
        problems = reply.get("problems")
        if isinstance(problems, list) and problems:
            from .build import BuildError, Problem  # (the protein chemistry: not at start-up)

            raise BuildError([Problem(str(p["label"]), str(p["text"])) for p in problems])
        raise SimulateError(str(reply.get("error") or "The OpenMM worker gave no reason."))


def _minimised(reply: dict) -> Minimised:
    stages = tuple(
        StageRun(str(s["name"]), float(s["energy_before"]), float(s["energy_after"]),
                 int(s["iterations"]), float(s["seconds"]))
        for s in reply["stages"]
    )  # fmt: skip
    return Minimised(
        xyz=np.asarray(reply["positions"], dtype=np.float64).reshape(-1, 3),
        stages=stages,
        energy_before=float(reply["energy_before"]),
        energy_after=float(reply["energy_after"]),
        max_force=float(reply["max_force"]),
        max_force_atom=int(reply["max_force_atom"]),
        platform=str(reply["platform"]),
        stopped=bool(reply["stopped"]),
        rmsd=float(reply.get("rmsd", 0.0)),
    )


def _trajectory_of(
    system: SystemSpec, path: Path | str, protocol: MdSpec, complex_atoms: int
) -> Trajectory:
    """The trajectory a run is about to write: its atoms, and the uid of each. Stripped frames
    hold the atoms the system had before solvation, so their uids are the spec's own; a whole
    box holds those and then the added solvent, which has none."""
    kept = complex_atoms if protocol.strip and complex_atoms else system.n_atoms
    uid = (
        tuple(system.uid[:kept])
        if kept <= len(system.uid)
        else (tuple(system.uid) + (ADDED,) * (kept - len(system.uid)))
    )
    return Trajectory(
        path=Path(path),
        n_atoms=kept,
        interval_ps=protocol.frame_ps,
        uid=uid,
        stripped=bool(protocol.strip and complex_atoms),
    )


def _md_result(reply: dict, made: Trajectory) -> MdResult:
    """The worker's reply as a result, the trajectory's frames counted from the file it
    actually wrote rather than from what the run meant to write."""
    from dataclasses import replace as _replace

    phases = tuple(
        phase for phase in (Phase.from_json(p) for p in reply.get("phases", []))
        if phase is not None
    )  # fmt: skip
    frames = 0
    if Path(made.path).is_file():
        frames = count_frames(made.path)
    saved = reply.get("versions", [])
    versions = tuple(
        (str(pair[0]), str(pair[1])) for pair in saved
        if isinstance(pair, (list, tuple)) and len(pair) == 2
    ) if isinstance(saved, list) else ()  # fmt: skip
    return MdResult(
        trajectory=_replace(made, n_frames=frames),
        phases=phases,
        platform=str(reply.get("platform", "")),
        device=str(reply.get("device", "")),
        stopped=bool(reply.get("stopped", False)),
        versions=versions,
        solvated_atoms=int(reply.get("solvated_atoms", 0) or 0),
        metals=metal_sites(reply.get("metals")),
    )


# -- the warm workers ---------------------------------------------------------------------------
_WORKERS: WarmWorkers[Simulator] = WarmWorkers(Simulator)
#: what each interpreter's worker last said it has (Settings' Test, or a run), this session
_SEEN: dict[Interpreter, Hello] = {}


def _platform_of(saved: Any) -> Platform:
    """A platform as the worker lists it, ``[name, works, detail, devices]`` (an older worker
    sends no devices)."""
    devices = saved[3] if len(saved) > 3 and isinstance(saved[3], list) else []
    return Platform(str(saved[0]), bool(saved[1]), str(saved[2]),
                    tuple(str(d) for d in devices))  # fmt: skip


def devices_seen(where: Interpreter) -> dict[str, tuple[str, ...]]:
    """Each platform a worker in *where* has said works, with its GPUs (empty until a worker
    there has said hello this session)."""
    found = _SEEN.get(where)
    return {p.name: p.devices for p in found.platforms if p.works} if found is not None else {}


def platforms_seen(where: Interpreter) -> tuple[str, ...]:
    """The platforms a worker in *where* has said work, without starting one (empty until a
    worker there has said hello this session)."""
    found = _SEEN.get(where)
    return tuple(p.name for p in found.platforms if p.works) if found is not None else ()


def worker_for(where: Interpreter) -> Simulator:
    """The warm worker for this interpreter, started on first use."""
    return _WORKERS.get(where)


def dedicated(where: Interpreter) -> Simulator:
    """A worker of its own, not the warm one: for a run of hours, which would otherwise hold
    the warm worker (and every minimization waiting on it) until it ends. The caller closes it."""
    return Simulator(where)


def close_workers() -> None:
    """Stop every warm worker (the app closing, or the paths changing in Settings)."""
    _WORKERS.close_all()


def probe(where: Interpreter) -> tuple[bool, str]:
    """``(ok, message)`` for the Settings ▸ External **Test** button: a throwaway worker
    reports the versions and the platforms that work."""
    from chemsuite.core.jobs.lines import is_app_python

    if not where.python:
        return False, "Set the interpreter of the OpenMM environment."
    if not where.wsl and is_app_python(where.python):
        return False, "That is chemsuite's own interpreter; OpenMM needs its own."
    worker = Simulator(where)
    try:
        found = worker.hello()
    except SimulateError as err:
        return False, str(err).splitlines()[0]
    finally:
        worker.close()
    if found.missing:
        return False, f"The environment lacks {', '.join(found.missing)}."
    working = [p.name + (f" ({p.detail})" if p.detail else "") for p in found.platforms if p.works]
    return True, (
        f"OpenMM {found.versions['openmm']}, openmmforcefields "
        f"{found.versions['openmmforcefields']}, OpenFF {found.versions['openff-toolkit']} "
        f"on Python {found.python}: {', '.join(working) or 'no working platform'}."
    )
