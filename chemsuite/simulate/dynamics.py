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

"""What a molecular-dynamics run does, and what it gives back.

Four steps, each of which has to be sane before the next means anything — the same reasoning as
the staged minimization in :mod:`.spec`, for the same reason:

1. **Minimize** the solvated system. Water placed by ``addSolvent`` sits on a lattice, with
   contacts a minimization has to take out before any atom is given a velocity.
2. **Heat** from nothing to the set temperature, the deposited heavy atoms restrained, so the
   structure does not come apart while the water finds its way around it.
3. **Equilibrate** at temperature and pressure with those restraints still on, until the box
   has settled to its own density.
4. **Produce**, free, writing a frame every :attr:`MdSpec.frame_ps`. This is the trajectory.

Lengths are in picoseconds, not steps: a chemist thinks in nanoseconds of simulation, and the
step count follows from the timestep. The restraints reuse :class:`~.spec.Stage`, so "hold the
backbone, let the side chains move" means the same thing here as it does in a minimization.

:class:`MdResult` is what the worker reports: a :class:`~.trajectory.Trajectory` for the frames,
and per step the energy and temperature with the drift over its second half, which is what says
whether the run was stable. Nothing in this module imports OpenMM.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Any

from .spec import DIVERGED, HEAVY, KCAL_PER_A2, SpecError, Stage
from .trajectory import Trajectory

#: K, bar: body temperature is 310 K, but 300 K is what published protocols use
TEMPERATURE = 300.0
PRESSURE = 1.0
#: fs. Dynamics constrains every bond to hydrogen and keeps water rigid
#: (``worker._build(dynamics=True)``), which makes 2 fs safe; moving mass onto the hydrogens
#: (:data:`HYDROGEN_MASS`) slows the fastest angle motions enough for 4 fs, which doubles what a
#: run of hours reaches (Hopkins et al., JCTC 2015, 11, 1864). Minimization is the other way
#: round — flexible water, no constraints — since it has no timestep to respect.
TIMESTEP_FS = 4.0
#: amu on each hydrogen, the rest taken from its heavy atom: openfe's default with a 4 fs step
#: (Hopkins et al. used 3.024). Water is left as it is, being rigid.
HYDROGEN_MASS = 3.0
#: fs: the longest step without hydrogen-mass repartitioning
PLAIN_STEP_FS = 2.0
#: what a run does with a transition metal: hold its site by its contacts (MD_PLAN decision 4,
#: interim: the geometry imposed, not simulated, and each result says so), or refuse the run
RESTRAIN, REFUSE = "restrain", "refuse"
METAL_MODES = (RESTRAIN, REFUSE)
#: /ps, the Langevin thermostat's friction
FRICTION = 1.0

#: the steps, in order
MINIMIZE, HEAT, EQUILIBRATE, PRODUCE = "minimize", "heat", "equilibrate", "produce"
STEPS = (MINIMIZE, HEAT, EQUILIBRATE, PRODUCE)
#: what each is called in a report
STEP_TITLES = {
    MINIMIZE: "Minimize",
    HEAT: "Heat",
    EQUILIBRATE: "Equilibrate",
    PRODUCE: "Produce",
}

#: deposited heavy atoms are held at this while the water settles around them (kcal/mol/Å²),
#: then let go for production
EQUILIBRATION_RESTRAINT = 2.0
#: the restraints heating and equilibration run under: the complex held, the solvent free
_HELD = EQUILIBRATION_RESTRAINT * KCAL_PER_A2
SETTLING = Stage("Settling", HEAVY, backbone=_HELD, side_chains=_HELD, ligands=_HELD, ions=_HELD)


@dataclass(frozen=True)
class MdSpec:
    """A run: how long each step lasts, at what temperature and pressure, and what is written.

    *strip* leaves the solvent out of the frames. It is off by default, so a trajectory holds
    the whole box and solvent analysis stays possible without running it again; the frames are
    about ten times the size.
    """

    heat_ps: float = 50.0
    equilibrate_ps: float = 1000.0  # the restraints let go in steps (``worker_md.RELEASE``)
    produce_ps: float = 1000.0
    minimize_iterations: int = 5000
    temperature: float = TEMPERATURE
    pressure: float = PRESSURE
    barostat: bool = True  # NPT; off for NVT
    timestep_fs: float = TIMESTEP_FS
    #: amu each hydrogen is given from its heavy atom, letting the timestep grow (OpenMM's
    #: ``hydrogenMass``); 0 leaves the masses alone and allows at most :data:`PLAIN_STEP_FS`
    hydrogen_mass: float = HYDROGEN_MASS
    friction: float = FRICTION
    frame_ps: float = 10.0  # a frame this often, in production
    report_ps: float = 10.0  # an event this often, every step
    restraints: Stage = field(default=SETTLING)
    seed: int = 0  # 0: a seed of the worker's own, so two runs differ
    strip: bool = False  # frames hold the complex alone, the box left out
    metals: str = RESTRAIN  # one of METAL_MODES

    def __post_init__(self) -> None:
        if min(self.heat_ps, self.equilibrate_ps) < 0 or self.produce_ps <= 0:
            raise SpecError(
                "A run produces for a positive time, after heating that is not negative"
            )
        if self.minimize_iterations < 0:
            raise SpecError("Minimization iterations are not negative")
        if self.timestep_fs <= 0 or self.friction <= 0:
            raise SpecError("The timestep and the friction are positive")
        if self.temperature <= 0:
            raise SpecError("The temperature is above absolute zero")
        if self.barostat and self.pressure <= 0:
            raise SpecError("The pressure is positive")
        if self.hydrogen_mass < 0:
            raise SpecError("Hydrogen mass is not negative")
        if self.timestep_fs > PLAIN_STEP_FS and self.hydrogen_mass < 1.5:
            raise SpecError(
                f"A step over {PLAIN_STEP_FS:g} fs needs heavier hydrogens (1.5 amu or more)"
            )
        if min(self.frame_ps, self.report_ps) <= 0:
            raise SpecError("Frames and reports come at a positive interval")
        if self.frame_ps > self.produce_ps:
            raise SpecError("A run that writes no frame produces nothing to keep")
        if self.metals not in METAL_MODES:
            raise SpecError(f"Metals are held or refused, not {self.metals!r}")

    def steps_of(self, ps: float) -> int:
        """Timesteps in *ps* of simulation, at least one."""
        return max(int(round(ps * 1000.0 / self.timestep_fs)), 1)

    @property
    def frames(self) -> int:
        """How many frames production writes."""
        return int(self.produce_ps // self.frame_ps)

    @property
    def total_ps(self) -> float:
        return self.heat_ps + self.equilibrate_ps + self.produce_ps

    def to_json(self) -> dict[str, Any]:
        return {
            "heat_ps": self.heat_ps,
            "equilibrate_ps": self.equilibrate_ps,
            "produce_ps": self.produce_ps,
            "minimize_iterations": self.minimize_iterations,
            "temperature": self.temperature,
            "pressure": self.pressure,
            "barostat": self.barostat,
            "timestep_fs": self.timestep_fs,
            "hydrogen_mass": self.hydrogen_mass,
            "friction": self.friction,
            "frame_ps": self.frame_ps,
            "report_ps": self.report_ps,
            "restraints": self.restraints.to_json(),
            "seed": self.seed,
            "strip": self.strip,
            "metals": self.metals,
        }

    @classmethod
    def from_json(cls, saved: Any) -> MdSpec:
        """The run *saved* describes. Raises :class:`~.spec.SpecError` when it is not one;
        anything absent takes its default, so a run saved by an older chemsuite opens."""
        if not isinstance(saved, dict):
            raise SpecError("A run is a JSON object")
        d = cls()
        restraints = saved.get("restraints")
        return cls(
            heat_ps=_num(saved, "heat_ps", d.heat_ps),
            equilibrate_ps=_num(saved, "equilibrate_ps", d.equilibrate_ps),
            produce_ps=_num(saved, "produce_ps", d.produce_ps),
            minimize_iterations=_int(saved, "minimize_iterations", d.minimize_iterations),
            temperature=_num(saved, "temperature", d.temperature),
            pressure=_num(saved, "pressure", d.pressure),
            barostat=_flag(saved.get("barostat"), d.barostat),
            timestep_fs=_num(saved, "timestep_fs", d.timestep_fs),
            hydrogen_mass=_num(saved, "hydrogen_mass", d.hydrogen_mass),
            friction=_num(saved, "friction", d.friction),
            frame_ps=_num(saved, "frame_ps", d.frame_ps),
            report_ps=_num(saved, "report_ps", d.report_ps),
            restraints=_stage(restraints) if isinstance(restraints, dict) else d.restraints,
            seed=_int(saved, "seed", d.seed),
            strip=_flag(saved.get("strip"), d.strip),
            metals=saved["metals"] if saved.get("metals") in METAL_MODES else d.metals,
        )

    def shortened(self, produce_ps: float) -> MdSpec:
        """The same run, producing for *produce_ps* — the gate's short run, and a chemist's
        "try 100 ps first"."""
        frame = min(self.frame_ps, produce_ps)
        return replace(self, produce_ps=produce_ps, frame_ps=frame)


def _num(saved: dict, key: str, fallback: float) -> float:
    """*key* as a number, or *fallback* when it is missing or not one."""
    value = saved.get(key)
    return float(value) if _number(value) else fallback


def _int(saved: dict, key: str, fallback: int) -> int:
    value = saved.get(key)
    return int(value) if _whole(value) else fallback


def _number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _whole(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool) and value >= 0


def _flag(value: Any, fallback: bool) -> bool:
    return value if isinstance(value, bool) else fallback


def _stage(saved: dict) -> Stage:
    """A :class:`~.spec.Stage` from its JSON, as :meth:`~.spec.MinimiseSpec.from_json` reads
    one."""
    name, moving = saved.get("name"), saved.get("moving")
    if not isinstance(name, str) or not isinstance(moving, str):
        raise SpecError("Restraints have a name and what moves under them")
    held = {
        key: float(saved[key])
        for key in ("backbone", "side_chains", "ligands", "waters", "ions", "contacts")
        if _number(saved.get(key))
    }
    return Stage(name, moving, **held)


@dataclass(frozen=True)
class Phase:
    """One step of a run, as it went."""

    step: str  # one of STEPS
    ps: float  # simulated
    seconds: float  # spent
    energy: float = 0.0  # kJ/mol, the last value
    temperature: float = 0.0  # K, the mean over the step's second half
    drift: float = 0.0  # kJ/mol over the step's second half: energy drift
    volume: float = 0.0  # nm³, the last value (0 without a box)
    max_force: float = 0.0  # kJ/mol/nm, the largest left on any atom

    @property
    def title(self) -> str:
        return STEP_TITLES.get(self.step, self.step)

    @property
    def ns_per_day(self) -> float:
        """What the run managed, the figure every MD engine is compared by."""
        if self.seconds <= 0 or self.ps <= 0:
            return 0.0
        return (self.ps / 1000.0) * 86400.0 / self.seconds

    def to_json(self) -> dict[str, Any]:
        return {
            "step": self.step, "ps": self.ps, "seconds": self.seconds, "energy": self.energy,
            "temperature": self.temperature, "drift": self.drift, "volume": self.volume,
            "max_force": self.max_force,
        }  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> Phase | None:
        if not isinstance(saved, dict) or not isinstance(saved.get("step"), str):
            return None
        values = {
            key: float(saved[key]) if _number(saved.get(key)) else 0.0
            for key in ("ps", "seconds", "energy", "temperature", "drift", "volume", "max_force")
        }
        return cls(saved["step"], **values)


@dataclass(frozen=True)
class MetalSite:
    """A metal a run held by its contacts rather than simulated (:data:`RESTRAIN`)."""

    label: str  # the metal's residue, "A/ZN 301"
    contacts: int  # how many N, O and S were held to it
    molecules: tuple[str, ...] = ()  # ligands among them, whose own motion the hold shapes

    @property
    def warning(self) -> str:
        text = f"{self.label}: {self.contacts} contacts held by restraints, its geometry imposed"
        if self.molecules:
            held = ", ".join(self.molecules)
            text += f"; {held} held to it, so {'its' if len(self.molecules) == 1 else 'their'} "
            text += "movement is not free"
        return text

    def to_json(self) -> dict[str, Any]:
        return {"label": self.label, "contacts": self.contacts, "molecules": list(self.molecules)}

    @classmethod
    def from_json(cls, saved: Any) -> MetalSite | None:
        if not isinstance(saved, dict) or not isinstance(saved.get("label"), str):
            return None
        contacts = saved.get("contacts")
        molecules = saved.get("molecules")
        return cls(
            saved["label"],
            int(contacts) if _whole(contacts) else 0,
            tuple(str(m) for m in molecules) if isinstance(molecules, list) else (),
        )


def metal_sites(saved: Any) -> tuple[MetalSite, ...]:
    """The held metal sites *saved* lists (a reply's or a saved result's ``metals``)."""
    if not isinstance(saved, list):
        return ()
    return tuple(site for site in (MetalSite.from_json(s) for s in saved) if site is not None)


@dataclass(frozen=True)
class MdResult:
    """A run, done or stopped: its frames, how each step went, and what it was run with."""

    trajectory: Trajectory
    phases: tuple[Phase, ...] = ()
    platform: str = ""
    stopped: bool = False  # asked to stop before production ended
    versions: tuple[tuple[str, str], ...] = ()
    solvated_atoms: int = 0
    metals: tuple[MetalSite, ...] = ()  # the metal sites held rather than simulated

    @property
    def seconds(self) -> float:
        return sum(phase.seconds for phase in self.phases)

    @property
    def produced(self) -> Phase | None:
        """The production step, if it was reached."""
        return next((p for p in self.phases if p.step == PRODUCE), None)

    def temperature_held(self, wanted: float, tolerance: float = 5.0) -> bool:
        """Whether production held *wanted* K to within *tolerance*."""
        produced = self.produced
        return produced is not None and abs(produced.temperature - wanted) <= tolerance

    def warnings(self, wanted: float) -> list[str]:
        """What a chemist should look at before trusting this run."""
        out = []
        if self.stopped:
            out.append("Stopped before the end: the trajectory holds what had been written")
        produced = self.produced
        if produced is None:
            out.append("Production never began")
        elif not self.temperature_held(wanted):
            out.append(f"Production ran at {produced.temperature:.0f} K, not {wanted:.0f} K")
        if self.trajectory.n_frames == 0:
            out.append("No frame was written")
        for phase in self.phases:
            if not math.isfinite(phase.energy) or not math.isfinite(phase.temperature):
                out.append(f"{phase.title} diverged: its energy is not a number")
                break
        last = self.phases[-1] if self.phases else None
        if last is not None and math.isfinite(last.max_force) and last.max_force > DIVERGED:
            out.append(f"A force of {last.max_force:.1e} kJ/mol/nm is left at the end")
        out += [site.warning for site in self.metals]
        return out

    def to_json(self) -> dict[str, Any]:
        return {
            "trajectory": self.trajectory.to_json(),
            "phases": [phase.to_json() for phase in self.phases],
            "platform": self.platform,
            "stopped": self.stopped,
            "versions": [list(pair) for pair in self.versions],
            "solvated_atoms": self.solvated_atoms,
            "metals": [site.to_json() for site in self.metals],
        }

    @classmethod
    def from_json(cls, saved: Any) -> MdResult | None:
        """The result *saved* held, or None when it is not one."""
        if not isinstance(saved, dict):
            return None
        trajectory = Trajectory.from_json(saved.get("trajectory"))
        if trajectory is None:
            return None
        phases = saved.get("phases", [])
        if not isinstance(phases, list):
            return None
        made = [Phase.from_json(phase) for phase in phases]
        versions = saved.get("versions", [])
        pairs = (
            tuple((str(p[0]), str(p[1])) for p in versions
                  if isinstance(p, list) and len(p) == 2)
            if isinstance(versions, list) else ()
        )  # fmt: skip
        atoms = saved.get("solvated_atoms", 0)
        return cls(
            trajectory,
            tuple(p for p in made if p is not None),
            str(saved.get("platform", "")),
            bool(saved.get("stopped", False)),
            pairs,
            int(atoms) if _whole(atoms) else 0,
            metal_sites(saved.get("metals")),
        )
