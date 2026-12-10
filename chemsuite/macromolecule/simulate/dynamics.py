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

from .nonbonded import NonbondedSpec
from .spec import DIVERGED, HEAVY, KCAL_PER_A2, TIP3P, SpecError, Stage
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
#: what a run does with a transition metal: hold every site by its contacts (MD_PLAN decision
#: 4: the geometry imposed, not simulated, and each result says so), refuse the run, or model
#: each site whose element is validated for :attr:`MdSpec.metal_model` and hold the rest (D6)
RESTRAIN, REFUSE, MODEL = "restrain", "refuse", "model"
METAL_MODES = (RESTRAIN, REFUSE, MODEL)
#: the metal models: the force field's own 12-6 ion with nothing added, which is measured as the
#: baseline and validated for no element, Li and Merz's 12-6-4 ion, and Macchiagodena et al.'s
#: polarized zinc-binding residues (Zn²⁺ with four Cys, His, Asp or Glu: ``worker_metals``).
#: The titles are ASCII: they reach a Windows console in the review's lines.
PLAIN, C1264, POLARIZED = "plain", "1264", "polarized"
METAL_MODELS = (PLAIN, C1264, POLARIZED)
MODEL_TITLES = {
    PLAIN: "the force field's 12-6 ion",
    C1264: "the Li-Merz 12-6-4 ion",
    POLARIZED: "Macchiagodena's polarized zinc residues",
}
#: /ps, the Langevin thermostat's friction
FRICTION = 1.0
#: K: heating starts here and ramps to the set temperature, rather than starting at it
HEAT_FROM = 50.0
#: steps between the Monte Carlo barostat's attempts to change the box (OpenMM's default)
BAROSTAT_EVERY = 25
#: how equilibration lets the complex go: (share of its time, everything else, backbone), each
#: a scale on the restraint constant. Everything held while the box's density settles, then
#: the side chains, ligand, waters and ions free around a held backbone, then the backbone held
#: lightly, then production with nothing held. Releasing in steps is the accepted practice
#: (Desmond's relaxation, CHARMM-GUI's equilibration): letting everything go at once is where
#: a marginal pose takes its first kick.
RELEASE: tuple[tuple[float, float, float], ...] = (
    (0.4, 1.0, 1.0), (0.3, 0.0, 1.0), (0.3, 0.0, 0.25),
)  # fmt: skip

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
    equilibrate_ps: float = 1000.0  # the restraints let go in steps (``release``)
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
    metal_model: str = C1264  # one of METAL_MODELS, for the sites MODEL simulates
    #: model every site, validated or not and a ligand on it or not: the review's measurement
    #: of a model (D6), never what a chemist's run does
    model_every_metal: bool = False
    heat_from: float = HEAT_FROM  # K, where heating starts
    barostat_every: int = BAROSTAT_EVERY  # steps between the barostat's moves
    #: equilibration's release of the restraints: (share of its time, others' scale, backbone's)
    release: tuple[tuple[float, float, float], ...] = RELEASE
    nonbonded: NonbondedSpec = field(default_factory=NonbondedSpec)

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
            raise SpecError(f"Metals are held, modeled or refused, not {self.metals!r}")
        if self.metal_model not in METAL_MODELS:
            raise SpecError(f"There is no metal model {self.metal_model!r}")
        if self.model_every_metal and self.metals != MODEL:
            raise SpecError("Every metal is modeled only in a run that models metals")
        self._check_conditions()

    def _check_conditions(self) -> None:
        """The heating, barostat, release and constraints: raise :class:`~.spec.SpecError`
        when they do not make a run."""
        if not 0 < self.heat_from <= self.temperature:
            raise SpecError("Heating starts above absolute zero and at most at the temperature")
        if self.barostat_every < 1:
            raise SpecError("The barostat moves every step or less often")
        _check_release(self.release)
        if self.timestep_fs > PLAIN_STEP_FS and not self.nonbonded.constrains_hydrogens:
            raise SpecError(f"A step over {PLAIN_STEP_FS:g} fs needs bonds to hydrogen constrained")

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
            "metal_model": self.metal_model,
            "model_every_metal": self.model_every_metal,
            "heat_from": self.heat_from,
            "barostat_every": self.barostat_every,
            "release": [list(segment) for segment in self.release],
            "nonbonded": self.nonbonded.to_json(),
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
            metal_model=(
                saved["metal_model"] if saved.get("metal_model") in METAL_MODELS else d.metal_model
            ),
            model_every_metal=_flag(saved.get("model_every_metal"), d.model_every_metal),
            heat_from=_num(saved, "heat_from", d.heat_from),
            barostat_every=_int(saved, "barostat_every", d.barostat_every),
            release=_release(saved.get("release"), d.release),
            nonbonded=NonbondedSpec.from_json(saved.get("nonbonded")),
        )

    def water_problem(self, water: str) -> str:
        """Why this run cannot go in *water*, or ``""``: the 12-6-4 ion is fitted to TIP3P."""
        if self.metals == MODEL and self.metal_model == C1264 and water != TIP3P:
            return "The 12-6-4 metal model is fitted to TIP3P water"
        return ""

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


def _check_release(release: tuple[tuple[float, float, float], ...]) -> None:
    """Raise :class:`~.spec.SpecError` unless *release* is segments of positive share that add
    up to the whole of equilibration, each scale between 0 and 1."""
    if not release or any(len(segment) != 3 for segment in release):
        raise SpecError("Equilibration releases the restraints in one or more segments")
    if any(share <= 0 for share, _held, _backbone in release):
        raise SpecError("Each segment of the release lasts a positive share of equilibration")
    if abs(sum(share for share, _held, _backbone in release) - 1.0) > 1e-6:
        raise SpecError("The release's segments add up to the whole of equilibration")
    if any(not 0 <= scale <= 1 for segment in release for scale in segment[1:]):
        raise SpecError("A segment scales the restraints by 0 to 1")


def _release(saved: Any, fallback: tuple[tuple[float, float, float], ...]):
    """A release schedule from its JSON (a list of [share, held, backbone]), or *fallback*."""
    if not isinstance(saved, list) or not saved:
        return fallback
    if not all(isinstance(s, list) and len(s) == 3 and all(map(_number, s)) for s in saved):
        return fallback
    return tuple((float(s[0]), float(s[1]), float(s[2])) for s in saved)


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
class MetalWatch:
    """A metal's first shell over a run, sampled at every report with the solvent included:
    the step of each sample, how many N, O and S were within 2.9 Å, the nearest of them that was
    not a contact at the start (Å), and each starting contact's length (Å), with those lengths
    at the start (*r0*)."""

    stages: tuple[str, ...] = ()
    cn: tuple[int, ...] = ()
    nearest_other: tuple[float, ...] = ()
    contact_d: tuple[tuple[float, ...], ...] = ()
    r0: tuple[float, ...] = ()

    def to_json(self) -> dict[str, Any]:
        return {
            "stages": list(self.stages),
            "cn": list(self.cn),
            "nearest_other": list(self.nearest_other),
            "contact_d": [list(row) for row in self.contact_d],
            "r0": list(self.r0),
        }

    @classmethod
    def from_json(cls, saved: Any) -> MetalWatch | None:
        if not isinstance(saved, dict):
            return None

        def listed(key: str) -> list:
            value = saved.get(key)
            return value if isinstance(value, list) else []

        return cls(
            tuple(str(s) for s in listed("stages")),
            tuple(int(n) for n in listed("cn") if _whole(n)),
            tuple(float(d) for d in listed("nearest_other") if _number(d)),
            tuple(
                tuple(float(d) for d in row if _number(d))
                for row in listed("contact_d")
                if isinstance(row, list)
            ),
            tuple(float(d) for d in listed("r0") if _number(d)),
        )


@dataclass(frozen=True)
class MetalSite:
    """A transition metal in a run: held by its contacts (:data:`RESTRAIN`) or simulated with
    a model (:data:`MODEL`), and its first shell watched over the run."""

    label: str  # the metal's residue, "A/ZN 301"
    contacts: int  # how many N, O and S it had at the start (held to it, when restrained)
    molecules: tuple[str, ...] = ()  # ligands among them
    treatment: str = RESTRAIN
    model: str = ""  # the metal model, when modeled (one of METAL_MODELS)
    watch: MetalWatch | None = None

    @property
    def warning(self) -> str:
        if self.treatment == MODEL:
            title = MODEL_TITLES.get(self.model, self.model)
            return f"{self.label}: simulated with {title}, not held by restraints"
        text = f"{self.label}: {self.contacts} contacts held by restraints, its geometry imposed"
        if self.molecules:
            held = ", ".join(self.molecules)
            text += f"; {held} held to it, so {'its' if len(self.molecules) == 1 else 'their'} "
            text += "movement is not free"
        return text

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "label": self.label,
            "contacts": self.contacts,
            "molecules": list(self.molecules),
            "treatment": self.treatment,
        }
        if self.model:
            out["model"] = self.model
        if self.watch is not None:
            out["watch"] = self.watch.to_json()
        return out

    @classmethod
    def from_json(cls, saved: Any) -> MetalSite | None:
        if not isinstance(saved, dict) or not isinstance(saved.get("label"), str):
            return None
        contacts = saved.get("contacts")
        molecules = saved.get("molecules")
        treatment = saved.get("treatment")
        model = saved.get("model")
        return cls(
            saved["label"],
            int(contacts) if _whole(contacts) else 0,
            tuple(str(m) for m in molecules) if isinstance(molecules, list) else (),
            treatment if treatment in (RESTRAIN, MODEL) else RESTRAIN,
            model if isinstance(model, str) else "",
            MetalWatch.from_json(saved.get("watch")),
        )


def metal_sites(saved: Any) -> tuple[MetalSite, ...]:
    """The metal sites *saved* lists (a reply's or a saved result's ``metals``)."""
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
    metals: tuple[MetalSite, ...] = ()  # each transition metal, held or modeled
    device: str = ""  # the GPU it ran on ("" the CPU, or a worker that did not say)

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
            **({"device": self.device} if self.device else {}),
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
            str(saved.get("device", "")),
        )
