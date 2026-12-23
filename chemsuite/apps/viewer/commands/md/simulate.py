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

"""Simulation ▸ Simulate…: molecular dynamics of a prepared protein, and the Simulations pane.

A run is minimized, solvated and simulated by
:func:`chemsuite.apps.viewer.simulate.pipeline.run_complex` in a worker of its own
(``runner.dedicated``), on the jobs' long lane, so a run of hours holds up neither the queue nor
the warm worker that Minimize and Prepare use. Its record is kept with the document from the moment
it starts (``MacromoleculeWorkspace.md_runs``), its files in the cache folder (MD_PLAN, decision
2); the pane shows how it stands while it goes and how it ended.

Production saves a checkpoint as it goes (D5), so a run stopped, failed or cut off by chemsuite
closing can be resumed (:func:`resume_run`), and a finished one extended, the new frames joining
the same trajectory. A run goes on the platform and GPU chosen for it (:func:`platform_choices`).
"""

from __future__ import annotations

import time
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path

from chemsuite.apps.viewer.simulate import build, config, pipeline, runner
from chemsuite.apps.viewer.simulate.dynamics import (
    BAROSTAT_EVERY,
    EQUILIBRATE,
    EQUILIBRATION_RESTRAINT,
    FRICTION,
    HEAT,
    HEAT_FROM,
    HYDROGEN_MASS,
    PLAIN_STEP_FS,
    PRESSURE,
    PRODUCE,
    RELEASE,
    SETTLING,
    MdSpec,
)
from chemsuite.apps.viewer.simulate.nonbonded import NonbondedSpec
from chemsuite.apps.viewer.simulate.pipeline import MdRun
from chemsuite.apps.viewer.simulate.restraints import records
from chemsuite.apps.viewer.simulate.spec import KCAL_PER_A2, MinimizeSettings, SpecError
from chemsuite.apps.viewer.structure import parts, store
from chemsuite.apps.viewer.workspace.md_runs import DONE, FAILED, RUNNING, STOPPED, MdRunRecord
from chemsuite.core.jobs import CancelToken
from chemsuite.ui.shell.jobs import LONG, Job
from chemsuite.ui.shell.settings_hub import settings_hub

from ..context import ViewerContext
from ..structures import KIND, ccd
from ..window import macromolecule_workspace, say
from . import minimize, played, restraints
from .system import BuildSettings

#: the jobs running in this session, by run key, so a pane opened later can still stop them
_JOBS: dict[str, Job] = {}
#: how each of those stands now (:class:`~chemsuite.apps.viewer.ui.md_runs.Live`)
_LIVE: dict[str, object] = {}
#: the steps of the dynamics, whose rate is the run's speed
DYNAMICS = (HEAT, EQUILIBRATE, PRODUCE)
#: ps between reports at most: the pane's live status, and the worker's sign of life
REPORT_PS = 10.0


#: the ensembles offered: constant pressure (a barostat) or constant volume
NPT, NVT = "npt", "nvt"


@dataclass(frozen=True)
class SimulateSettings:
    """What the chemist chooses for a run; the defaults are the protocol the gate measured
    (``MdSpec``'s): 50 ps of heating from 50 K, the restraints let go over equilibration, NPT at
    1 bar. The box, its water and ions are the system's (Build System…). Restraints are in
    kcal/mol/Å², as the chemist reads them; ``MdSpec`` holds kJ/mol/nm²."""

    produce_ns: float = 10.0
    temperature: float = 300.0
    equilibrate_ps: float = 1000.0
    timestep_fs: float = 4.0  # above PLAIN_STEP_FS, the hydrogens are made heavier
    frame_ps: float = 10.0
    keep_water: bool = True  # frames hold the whole box
    seed: int = 0  # 0: a seed of the worker's own
    platform: str = ""  # "" the fastest that works
    device: int = -1  # the GPU's index on the platform; -1 the platform's own choice
    ensemble: str = NPT
    pressure: float = PRESSURE  # bar
    heat_ps: float = 50.0
    heat_from: float = HEAT_FROM  # K
    #: equilibration's restraints on the backbone, side chains, ligands and ions (kcal/mol/Å²)
    held: tuple[float, float, float, float] = (EQUILIBRATION_RESTRAINT,) * 4
    release: tuple[tuple[float, float, float], ...] = RELEASE
    friction: float = FRICTION  # 1/ps
    barostat_every: int = BAROSTAT_EVERY
    minimize_iterations: int = 5000  # in the box, before heating
    nonbonded: NonbondedSpec = NonbondedSpec()

    def protocol(self) -> MdSpec:
        """Raises :class:`~chemsuite.apps.viewer.simulate.spec.SpecError` for settings that
        make no run."""
        heavy = self.timestep_fs > PLAIN_STEP_FS
        backbone, side_chains, ligands, ions = (k * KCAL_PER_A2 for k in self.held)
        stage = replace(SETTLING, backbone=backbone, side_chains=side_chains, ligands=ligands,
                        ions=ions)  # fmt: skip
        return MdSpec(
            heat_ps=self.heat_ps,
            equilibrate_ps=self.equilibrate_ps,
            produce_ps=self.produce_ns * 1000.0,
            minimize_iterations=self.minimize_iterations,
            temperature=self.temperature,
            pressure=self.pressure,
            barostat=self.ensemble == NPT,
            timestep_fs=self.timestep_fs,
            hydrogen_mass=HYDROGEN_MASS if heavy else 0.0,
            friction=self.friction,
            frame_ps=self.frame_ps,
            report_ps=min(self.frame_ps, REPORT_PS),
            restraints=stage,
            seed=self.seed,
            strip=not self.keep_water,
            heat_from=self.heat_from,
            barostat_every=self.barostat_every,
            release=self.release,
            nonbonded=self.nonbonded,
        )

    def problem(self) -> str:
        """Why these settings make no run, or ``""``."""
        try:
            self.protocol()
        except SpecError as err:
            return str(err)
        return ""


_last = SimulateSettings()  # remembered for the session


def last_settings() -> SimulateSettings:
    return _last


def remember(settings: SimulateSettings) -> None:
    global _last
    _last = settings


def platform_choices() -> list[tuple[str, str, int]]:
    """What a run can go on: (label, platform, device), Auto first, then each platform OpenMM
    has said works this session, a GPU platform with several devices once per device."""
    out = [("Auto", "", -1)]
    where = config.interpreter(settings_hub().settings)
    for name, devices in (runner.devices_seen(where) if where is not None else {}).items():
        if len(devices) > 1:
            out += [(f"{name} · {i}: {device}", name, i) for i, device in enumerate(devices)]
        else:
            out.append((name, name, -1))
    return out


def _platform_spec(platform: str, device: int) -> dict:
    return {"name": platform, "device": device} if platform else {}


def problem(ctx: ViewerContext, protein: str, settings: SimulateSettings) -> str:
    """Why Simulation ▸ Simulate… cannot run on *protein*, or ``""``."""
    if why := minimize.ready():
        return why
    asset = ctx.store.assets.get(protein)
    if asset is None or asset.kind != KIND:
        return "There is no such protein"
    record = macromolecule_workspace(ctx).prepared(protein)
    if record is None:
        return f"Prepare {protein} first"
    s = store.as_structure(asset.payload)
    if not record.matches(s):
        return f"{protein} was edited after it was prepared: prepare it again"
    if why := parts.left_out_problem(asset.meta, s, protein):
        return why
    if why := restraints.problem(ctx, protein, parts.included(s, parts.excluded(asset.meta, s))):
        return why
    return settings.problem()


# -- the run -------------------------------------------------------------------------------------
def new_key(protein: str) -> str:
    """A key for a run of *protein*, unique in the document and usable as a folder name."""
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S-%f")
    safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in protein)
    return f"{stamp}-{safe}"


def record_run(run: MdRun) -> dict:
    """*run* as the document keeps it: the trajectory's per-atom uids stay in the folder's
    ``run.json``, where the player reads them."""
    saved = run.to_json()
    result = saved.get("result")
    if isinstance(result, dict) and isinstance(result.get("trajectory"), dict):
        result["trajectory"] = {k: v for k, v in result["trajectory"].items() if k != "uid"}
    return saved


def _now() -> str:
    return datetime.now().isoformat(timespec="seconds")


def simulate_protein(ctx: ViewerContext, protein: str, settings: SimulateSettings) -> Job | None:
    """Simulate *protein* (prepared) in the background, its record kept with the document and
    shown in the Simulations pane. Returns the job, or None when it cannot run."""
    from chemsuite.apps.viewer.ui.md_runs import Live

    if problem(ctx, protein, settings):
        return None
    remember(settings)
    workspace = macromolecule_workspace(ctx)
    prepared = workspace.prepared(protein)
    s = store.as_structure(ctx.store.assets[protein].payload)
    shown = workspace.session().display(protein)
    model = shown.model if shown is not None else 0
    if s.n_models > 1:
        s = s.with_coords(s.coords[model])
        model = 0
    s = parts.included(s, parts.excluded(ctx.store.assets[protein].meta, s))
    defaults = BuildSettings()  # "Build with Defaults": the box the gate measured
    protocol = settings.protocol()
    solvation, forcefield = defaults.solvation(), defaults.forcefield()
    held = restraints.specs(ctx, protein)
    where = config.interpreter(settings_hub().settings)
    if where is None or prepared is None:
        return None
    cache = ccd(ctx)
    key = new_key(protein)
    folder = ctx.cache_folder("md") / "runs" / key
    record = workspace.md_runs.add(MdRunRecord(
        key, protein, str(folder), RUNNING,
        spec={"protocol": protocol.to_json(), "solvation": solvation.to_json(),
              "forcefield": forcefield.to_json(),
              **({"restraints": records(held)} if held else {}),
              **({"platform": _platform_spec(settings.platform, settings.device)}
                 if settings.platform else {})},
        started=_now(),
    ))  # fmt: skip

    def work(job: Job) -> MdRun:
        token: CancelToken = job.cancel_token
        job.emit_partial(Live("minimize", 0.0, protocol.total_ps))  # started: no longer waiting
        system = build.system_spec(s, prepared.states_on(s), ccd=cache, cancel=token)
        worker = runner.dedicated(where)
        try:
            return pipeline.run_complex(
                worker, s, system, protocol, folder, built=prepared.built_in(s), model=model,
                protein=protein, settings=MinimizeSettings(platform=settings.platform),
                solvation=solvation, forcefield=forcefield, restraints=held,
                device=settings.device,
                progress=_progress(job), cancel=token,
            )  # fmt: skip
        finally:
            worker.close()

    return _launch(ctx, record, work, protocol.total_ps)


def system_problem(ctx: ViewerContext, key: str, settings: SimulateSettings) -> str:
    """Why the built system *key* cannot be simulated with *settings*, or ``""``."""
    from . import system as systems

    record = macromolecule_workspace(ctx).md_systems.get(key)
    if record is None:
        return "Choose a system"
    if why := problem(ctx, record.protein, settings):
        return why
    made = systems.built(record)
    if made is None:
        return "This system's files are not on this machine"
    if systems.stale(ctx, record):
        return f"{record.protein} has changed since this system was built: build it again"
    try:
        return settings.protocol().water_problem(made.forcefield.water)
    except SpecError as err:
        return str(err)


def simulate_system(ctx: ViewerContext, key: str, settings: SimulateSettings) -> Job | None:
    """Simulate the built system *key* in the background, its run kept with the document and
    shown in the Simulations pane. Returns the job, or None when it cannot run."""
    from chemsuite.apps.viewer.ui.md_runs import Live

    from . import system as systems

    if system_problem(ctx, key, settings):
        return None
    remember(settings)
    workspace = macromolecule_workspace(ctx)
    chosen = workspace.md_systems.get(key)
    made = systems.built(chosen) if chosen is not None else None
    where = config.interpreter(settings_hub().settings)
    if chosen is None or made is None or where is None:
        return None
    protein = chosen.protein
    protocol = settings.protocol()
    held = restraints.specs(ctx, protein)
    run_key = new_key(protein)
    folder = ctx.cache_folder("md") / "runs" / run_key
    record = workspace.md_runs.add(MdRunRecord(
        run_key, protein, str(folder), RUNNING,
        spec={"protocol": protocol.to_json(), "solvation": made.solvation.to_json(),
              "forcefield": made.forcefield.to_json(), "system": key,
              **({"restraints": records(held)} if held else {}),
              **({"platform": _platform_spec(settings.platform, settings.device)}
                 if settings.platform else {})},
        started=_now(),
    ))  # fmt: skip

    def work(job: Job) -> MdRun:
        job.emit_partial(Live("minimize", 0.0, protocol.total_ps))  # started: no longer waiting
        worker = runner.dedicated(where)
        try:
            return pipeline.run_built(
                worker, made, protocol, folder, protein=protein, platform=settings.platform,
                restraints=held, device=settings.device, progress=_progress(job),
                cancel=job.cancel_token,
            )  # fmt: skip
        finally:
            worker.close()

    return _launch(ctx, record, work, protocol.total_ps)


def _progress(job: Job):
    """What a run reports as it goes, put to *job*: its share done and its live status, with
    the speed measured from the dynamics' first report."""
    from chemsuite.apps.viewer.ui.md_runs import Live

    began: list[float] = []  # (wall time, ps) when the dynamics first reported

    def progress(step: str, done: float, total: float, energy: float, kelvin: float) -> None:
        rate = 0.0
        if step in DYNAMICS:
            now = time.perf_counter()
            if not began:
                began.extend((now, done))
            elif now > began[0]:
                rate = (done - began[1]) / 1000.0 * 86400.0 / (now - began[0])
        job.report(int(done), max(int(total), 1))
        job.emit_partial(Live(step, done, total, energy, kelvin, rate))

    return progress


def _launch(
    ctx: ViewerContext,
    record: MdRunRecord,
    work,
    total_ps: float,
    before: MdRunRecord | None = None,
) -> Job:
    """Run *work* on the long lane for the run *record* (kept already, as running): its live
    status in the pane, its record put right when it ends. *before* is the record as it stood
    before a resume or an extension, put back if the run is stopped before it starts."""
    from chemsuite.apps.viewer.ui.md_runs import Live

    workspace = macromolecule_workspace(ctx)
    key, protein = record.key, record.protein

    def done(run: MdRun) -> None:
        played.grow(ctx, key)  # the frames written after its last report
        status = STOPPED if run.stopped else DONE
        workspace.md_runs.put(replace(record, status=status, run=record_run(run),
                                      warnings=tuple(run.warnings()), error="",
                                      ended=_now()))  # fmt: skip
        _ended(ctx, key)
        produced = f"{run.produced_ps / 1000:.2f} ns"
        warned = f", {len(run.warnings())} to check" if run.warnings() else ""
        verb = "Stopped simulating" if run.stopped else "Simulated"
        say(ctx, f"{verb} {protein}: {produced} of frames{warned}")

    def failed(error: object) -> None:
        text = str(error).splitlines()[0] if str(error) else type(error).__name__
        workspace.md_runs.put(replace(record, status=FAILED, error=text, ended=_now()))
        _ended(ctx, key)

    def canceled() -> None:
        if job.partial_result is None:  # stopped while waiting for another run to end
            workspace.md_runs.put(before or replace(record, status=STOPPED, ended=_now()))
            _ended(ctx, key)

    job = ctx.run(f"Simulating {protein}…", work, done, lane=LONG, keep_partial=True,
                  counted=False)  # fmt: skip
    _JOBS[key] = job
    job.failed.connect(failed)
    job.canceled.connect(canceled)
    job.partial.connect(lambda live: _live(ctx, key, live))
    job.done.connect(lambda: _JOBS.pop(key, None))
    _live(ctx, key, Live("waiting", 0.0, total_ps))  # until it starts reporting
    show_simulations(ctx, key)
    return job


# -- resuming and extending ----------------------------------------------------------------------
def checkpoint(record: MdRunRecord) -> pipeline.Checkpoint | None:
    """Where the run *record* can go on from, or None."""
    return pipeline.resumable(record.folder) if record.status != RUNNING else None


def resume_problem(ctx: ViewerContext, key: str, extra_ns: float = 0.0) -> str:
    """Why the run *key* cannot go on (to the production it asked for, or *extra_ns* past its
    checkpoint), or ""."""
    if why := minimize.ready():
        return why
    record = macromolecule_workspace(ctx).md_runs.get(key)
    if record is None:
        return "Choose a run"
    if record.status == RUNNING:
        return "This run is going"
    if record.protein not in ctx.store.assets:
        return f"{record.protein} is not in this document"
    at = checkpoint(record)
    if at is None:
        return "This run has no checkpoint on this machine to go on from"
    if extra_ns <= 0 and at.time_ps >= _asked_ps(record):
        return "This run has reached the production it asked for"
    return ""


def _asked_ps(record: MdRunRecord) -> float:
    produce = record.protocol.get("produce_ps")
    return float(produce) if isinstance(produce, (int, float)) else 0.0


def can_resume(ctx: ViewerContext, key: str) -> bool:
    record = macromolecule_workspace(ctx).md_runs.get(key)
    return (record is not None and record.status in (STOPPED, FAILED)
            and not resume_problem(ctx, key))  # fmt: skip


def can_extend(ctx: ViewerContext, key: str) -> bool:
    record = macromolecule_workspace(ctx).md_runs.get(key)
    return (record is not None and record.status in (DONE, STOPPED)
            and not resume_problem(ctx, key, extra_ns=1.0))  # fmt: skip


def own_platform(record: MdRunRecord) -> tuple[str, int]:
    """The platform and GPU the run was started on, or Auto when OpenMM here has said it has
    no such platform."""
    saved = (record.spec or {}).get("platform")
    name = saved.get("name") if isinstance(saved, dict) else ""
    device = saved.get("device") if isinstance(saved, dict) else -1
    if not isinstance(name, str) or not name:
        return "", -1
    where = config.interpreter(settings_hub().settings)
    seen = runner.devices_seen(where) if where is not None else {}
    if seen and name not in seen:
        return "", -1
    return name, device if isinstance(device, int) and not isinstance(device, bool) else -1


def resume_run(
    ctx: ViewerContext, key: str, extra_ns: float = 0.0, platform: tuple[str, int] | None = None
) -> Job | None:
    """Go on with the run *key* from its checkpoint: to the production it asked for, or
    *extra_ns* past the checkpoint (an extension), on *platform* (name and GPU; None the run's
    own). Returns the job, or None when it cannot go on."""
    if resume_problem(ctx, key, extra_ns):
        return None
    workspace = macromolecule_workspace(ctx)
    before = workspace.md_runs.get(key)
    where = config.interpreter(settings_hub().settings)
    at = checkpoint(before) if before is not None else None
    if before is None or where is None or at is None:
        return None
    played.stop(ctx, key)  # its frames past the checkpoint are about to be cut off
    produce_ps = at.time_ps + extra_ns * 1000.0 if extra_ns > 0 else _asked_ps(before)
    name, device = platform if platform is not None else own_platform(before)
    spec = dict(before.spec or {})
    spec["protocol"] = {**before.protocol, "produce_ps": produce_ps}
    spec.pop("platform", None)
    if name:
        spec["platform"] = _platform_spec(name, device)
    record = replace(before, status=RUNNING, spec=spec, error="", ended="")
    workspace.md_runs.put(record)
    try:
        total = MdSpec.from_json(spec["protocol"]).total_ps
    except SpecError:
        total = produce_ps

    def work(job: Job) -> MdRun:
        worker = runner.dedicated(where)
        try:
            return pipeline.resume_run(worker, record.folder, produce_ps, protein=record.protein,
                                       platform=name, device=device, progress=_progress(job),
                                       cancel=job.cancel_token)  # fmt: skip
        finally:
            worker.close()

    return _launch(ctx, record, work, total, before=before)


def _live(ctx: ViewerContext, key: str, live) -> None:
    _LIVE[key] = live
    if live.step == PRODUCE:  # a run playing while it goes takes its new frames
        played.grow(ctx, key)
    panel = _panel(ctx)
    if panel is not None:
        panel.set_live(key, live)


def _ended(ctx: ViewerContext, key: str) -> None:
    _LIVE.pop(key, None)
    panel = _panel(ctx)
    if panel is not None:
        panel.end_live(key)


def stop_run(key: str) -> bool:
    """Ask the run *key* to stop at its next report."""
    job = _JOBS.get(key)
    if job is None or not job.running:
        return False
    job.cancel()
    return True


# -- the Simulations pane ------------------------------------------------------------------------
def _panel(ctx: ViewerContext, *, front: bool = False):
    """The open Simulations pane, or None; raised only with *front* (a run's reports arrive
    every few seconds and must never pull up a window the user has minimized)."""
    from chemsuite.apps.viewer.ui.md_runs import SimulationsPanel

    panel = ctx.find_panel(SimulationsPanel.tool_id, front=front)
    return panel if isinstance(panel, SimulationsPanel) else None


def show_simulations(ctx: ViewerContext, key: str | None = None):
    """Open the Simulations pane (or bring the open one forward), *key* chosen. It docks in
    the viewer's window, beside the structures."""
    from chemsuite.apps.viewer.ui.md_runs import SimulationsPanel

    from ..window import TOOL_ID

    panel = _panel(ctx, front=True)
    if panel is None:
        workspace = macromolecule_workspace(ctx)
        panel = SimulationsPanel(
            workspace.md_runs,
            stop=stop_run,
            show_folder=lambda chosen: show_folder(ctx, chosen),
            forget=lambda chosen: forget_run(ctx, chosen),
            play=lambda chosen: played.toggle(ctx, chosen),
            can_play=lambda chosen: played.can_play(ctx, chosen),
            is_playing=lambda chosen: played.is_playing(ctx, chosen),
            scene=workspace.session().sceneChanged,
            analyze=lambda chosen: _analyze(ctx, chosen),
            resume=lambda chosen: resume_run(ctx, chosen),
            can_resume=lambda chosen: can_resume(ctx, chosen),
            extend=lambda chosen: _extend(ctx, chosen),
            can_extend=lambda chosen: can_extend(ctx, chosen),
            show=lambda chosen, box, water: played.show_run(ctx, chosen, box=box, water=water),
            shown=lambda chosen: played.shown_run(ctx, chosen),
            can_show=lambda chosen: played.can_show(ctx, chosen),
        )
        for running, live in _LIVE.items():
            panel.set_live(running, live)
        ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    panel.fill(key)
    return panel


def _extend(ctx: ViewerContext, key: str):
    from .extend_dialog import open_extend

    return open_extend(ctx, key)


def _analyze(ctx: ViewerContext, key: str):
    from .analysis.pane import show_analysis

    return show_analysis(ctx, key)


def restore_simulations(ctx: ViewerContext, state: dict):
    """Reopen the pane with the document, on the run it showed."""
    key = state.get("run")
    return show_simulations(ctx, key if isinstance(key, str) else None)


def show_folder(ctx: ViewerContext, key: str) -> bool:
    """Open the folder of the run *key* in the system's file browser."""
    record = macromolecule_workspace(ctx).md_runs.get(key)
    return record is not None and open_folder(ctx, record.folder, "run")


def open_folder(ctx: ViewerContext, where: str, noun: str) -> bool:
    """Open the folder *where* of a *noun* (run, system) in the system's file browser."""
    from PySide6.QtCore import QUrl
    from PySide6.QtGui import QDesktopServices

    folder = Path(where)
    if not folder.is_dir():
        say(ctx, f"The folder of this {noun} is not on this machine: {folder}")
        return False
    return QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))


def forget_run(ctx: ViewerContext, key: str) -> bool:
    """Take the run *key* off the list; its files stay."""
    workspace = macromolecule_workspace(ctx)
    record = workspace.md_runs.get(key)
    if record is None or record.status == RUNNING:
        return False
    workspace.md_runs.forget(key)
    say(ctx, f"Forgot the run of {record.protein}; its files are in {record.folder}")
    return True
