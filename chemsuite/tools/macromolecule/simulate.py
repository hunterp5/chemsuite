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

"""Tools ▸ Simulate…: molecular dynamics of a prepared protein, and the Simulations pane.

A run is minimized, solvated and simulated by :func:`chemsuite.simulate.pipeline.run_complex`
in a worker of its own (``runner.dedicated``), on the jobs' long lane, so a run of hours holds
up neither the queue nor the warm worker that Minimize and Prepare use. Its record is kept with
the document from the moment it starts (``MacromoleculeWorkspace.md_runs``), its files in the
cache folder (MD_PLAN, decision 2); the pane shows how it stands while it goes and how it ended.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, replace
from datetime import datetime
from pathlib import Path

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import LONG, Job
from chemsuite.app.shell.settings_hub import settings_hub
from chemsuite.core.jobs import CancelToken
from chemsuite.macromolecule.structure import parts, store
from chemsuite.macromolecule.workspace.md_runs import (
    DONE,
    FAILED,
    RUNNING,
    STOPPED,
    MdRunRecord,
)
from chemsuite.simulate import build, config, pipeline, runner
from chemsuite.simulate.dynamics import (
    EQUILIBRATE,
    HEAT,
    HYDROGEN_MASS,
    PLAIN_STEP_FS,
    PRODUCE,
    MdSpec,
)
from chemsuite.simulate.pipeline import MdRun
from chemsuite.simulate.restraints import records
from chemsuite.simulate.solvate import SolvationSpec
from chemsuite.simulate.spec import MinimiseSettings, SpecError

from . import minimise, played, restraints
from .tool import KIND, ccd, macromolecule_workspace, say

#: the jobs running in this session, by run key, so a pane opened later can still stop them
_JOBS: dict[str, Job] = {}
#: how each of those stands now (:class:`~chemsuite.macromolecule.ui.md_runs.Live`)
_LIVE: dict[str, object] = {}
#: the steps of the dynamics, whose rate is the run's speed
DYNAMICS = (HEAT, EQUILIBRATE, PRODUCE)
#: ps between reports at most: the pane's live status, and the worker's sign of life
REPORT_PS = 10.0


@dataclass(frozen=True)
class SimulateSettings:
    """What the chemist chooses for a run. The rest is the protocol the gate measured
    (``MdSpec``'s defaults): 50 ps of heating, the restraints let go over equilibration, NPT at
    1 bar, the metal sites held."""

    produce_ns: float = 10.0
    temperature: float = 300.0
    equilibrate_ps: float = 1000.0
    timestep_fs: float = 4.0  # above PLAIN_STEP_FS, the hydrogens are made heavier
    frame_ps: float = 10.0
    padding: float = 10.0  # Å of water around the complex
    salt_mm: float = 150.0  # NaCl, beside the counter-ions
    keep_water: bool = True  # frames hold the whole box
    seed: int = 0  # 0: a seed of the worker's own

    def protocol(self) -> MdSpec:
        """Raises :class:`~chemsuite.simulate.spec.SpecError` for settings that make no run."""
        heavy = self.timestep_fs > PLAIN_STEP_FS
        return MdSpec(
            equilibrate_ps=self.equilibrate_ps,
            produce_ps=self.produce_ns * 1000.0,
            temperature=self.temperature,
            timestep_fs=self.timestep_fs,
            hydrogen_mass=HYDROGEN_MASS if heavy else 0.0,
            frame_ps=self.frame_ps,
            report_ps=min(self.frame_ps, REPORT_PS),
            seed=self.seed,
            strip=not self.keep_water,
        )

    def solvation(self) -> SolvationSpec:
        return SolvationSpec(padding=self.padding, ionic_strength=self.salt_mm / 1000.0)

    def problem(self) -> str:
        """Why these settings make no run, or ``""``."""
        try:
            self.protocol()
            self.solvation()
        except SpecError as err:
            return str(err)
        return ""


_last = SimulateSettings()  # remembered for the session


def last_settings() -> SimulateSettings:
    return _last


def remember(settings: SimulateSettings) -> None:
    global _last
    _last = settings


def problem(ctx: ToolContext, protein: str, settings: SimulateSettings) -> str:
    """Why Tools ▸ Simulate… cannot run on *protein*, or ``""``."""
    if why := minimise.ready():
        return why
    asset = ctx.table.assets.get(protein)
    if asset is None or asset.kind != KIND:
        return "There is no such protein"
    record = macromolecule_workspace(ctx).prepared(protein)
    if record is None:
        return f"Prepare {protein} first"
    s = store.as_structure(asset.payload)
    if not record.matches(s):
        return f"{protein} was edited after it was prepared: prepare it again"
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


def simulate_protein(ctx: ToolContext, protein: str, settings: SimulateSettings) -> Job | None:
    """Simulate *protein* (prepared) in the background, its record kept with the document and
    shown in the Simulations pane. Returns the job, or None when it cannot run."""
    from chemsuite.macromolecule.ui.md_runs import Live

    if problem(ctx, protein, settings):
        return None
    remember(settings)
    workspace = macromolecule_workspace(ctx)
    prepared = workspace.prepared(protein)
    s = store.as_structure(ctx.table.assets[protein].payload)
    shown = workspace.session().display(protein)
    model = shown.model if shown is not None else 0
    if s.n_models > 1:
        s = s.with_coords(s.coords[model])
        model = 0
    s = parts.included(s, parts.excluded(ctx.table.assets[protein].meta, s))
    protocol, solvation = settings.protocol(), settings.solvation()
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
              **({"restraints": records(held)} if held else {})},
        started=_now(),
    ))  # fmt: skip

    def work(job: Job) -> MdRun:
        token: CancelToken = job.cancel_token
        job.emit_partial(Live("minimize", 0.0, protocol.total_ps))  # started: no longer waiting
        system = build.system_spec(s, prepared.states_on(s), ccd=cache, cancel=token)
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

        worker = runner.dedicated(where)
        try:
            return pipeline.run_complex(
                worker, s, system, protocol, folder, built=prepared.built_in(s), model=model,
                protein=protein, settings=MinimiseSettings(), solvation=solvation,
                restraints=held, progress=progress, cancel=token,
            )  # fmt: skip
        finally:
            worker.close()

    def done(run: MdRun) -> None:
        played.grow(ctx, key)  # the frames written after its last report
        status = STOPPED if run.stopped else DONE
        workspace.md_runs.put(replace(record, status=status, run=record_run(run),
                                      warnings=tuple(run.warnings()), ended=_now()))  # fmt: skip
        _ended(ctx, key)
        produced = f"{run.produced_ps / 1000:.2f} ns"
        warned = f", {len(run.warnings())} to check" if run.warnings() else ""
        verb = "Stopped simulating" if run.stopped else "Simulated"
        say(ctx, f"{verb} {protein}: {produced} of frames{warned}")

    def failed(error: object) -> None:
        text = str(error).splitlines()[0] if str(error) else type(error).__name__
        workspace.md_runs.put(replace(record, status=FAILED, error=text, ended=_now()))
        _ended(ctx, key)

    def cancelled() -> None:
        if job.partial_result is None:  # stopped while waiting for another run to end
            workspace.md_runs.put(replace(record, status=STOPPED, ended=_now()))
            _ended(ctx, key)

    job = ctx.run(f"Simulating {protein}…", work, done, lane=LONG, keep_partial=True,
                  counted=False)  # fmt: skip
    _JOBS[key] = job
    job.failed.connect(failed)
    job.cancelled.connect(cancelled)
    job.partial.connect(lambda live: _live(ctx, key, live))
    job.done.connect(lambda: _JOBS.pop(key, None))
    _live(ctx, key, Live("waiting", 0.0, protocol.total_ps))  # until it starts reporting
    show_simulations(ctx, key)
    return job


def _live(ctx: ToolContext, key: str, live) -> None:
    _LIVE[key] = live
    if live.step == PRODUCE:  # a run playing while it goes takes its new frames
        played.grow(ctx, key)
    panel = _panel(ctx)
    if panel is not None:
        panel.set_live(key, live)


def _ended(ctx: ToolContext, key: str) -> None:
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
def _panel(ctx: ToolContext):
    from chemsuite.macromolecule.ui.md_runs import SimulationsPanel

    panel = ctx.find_panel(SimulationsPanel.tool_id)
    return panel if isinstance(panel, SimulationsPanel) else None


def show_simulations(ctx: ToolContext, key: str | None = None):
    """Open the Simulations pane (or bring the open one forward), *key* chosen. It docks in
    the viewer's window, beside the structures."""
    from chemsuite.macromolecule.ui.md_runs import SimulationsPanel

    from .tool import TOOL_ID

    panel = _panel(ctx)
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
        )
        for running, live in _LIVE.items():
            panel.set_live(running, live)
        ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    panel.fill(key)
    return panel


def _analyze(ctx: ToolContext, key: str):
    from .md_analysis_dialog import open_analyze

    return open_analyze(ctx, key)


def restore_simulations(ctx: ToolContext, state: dict):
    """Reopen the pane with the document, on the run it showed."""
    key = state.get("run")
    return show_simulations(ctx, key if isinstance(key, str) else None)


def show_folder(ctx: ToolContext, key: str) -> bool:
    """Open the folder of the run *key* in the system's file browser."""
    from PySide6.QtCore import QUrl
    from PySide6.QtGui import QDesktopServices

    record = macromolecule_workspace(ctx).md_runs.get(key)
    if record is None:
        return False
    folder = Path(record.folder)
    if not folder.is_dir():
        say(ctx, f"The folder of this run is not on this machine: {folder}")
        return False
    return QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))


def forget_run(ctx: ToolContext, key: str) -> bool:
    """Take the run *key* off the list; its files stay."""
    workspace = macromolecule_workspace(ctx)
    record = workspace.md_runs.get(key)
    if record is None or record.status == RUNNING:
        return False
    workspace.md_runs.forget(key)
    say(ctx, f"Forgot the run of {record.protein}; its files are in {record.folder}")
    return True
