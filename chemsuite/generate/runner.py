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
"""Running one sampling job, and reading back what it made.

chemsuite writes the TOML and the seed file on its own side of the boundary and reads the CSV from
there too; only the paths *inside* the config are translated for the interpreter
(:func:`chemsuite.generate.config.wsl_file`). So a run leaves a folder the chemist can open and
a log they can read, whichever interpreter produced it.

Two things here are not the retrosynthesis worker's shape, and both were measured:

- **A cancel is a stop, not a kill.** The request is sent ``stoppable=True``, so
  :mod:`chemsuite.core.jobs.lines` asks the worker to stop and the worker SIGTERMs REINVENT, which
  writes its checkpoint (phase 0 §5). Whatever rows reached the CSV are read and carried on the
  :class:`~chemsuite.core.jobs.Cancelled`, but for a *sampling* run that is nothing: REINVENT
  opens its output file only once the run has finished (``run_sampling.py``), as a cancelled real
  run confirmed on 2026-12-01. The read stays because the staged-learning runs of phase 3 do
  grow their CSV as they go, and so the dialog does not promise what it cannot keep.
- **Success is the exit code and a readable CSV**, never the absence of ``ERROR`` in the log:
  every run logs one for a prior whose embedded hash is stale upstream (phase 0 §5a).
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from chemsuite.core.jobs import Cancelled, CancelToken, Progress
from chemsuite.core.jobs.lines import LineWorker, WarmWorkers, WorkerError, child_environment

from . import worker as worker_script
from .config import (
    Interpreter,
    SampleOptions,
    generator_for,
    render_seeds,
    render_toml,
    run_paths,
    wsl_file,
)
from .learn import LearnResult, StepLine, read_learned, step_of
from .objective import Objective
from .priors import prior_for
from .result import Generated, read_csv
from .stage import (
    LearnOptions,
    learn_paths,
    seeds_file,
    spec_file,
    summary_csv,
)
from .stage import render_toml as render_learning

log = logging.getLogger(__name__)

#: a cold WSL interpreter plus torch: phase 0 measured 1.4 s warm, but the first ever run of an
#: install pays CUDA's PTX warm-up (§4c), so the worker is given room to start
START_TIMEOUT_S = 240.0
#: how long a run may say nothing before it is called hung; the worker beats every 10 s
QUIET_TIMEOUT_S = 120.0
#: a version check starts a second interpreter, which is slow from cold on Windows (§6b)
PROBE_TIMEOUT_S = 180.0

#: called with each line of the run's log worth showing
Messages = Callable[[str], None]
#: called with each step a campaign reports, as its log line gave it
Steps = Callable[[StepLine], None]


class GenerateError(WorkerError):
    """REINVENT could not be started, or stopped before it finished."""


@dataclass(frozen=True)
class SampleReply:
    returncode: int = 0
    stopped: bool = False
    error: str = ""
    tail: str = ""

    @property
    def ok(self) -> bool:
        return not self.error


class Worker(LineWorker):
    """chemsuite's end of the worker script, in REINVENT's interpreter."""

    error = GenerateError

    def __init__(self, found: Interpreter) -> None:
        self.found = found
        super().__init__(
            worker_script.command(found.python, found.wsl, found.launcher),
            name="The REINVENT worker",
            env=None if found.wsl else child_environment(found.python),
            start_timeout=START_TIMEOUT_S,
        )

    def hello(self, cancel: CancelToken | None = None) -> dict:
        """Start the worker and ask REINVENT for its version."""
        return self.request("probe", timeout=PROBE_TIMEOUT_S, cancel=cancel)

    def sample_one(
        self,
        toml: str,
        log_file: str,
        device: str,
        cancel: CancelToken | None = None,
        messages: Messages | None = None,
    ) -> SampleReply:
        """Run REINVENT once against the config at *toml* (a path the worker can open)."""

        def events(body: dict) -> None:
            text = body.get("text")
            if messages is not None and isinstance(text, str):
                messages(text)

        reply = self.request(
            "sample",
            {"toml": toml, "log": log_file, "device": "" if device == "auto" else device},
            timeout=QUIET_TIMEOUT_S,
            cancel=cancel,
            events=events,
            stoppable=True,
        )
        return _reply_of(reply)


def _reply_of(reply: dict) -> SampleReply:
    code = reply.get("returncode")
    return SampleReply(
        returncode=code if isinstance(code, int) else 0,
        stopped=reply.get("stopped") is True,
        error=str(reply.get("error") or ""),
        tail=str(reply.get("tail") or ""),
    )


#: One at a time: a loaded REINVENT holds a GPU, so changing the interpreter in Settings retires
#: the old process rather than leaving it beside the new one.
_WORKERS: WarmWorkers[Worker] = WarmWorkers(
    lambda key: Worker(Interpreter(key[0], key[1], key[2])), single=True
)


def worker_for(found: Interpreter) -> Worker:
    return _WORKERS.get((found.python, found.wsl, found.launcher))


def close_workers() -> None:
    _WORKERS.close_all()


def sample(
    found: Interpreter,
    folder: Path,
    options: SampleOptions,
    seeds: list[str],
    priors: Path,
    *,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
    messages: Messages | None = None,
    reuse: bool = True,
) -> Generated:
    """Generate molecules into *folder*, and read them back.

    Raises :class:`~chemsuite.core.jobs.Cancelled` carrying whatever rows reached the CSV, so a
    cancelled run still opens what it sampled.
    """
    generator = generator_for(options.generator)
    folder.mkdir(parents=True, exist_ok=True)
    if generator.seeds:
        (folder / "seeds.smi").write_text(render_seeds(seeds), encoding="utf-8", newline="\n")

    on_disk = run_paths(options, folder, priors, False)
    for_worker = run_paths(options, folder, priors, found.wsl)
    toml = folder / "run.toml"
    toml.write_text(render_toml(options, for_worker), encoding="utf-8", newline="\n")
    output = Path(on_disk.output)
    log_file = folder / "run.log"

    if progress is not None:
        progress(0, 0)  # a run is one unit of unknown length: the status bar shows no count
    worker = worker_for(found) if reuse else Worker(found)
    try:
        reply = worker.sample_one(
            wsl_file(toml, found.wsl),
            wsl_file(log_file, found.wsl),
            options.device,
            cancel,
            messages,
        )
    except Cancelled:
        worker.close()
        raise Cancelled(read_csv(output, generator, drop_input=options.drop_input)) from None
    finally:
        if not reuse:
            worker.close()

    if not reply.ok:
        raise GenerateError(f"{reply.error}\n{reply.tail}".strip())
    made = read_csv(output, generator, drop_input=options.drop_input)
    if progress is not None:
        progress(made.count, made.count)
    return made


def learn(
    found: Interpreter,
    folder: Path,
    options: LearnOptions,
    objective: Objective,
    seeds: list[str],
    priors: Path,
    *,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
    steps: Steps | None = None,
    messages: Messages | None = None,
    reuse: bool = True,
) -> LearnResult:
    """Run one reinforcement-learning campaign in *folder*, and read its molecules back.

    *steps* is called with each step REINVENT reports, which is what draws the pane's curve. A
    cancel raises :class:`~chemsuite.core.jobs.Cancelled` carrying the molecules of every step
    that finished — unlike sampling, a stopped campaign keeps both those and its checkpoint
    (``docs/generate/phase0.md`` §5), so the dialog runs this with ``keep_partial=True``.
    """
    generator = generator_for(options.generator)
    folder.mkdir(parents=True, exist_ok=True)
    if generator.seeds:
        seeds_file(folder).write_text(render_seeds(seeds), encoding="utf-8", newline="\n")
    spec_file(folder).write_text(objective.to_json(), encoding="utf-8")

    for_worker = learn_paths(options, folder, priors, found.wsl)
    toml = folder / "learn.toml"
    toml.write_text(render_learning(options, for_worker, objective), encoding="utf-8", newline="\n")
    log_file = folder / "learn.log"
    output = summary_csv(folder)
    wanted = max(1, int(options.steps))

    def line(text: str) -> None:
        found_step = step_of(text)
        if found_step is not None:
            if progress is not None:
                progress(min(found_step.step, wanted), wanted)
            if steps is not None:
                steps(found_step)
        if messages is not None:
            messages(text)

    if progress is not None:
        progress(0, wanted)
    worker = worker_for(found) if reuse else Worker(found)
    try:
        reply = worker.sample_one(
            wsl_file(toml, found.wsl),
            wsl_file(log_file, found.wsl),
            options.device,
            cancel,
            line,
        )
    except Cancelled:
        worker.close()
        raise Cancelled(read_learned(output, limit=options.limit)) from None
    finally:
        if not reuse:
            worker.close()

    if not reply.ok:
        raise GenerateError(f"{reply.error}\n{reply.tail}".strip())
    return read_learned(output, limit=options.limit)


def probe(found: Interpreter | None) -> tuple[bool, str]:
    """Whether REINVENT can be run, for Settings' Test button, and what it says it is.

    A plain ``--version`` on the interpreter would only prove Python runs, so REINVENT's own
    version is asked for instead; no prior is loaded and no warm worker is left behind.
    """
    from chemsuite.core.jobs.lines import is_app_python

    if found is None or not found.python.strip():
        return False, "Not set."
    if not found.wsl and is_app_python(found.python):
        # torch never belongs in the app's environment, so this is never the right answer.
        return False, "That is chemsuite's own interpreter; REINVENT needs its own."
    worker = Worker(found)
    try:
        reply = worker.hello()
    except GenerateError as err:
        return False, str(err).splitlines()[0]
    finally:
        worker.close()
    if not reply.get("ok"):
        return False, str(reply.get("error") or "REINVENT did not answer.")
    version = str(reply.get("version") or "").strip()
    return True, version or "REINVENT ran, but reported no version."


def missing_prior(options: SampleOptions, priors: Path) -> str:
    """Why the chosen generator cannot run from *priors*, or ``""``."""
    return missing_prior_for(options.generator, priors)


def missing_prior_for(key: str, priors: Path) -> str:
    """Why the generator *key* names cannot run from *priors*, or ``""``."""
    generator = generator_for(key)
    path = prior_for(generator, priors)
    if path.is_file():
        return ""
    return (
        f"{generator.title} needs {generator.prior}, which is not in the priors folder. "
        "Download the priors under Settings ▸ External."
    )
