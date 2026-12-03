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
"""Design ▸ Generate against a real REINVENT install, by hand (docs/generate/phase0.md §3a).

The test suite drives a stub interpreter, so it cannot see a schema change in REINVENT itself:
the TOML chemsuite writes is only known to be accepted by the version it was measured against.
This script is the check that closes that gap, and it is run when the supported version moves::

    CHEMSUITE_REINVENT_PYTHON=/home/me/miniconda3/envs/reinvent4/bin/python \\
    CHEMSUITE_REINVENT_PRIORS=//wsl.localhost/Ubuntu/home/me/reinvent/priors \\
    python scripts/review/generate_check.py [folder] [--wsl] [--per-input 20] [--rl] [--tune]

It probes the install, samples from each of the four generators with the markup phase 0 used,
and cancels a long de novo run. With ``--rl`` it also runs reinforcement learning scored by
chemsuite itself (phase 2): the same campaign twice, once through our ``ExternalProcess`` scorer
and once through REINVENT's own QED component, which is what measures the bridge's share of a
step.

With ``--tune`` it fine-tunes a prior on molecules it sampled first (phase 4), then samples from
the model it wrote, which is the only way to tell that a fine-tuned model is still a model
REINVENT can read. It writes nothing into the repo: every run folder is under
*folder* (a temporary directory by default), with the TOML, the log and the CSV left in place.

What a pass looks like (REINVENT 4.9.34, WSL + CUDA, 2026-12-01):

    probe: ok=True 'REINVENT 4.9.34 … using PyTorch 2.13.0+cu126.' (8.9 s)
    analogs: 14 molecules in 7.0 s   rgroups: 20 in 4.5 s
    linker:  18 molecules in 4.5 s   denovo:  17 in 4.3 s
    cancel: Cancelled after 12.2 s, kept 0 (the CSV is written only when a run ends)

Fewer molecules than asked for is normal: REINVENT dedupes after sampling.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

from chemsuite.analysis.mpo import Desirability
from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.generate import Interpreter, SampleOptions, missing, seed_problem
from chemsuite.generate.config import generator_for, wsl_file
from chemsuite.generate.learn import StepLine
from chemsuite.generate.objective import ALERTS, DESCRIPTOR, Endpoint, Objective
from chemsuite.generate.runner import (
    GenerateError,
    close_workers,
    learn,
    probe,
    sample,
    tune,
    worker_for,
)
from chemsuite.generate.score import VALUE_SUFFIX
from chemsuite.generate.stage import (
    LearnOptions,
    learn_paths,
    spec_file,
    summary_csv,
)
from chemsuite.generate.stage import render_toml as render_learning
from chemsuite.generate.tune import TuneOptions

#: the seeds phase 0 sampled from, in REINVENT's own markup
SEEDS: dict[str, list[str]] = {
    "analogs": ["O=S(=O)(c1cccc2cnccc12)N1CCCNCC1"],  # CHEMBL38380
    "rgroups": ["[*:0]Cc2ccc1cncc(C[*:1])c1c2"],
    "linker": ["Oc1cncc(*)c1|*c1ccoc1"],
    "denovo": [],
}
#: asked of a run that is meant to outlast the cancel below
CANCEL_WANTED = 300_000
CANCEL_AFTER_S = 12.0
#: steps of reinforcement learning, as phase 0 §4b ran
RL_STEPS = 25
#: molecules sampled to fine-tune on, and the epochs a fine-tune runs for (phase 4)
TUNE_MOLECULES = 200
TUNE_EPOCHS = 10
#: molecules in the batch the scorer is timed on, on its own
BATCH_ROWS = 128
#: REINVENT's own QED component, which the chemsuite-scored campaign is measured against. It is
#: written here rather than by chemsuite, which writes its own endpoints: this is the baseline.
BUILTIN_BLOCK = """[stage.scoring]
type = "geometric_mean"

[[stage.scoring.component]]
[stage.scoring.component.QED]
[[stage.scoring.component.QED.endpoint]]
name = "QED"
weight = 1
"""


def say(text: str) -> None:
    print(text, flush=True)


def check(found: Interpreter, priors: Path, root: Path, args: argparse.Namespace) -> int:
    per_input = args.per_input
    absent = [item.name for item in missing(priors)]
    say(f"priors in {priors}: {'missing ' + ', '.join(absent) if absent else 'all present'}")
    if absent:
        return 1

    start = time.monotonic()
    ok, version = probe(found)
    say(f"probe: ok={ok} {version!r} ({time.monotonic() - start:.1f} s)")
    if not ok:
        return 1

    failed = 0
    for key, seeds in SEEDS.items():
        problem = seed_problem(generator_for(key), seeds)
        if problem:  # a bug in this script's markup, not in the install
            say(f"{key}: the seeds are refused: {problem}")
            return 1
        options = SampleOptions(generator=key, per_input=per_input)
        lines: list[str] = []
        start = time.monotonic()
        made = sample(found, root / key, options, seeds, priors, messages=lines.append)
        say(
            f"{key}: {made.count} of {per_input} molecules in {time.monotonic() - start:.1f} s "
            f"(invalid {made.invalid}, same as input {made.same_as_input}); "
            f"columns {list(made.columns)}"
        )
        for smiles in made.columns.get("Structure", [])[:3]:
            say(f"    {smiles}")
        if not made.count:
            say(f"    FAILED: nothing generated. The log ended: {lines[-5:]}")
            failed += 1

    failed += cancelled_run(found, priors, root / "cancel")
    if args.tune:
        failed += tuning_run(found, priors, root / "tune", args.epochs)
    if args.rl:
        scorer_alone(root / "scorer")
        failed += learning_run(found, priors, root / "rl", args.steps)
    close_workers()
    return 1 if failed else 0


def tuning_run(found: Interpreter, priors: Path, folder: Path, epochs: int) -> int:
    """Fine-tune a prior, then sample from the model it wrote.

    The molecules trained on are sampled from the prior first, so the script needs no data of its
    own; what is being measured is the plumbing and the clock, not whether a chemist's series can
    be learned in ten epochs. Sampling from the result is the part that cannot be faked: a model
    file REINVENT cannot read would fail only here.
    """
    folder.mkdir(parents=True, exist_ok=True)
    drawn = sample(
        found,
        folder / "input",
        SampleOptions(generator="denovo", per_input=TUNE_MOLECULES),
        [],
        priors,
    )
    molecules = list(drawn.columns.get("Structure", []))
    say(f"tune: {len(molecules)} molecules sampled to train on")
    if len(molecules) < 20:
        say("    FAILED: too few molecules to fine-tune on")
        return 1

    failed = 0
    for key, wanted in (("denovo", epochs), ("analogs", max(1, epochs // 3))):
        options = TuneOptions(generator=key, epochs=wanted)
        seen: list[int] = []
        start = time.monotonic()
        try:
            made = tune(found, folder / key, options, molecules, priors, epochs=seen.append)
        except GenerateError as err:
            say(f"tune ({key}): FAILED: {err}")
            failed += 1
            continue
        taken = time.monotonic() - start
        say(
            f"tune ({key}): {made.epochs} of {wanted} epochs in {taken:.1f} s, "
            f"{taken / max(1, made.epochs):.2f} s an epoch"
        )
        say(
            f"    trained on {made.trained}, held back {made.held_back}, "
            f"kept epoch {made.best_epoch} (loss {made.best_loss:.3f}), "
            f"{made.size / 1024 / 1024:.0f} MB"
        )
        if not made.ok:
            say("    FAILED: no model was written")
            failed += 1
            continue
        if len(seen) != made.epochs:
            say(f"    FAILED: {len(seen)} epochs reported, {made.epochs} run")
            failed += 1
        failed += sampled_from_model(found, priors, folder / f"{key}-after", key, made.model)
    return failed


def sampled_from_model(
    found: Interpreter, priors: Path, folder: Path, key: str, model: Path
) -> int:
    """Generate from a fine-tuned model, which is what a chemist does with one."""
    options = SampleOptions(generator=key, per_input=20, model=str(model))
    seeds = SEEDS[key] if generator_for(key).seeds else []
    start = time.monotonic()
    try:
        made = sample(found, folder, options, seeds, priors)
    except GenerateError as err:
        say(f"    FAILED: the fine-tuned model would not sample: {err}")
        return 1
    say(f"    sampled {made.count} molecules from it in {time.monotonic() - start:.1f} s")
    for smiles in made.columns.get("Structure", [])[:3]:
        say(f"        {smiles}")
    return 0 if made.count else 1


def cancelled_run(found: Interpreter, priors: Path, folder: Path) -> int:
    """A cancel ends the run cleanly. It keeps nothing, and that is the documented behavior:
    REINVENT opens its output file once sampling has finished."""
    options = SampleOptions(generator="denovo", per_input=CANCEL_WANTED)
    cancel = CancelToken()
    threading.Timer(CANCEL_AFTER_S, cancel.cancel).start()
    start = time.monotonic()
    try:
        made = sample(found, folder, options, [], priors, cancel=cancel)
    except Cancelled as stopped:
        kept = getattr(stopped.partial, "count", None)
        say(f"cancel: Cancelled after {time.monotonic() - start:.1f} s, kept {kept}")
        return 0
    say(
        f"cancel: FAILED — the run finished before the cancel landed ({made.count} molecules). "
        f"Raise CANCEL_WANTED."
    )
    return 1


def an_objective() -> Objective:
    """What phase 2 measures with: one descriptor and one alert set, both cheap.

    Nothing here needs a model file, so the campaign is reproducible on any machine that has the
    install — a project's own ``.csqm`` would not be.
    """
    return Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1, hard=True)),
        )
    )


def scorer_alone(folder: Path) -> None:
    """The scorer's own cost, paid the way REINVENT pays it: a fresh interpreter for every batch.

    Twice, because the first run of a cold interpreter is not what a run of hundreds of steps
    costs (phase 0 §6b).
    """
    folder.mkdir(parents=True, exist_ok=True)
    spec = spec_file(folder)
    spec.write_text(an_objective().to_json(), encoding="utf-8")
    smiles = ["CC(=O)Oc1ccccc1C(=O)O", "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"] * (BATCH_ROWS // 2)
    for run in (1, 2):
        start = time.monotonic()
        done = subprocess.run(
            [sys.executable, "-I", "-m", "chemsuite.generate.score", str(spec)],
            input="\n".join(smiles),
            capture_output=True,
            text=True,
            check=False,
        )
        taken = time.monotonic() - start
        payload = json.loads(done.stdout)["payload"] if done.stdout.strip() else {}
        say(
            f"scorer alone, run {run}: {len(smiles)} molecules in {taken:.2f} s "
            f"({1000 * taken / len(smiles):.1f} ms a molecule), exit {done.returncode}, "
            f"{len(payload)} values"
        )


def learning_run(found: Interpreter, priors: Path, folder: Path, steps: int) -> int:
    """Reinforcement learning scored by chemsuite, and the same campaign scored by REINVENT.

    The difference between the two is the bridge's share of a step, which is the number phase 2
    is judged on (phase 0 §4b measured 0.32 s with a stand-in scorer).
    """
    objective = an_objective()
    refused = objective.problem()
    if refused:
        say(f"rl: the objective is refused: {refused}")
        return 1
    options = LearnOptions(steps=steps)
    problem = options.problem()
    if problem:
        say(f"rl: the options are refused: {problem}")
        return 1

    ours = folder / "chemsuite"
    seen: list[StepLine] = []
    start = time.monotonic()
    made = learn(found, ours, options, objective, [], priors, steps=seen.append)
    taken = time.monotonic() - start
    say(f"rl (chemsuite): {steps} steps in {taken:.1f} s, {taken / steps:.2f} s a step")
    if seen:
        say(
            f"    score {seen[0].score:.3f} -> {seen[-1].score:.3f} over {len(seen)} steps, "
            f"{made.count} molecules kept of {made.sampled} sampled"
        )
    else:
        say("    FAILED: the run reported no steps, so nothing would draw the curve")
        return 1
    failed = report_csv(summary_csv(ours), objective)
    failed += seeded_campaign(found, priors, folder / "seeded", objective)

    baseline = one_campaign(found, priors, folder / "builtin", options, objective, builtin=True)
    if baseline is None:
        return 1
    say(
        f"rl (REINVENT's own QED): {steps} steps in {baseline:.1f} s, "
        f"{baseline / steps:.2f} s a step"
    )
    say(f"the bridge's share: {(taken - baseline) / steps:.2f} s a step")
    return failed


def one_campaign(
    found: Interpreter,
    priors: Path,
    folder: Path,
    options: LearnOptions,
    objective: Objective,
    *,
    builtin: bool = False,
) -> float | None:
    """One staged-learning run, scored by chemsuite or by REINVENT's own component.

    Returns how long it took, or None when it failed. This is the one place that drives the
    worker by hand: phase 2 ships no runner for learning, since it ships no panel either.
    """
    folder.mkdir(parents=True, exist_ok=True)
    for_worker = learn_paths(options, folder, priors, found.wsl)
    spec_file(folder).write_text(objective.to_json(), encoding="utf-8")
    text = render_learning(options, for_worker, objective)
    if builtin:  # everything but the scoring block, which becomes REINVENT's own
        text = text.split("[stage.scoring]")[0] + BUILTIN_BLOCK
    toml = folder / "learn.toml"
    toml.write_text(text, encoding="utf-8", newline="\n")
    log = folder / "learn.log"
    lines: list[str] = []
    start = time.monotonic()
    reply = worker_for(found).sample_one(
        wsl_file(toml, found.wsl), wsl_file(log, found.wsl), options.device, None, lines.append
    )
    taken = time.monotonic() - start
    if not reply.ok:
        say(f"    FAILED: {reply.error}")
        say(reply.tail[-800:])
        return None
    return taken


def seeded_campaign(found: Interpreter, priors: Path, folder: Path, objective: Objective) -> int:
    """A short Analogs campaign, to settle whether a seeded generator learns at all.

    Phase 0 only ran de novo reinforcement learning, so the ``smiles_file`` and
    ``sample_strategy`` keys phase 3 writes for the other three generators are measured here.
    """
    options = LearnOptions(generator="analogs", steps=5, batch_size=16)
    seen: list[StepLine] = []
    start = time.monotonic()
    try:
        made = learn(found, folder, options, objective, SEEDS["analogs"], priors, steps=seen.append)
    except (GenerateError, OSError) as err:
        say(f"rl (analogs, seeded): FAILED: {err}")
        return 1
    taken = time.monotonic() - start
    say(
        f"rl (analogs, seeded): {len(seen)} steps in {taken:.1f} s, "
        f"{made.count} molecules kept of {made.sampled} sampled"
    )
    return 0 if seen else 1


def report_csv(path: Path, objective: Objective) -> int:
    """What the campaign recorded: every endpoint as a column, and whether the score rose."""
    if not path.is_file():
        say(f"    FAILED: no summary CSV at {path}")
        return 1
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        say(f"    FAILED: {path.name} has no rows")
        return 1
    header = list(rows[0])
    say(f"    {len(rows)} molecules, columns {header}")
    # A metadata column is named "<our key> (<the component's first endpoint>)"
    # (runmodes/RL/reports/csv_summmary.py:154), so the value columns are matched by their stem.
    stems = {name.partition(" (")[0] for name in header}
    absent = [name for name in objective.names if name not in header]
    absent += [n + VALUE_SUFFIX for n in objective.names if n + VALUE_SUFFIX not in stems]
    if absent:
        say(f"    FAILED: the CSV is missing {absent}")
        return 1
    scores = [float(row["Score"]) for row in rows if row.get("Score")]
    if not scores:
        say("    FAILED: the CSV has no Score column")
        return 1
    first = sum(scores[:64]) / len(scores[:64])
    last = sum(scores[-64:]) / len(scores[-64:])
    say(f"    score: first batch {first:.3f} -> last batch {last:.3f}")
    return 0


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", default="", help="where the runs go")
    parser.add_argument(
        "--wsl", action="store_true", help="the interpreter is a Linux path inside WSL"
    )
    parser.add_argument("--per-input", type=int, default=20, help="molecules asked of each seed")
    parser.add_argument(
        "--rl", action="store_true", help="also run reinforcement learning scored by chemsuite"
    )
    parser.add_argument("--steps", type=int, default=RL_STEPS, help="steps of learning")
    parser.add_argument(
        "--tune", action="store_true", help="also fine-tune a prior and sample from the model"
    )
    parser.add_argument("--epochs", type=int, default=TUNE_EPOCHS, help="epochs of fine-tuning")
    args = parser.parse_args(argv)

    python = os.environ.get("CHEMSUITE_REINVENT_PYTHON", "")
    priors = os.environ.get("CHEMSUITE_REINVENT_PRIORS", "")
    if not python or not priors:
        sys.exit(
            "Set CHEMSUITE_REINVENT_PYTHON to REINVENT's python and "
            "CHEMSUITE_REINVENT_PRIORS to the priors folder"
        )

    found = Interpreter(python, wsl=args.wsl)
    if args.folder:
        root = Path(args.folder)
        root.mkdir(parents=True, exist_ok=True)
        return check(found, Path(priors), root, args)
    with tempfile.TemporaryDirectory(prefix="generate-check-") as temporary:
        return check(found, Path(priors), Path(temporary), args)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
