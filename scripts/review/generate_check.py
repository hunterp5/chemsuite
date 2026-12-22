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
from dataclasses import replace
from pathlib import Path

from chemsuite.apps.table.analysis.mpo import Desirability
from chemsuite.apps.table.generate import Interpreter, SampleOptions, missing, seed_problem
from chemsuite.apps.table.generate.config import generator_for, inception_problem, wsl_file
from chemsuite.apps.table.generate.constraints import Constraints
from chemsuite.apps.table.generate.learn import StepLine
from chemsuite.apps.table.generate.objective import (
    ALERTS,
    DESCRIPTOR,
    REINVENT,
    Endpoint,
    Objective,
)
from chemsuite.apps.table.generate.runner import (
    GenerateError,
    close_workers,
    learn,
    probe,
    sample,
    tune,
    worker_for,
)
from chemsuite.apps.table.generate.score import VALUE_SUFFIX
from chemsuite.apps.table.generate.stage import (
    CHECKPOINT,
    LearnOptions,
    learn_paths,
    spec_file,
    summary_csv,
)
from chemsuite.apps.table.generate.stage import render_toml as render_learning
from chemsuite.apps.table.generate.tune import TuneOptions
from chemsuite.core.jobs import Cancelled, CancelToken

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
#: steps of a campaign that mixes chemsuite's endpoints with REINVENT's own components
COMPONENT_STEPS = 25
#: the curves ``--transforms`` measures, one per shape chemsuite allows on a component row and
#: one per edge of the steepness range (``chemsuite/apps/table/generate/scoring.py``'s own table)
TRANSFORM_CURVES = (
    Desirability("rising", "sigmoid", 2.0, 5.0),
    Desirability("rising sharp", "sigmoid", 2.0, 5.0, steepness=3.0),
    Desirability("rising gentle", "sigmoid", 2.0, 5.0, steepness=0.3),
    Desirability("falling", "reversesigmoid", 0.3, 0.7),
    Desirability("falling wide", "reversesigmoid", 100.0, 500.0, steepness=2.0),
    Desirability("band", "doublesigmoid", 2.0, 5.0),
    Desirability("band narrow", "doublesigmoid", 0.3, 0.5, steepness=2.0),
    Desirability("at least", "maximize", 0.4, 0.9, hard=True),
    Desirability("at most", "minimize", 0.0, 3.0, hard=True),
    Desirability("between", "target", 0.3, 0.8, hard=True),
)
#: what counts as the same curve on each side of the boundary. The sigmoids agree to float32's
#: own resolution; REINVENT's double sigmoid is two half-curves meeting in the middle where
#: chemsuite's is a product of two logistics, so that one is close rather than equal.
TRANSFORM_TOLERANCE = 1e-6
DOUBLE_SIGMOID_TOLERANCE = 1e-3
#: run in REINVENT's own interpreter: build its transforms from the config chemsuite wrote and
#: apply them to the same values, so the comparison is against the install and not a rewrite
TRANSFORM_SCRIPT = """
import json, sys, tomllib
import numpy as np
from reinvent.scoring.config import get_components
with open(sys.argv[1], "rb") as handle:
    block = tomllib.load(handle)["scoring"]
with open(sys.argv[2]) as handle:
    wanted = json.load(handle)
out = {}
for data in get_components(block["component"]).scorers:
    names, _component, transforms, _weights, _modulation = data.params
    for name, transform in zip(names, transforms):
        values = np.array(wanted[name], dtype=float)
        out[name] = [float(number) for number in transform(values)]
sys.stdout.write(json.dumps(out))
"""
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
    early = 0
    if args.transforms:
        # First, because it is the only check that needs neither the priors nor a GPU: it reads
        # REINVENT's transforms, not its models. Asked for on its own, it is all that runs.
        early = transform_check(found, root / "transforms")
        if not (args.rl or args.tune or args.components):
            return 1 if early else 0

    absent = [item.name for item in missing(priors)]
    say(f"priors in {priors}: {'missing ' + ', '.join(absent) if absent else 'all present'}")
    if absent:
        return 1

    start = time.monotonic()
    ok, version = probe(found)
    say(f"probe: ok={ok} {version!r} ({time.monotonic() - start:.1f} s)")
    if not ok:
        return 1

    failed = early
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
    if args.components:
        failed += component_campaign(found, priors, root / "components", args.component_steps)
        failed += fragment_campaign(found, priors, root / "fragment")
    if args.staged:
        failed += staged_campaign(found, priors, root / "staged", args.component_steps)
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
            [sys.executable, "-I", "-m", "chemsuite.apps.table.generate.score", str(spec)],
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


def transform_check(found: Interpreter, folder: Path) -> int:
    """Every curve a REINVENT component may be scored on, measured against the install itself.

    chemsuite draws the curve and REINVENT applies it, so the two have to be the same function.
    The config is the one ``chemsuite/apps/table/generate/scoring.py`` writes; the comparison runs
    inside REINVENT's interpreter, where its own transform classes are, and the numbers printed here
    are the ones that module's table records.
    """
    import numpy as np

    from chemsuite.apps.table.generate.scoring import transform_lines

    folder.mkdir(parents=True, exist_ok=True)
    lines = ["[scoring]", 'type = "geometric_mean"']
    wanted: dict[str, list[float]] = {}
    mine: dict[str, np.ndarray] = {}
    for curve in TRANSFORM_CURVES:
        low, high = sorted((curve.low, curve.high))
        span = (high - low) or 1.0
        x = np.linspace(low - span, high + span, 201)
        wanted[curve.column] = [float(value) for value in x]
        mine[curve.column] = np.asarray(curve.score(x), dtype=float)
        # any component with no parameters of its own will do: only the transform is measured
        lines.extend(
            [
                "",
                "[[scoring.component]]",
                "[scoring.component.QED]",
                "[[scoring.component.QED.endpoint]]",
                f"name = {json.dumps(curve.column)}",
                *transform_lines(curve),
            ]
        )
    config = folder / "transforms.toml"
    config.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    values = folder / "values.json"
    values.write_text(json.dumps(wanted), encoding="utf-8")

    argv = [found.python, "-I", "-c", TRANSFORM_SCRIPT, wsl_file(config, found.wsl)]
    argv.append(wsl_file(values, found.wsl))
    if found.wsl:
        argv = [found.launcher, "-e", *argv]
    done = subprocess.run(argv, capture_output=True, text=True, check=False)
    if done.returncode:
        say(f"transforms: FAILED to run in REINVENT's interpreter: {done.stderr[-800:]}")
        return 1
    try:
        theirs = json.loads(done.stdout)
    except json.JSONDecodeError as err:
        say(f"transforms: FAILED: REINVENT's reply was not JSON ({err}): {done.stdout[:200]!r}")
        return 1

    failed = 0
    for curve in TRANSFORM_CURVES:
        name = curve.column
        if name not in theirs:
            say(f"transforms: FAILED: REINVENT never applied {name!r}")
            failed += 1
            continue
        gap = float(np.max(np.abs(np.asarray(theirs[name], dtype=float) - mine[name])))
        allowed = (
            DOUBLE_SIGMOID_TOLERANCE if curve.shape == "doublesigmoid" else TRANSFORM_TOLERANCE
        )
        verdict = "ok" if gap <= allowed else f"FAILED (over {allowed:g})"
        say(f"transforms: {name:14s} {curve.shape:14s} max deviation {gap:.2e} {verdict}")
        failed += gap > allowed
    return failed


def component_campaign(found: Interpreter, priors: Path, folder: Path, steps: int) -> int:
    """A campaign scored by chemsuite's endpoints and REINVENT's own components together.

    This is what phase 5 is judged on: that the config chemsuite writes for the two side by side
    is one REINVENT accepts, that every endpoint reaches the summary CSV as a column of its own,
    and that the penalty, which is not an endpoint, does not disturb either.
    """
    objective = Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1, hard=True)),
            Endpoint(REINVENT, "SAScore", Desirability("SA score", "reversesigmoid", 2.0, 5.0)),
            Endpoint(
                REINVENT,
                "TanimotoSimilarity",
                # reachable from scratch: de novo molecules sit near 0.13 of this reference,
                # and a band a campaign cannot enter would pin the geometric mean at nothing
                Desirability("Similarity", "sigmoid", 0.05, 0.35),
                SEEDS["analogs"][0],
            ),
            Endpoint(
                REINVENT,
                "GroupCount",
                Desirability("Halogens", "minimize", 0.0, 2.0, hard=True),
                "[F,Cl,Br,I]",
            ),
        )
    )
    constraints = Constraints(must_contain="c1ccccc1")
    refused = objective.problem("denovo") or constraints.problem("denovo")
    if refused:
        say(f"components: the objective is refused: {refused}")
        return 1

    options = LearnOptions(steps=steps, batch_size=32)
    seen: list[StepLine] = []
    start = time.monotonic()
    try:
        made = learn(
            found,
            folder,
            options,
            objective,
            [],
            priors,
            constraints=constraints,
            steps=seen.append,
        )
    except (GenerateError, OSError) as err:
        say(f"components: FAILED: {err}")
        return 1
    taken = time.monotonic() - start
    say(
        f"components: {steps} steps in {taken:.1f} s, {taken / steps:.2f} s a step, "
        f"{made.count} molecules kept of {made.sampled} sampled"
    )
    if seen:
        say(f"    score {seen[0].score:.3f} -> {seen[-1].score:.3f} over {len(seen)} steps")
    else:
        say("    FAILED: the run reported no steps")
        return 1
    failed = report_csv(summary_csv(folder), objective)
    header = next(iter(csv.reader(summary_csv(folder).open(encoding="utf-8"))), [])
    for name in ("SA score", "Similarity", "Halogens"):
        if name not in header:
            say(f"    FAILED: REINVENT's own {name!r} is not a column of the summary CSV")
            failed += 1
    say(f"    columns: {header}")
    return failed


def staged_campaign(found: Interpreter, priors: Path, folder: Path, steps: int) -> int:
    """Phase 6: a campaign with inception, a filter REINVENT alone has, and then carried on.

    The point of running it rather than trusting the config is that three of these were never
    written before — ``[inception]``, ``PenalizeSameSmiles`` and a checkpoint handed back as the
    agent — and each is only rejected once the run has started.
    """
    objective = Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
            Endpoint(REINVENT, "SAScore", Desirability("SA score", "reversesigmoid", 2.0, 5.0)),
        )
    )
    options = LearnOptions(
        steps=steps,
        batch_size=32,
        strategy="mauli",
        filter_kind="PenalizeSameSmiles",
        penalty_multiplier=0.5,
        inception=20,
        inception_sample=4,
    )
    refused = (
        options.problem()
        or objective.problem("denovo")
        or inception_problem(list(SEEDS["analogs"]))
    )
    if refused:
        say(f"staged: the settings are refused: {refused}")
        return 1
    seen: list[StepLine] = []
    start = time.monotonic()
    try:
        made = learn(
            found,
            folder,
            options,
            objective,
            [],
            priors,
            # whole molecules only: the memory is read through the prior's vocabulary, which
            # holds no attachment point, so a LinkInvent warhead kills the run inside start-up
            inception=list(SEEDS["analogs"]),
            steps=seen.append,
        )
    except (GenerateError, OSError) as err:
        say(f"staged: FAILED: {err}")
        return 1
    taken = time.monotonic() - start
    say(
        f"staged: inception + PenalizeSameSmiles + mauli, {steps} steps in {taken:.1f} s, "
        f"{made.count} molecules kept"
    )
    if seen:
        say(f"    score {seen[0].score:.3f} -> {seen[-1].score:.3f} over {len(seen)} steps")
    checkpoint = folder / CHECKPOINT
    if not checkpoint.is_file():
        say("    FAILED: the run left no checkpoint to carry on from")
        return 1

    # Carrying on: the same objective, the checkpoint as the agent, its own folder.
    more = folder.parent / "staged-again"
    carried = replace(options, continue_from=str(checkpoint), inception=0, steps=max(2, steps // 4))
    again: list[StepLine] = []
    try:
        learn(found, more, carried, objective, [], priors, steps=again.append, reuse=False)
    except (GenerateError, OSError) as err:
        say(f"    FAILED: carrying the campaign on: {err}")
        return 1
    if not again:
        say("    FAILED: the continued run reported no steps")
        return 1
    say(
        f"    carried on for {len(again)} more steps, score {again[0].score:.3f} -> "
        f"{again[-1].score:.3f} (it starts where the first run left off, not at the prior)"
    )
    return 0


def fragment_campaign(found: Interpreter, priors: Path, folder: Path) -> int:
    """One of the fragment components, which score only the linker LinkInvent invented.

    Upstream documents them for LinkInvent alone and nothing here had run one, so this is the
    check that the catalog's claim about them is true of the install.
    """
    objective = Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
            Endpoint(
                REINVENT,
                "FragmentNumHeavyAtoms",
                Desirability("Linker size", "target", 3.0, 9.0, hard=True),
            ),
        )
    )
    refused = objective.problem("linker")
    if refused:
        say(f"fragment: the objective is refused: {refused}")
        return 1
    options = LearnOptions(generator="linker", steps=5, batch_size=16)
    try:
        made = learn(found, folder, options, objective, SEEDS["linker"], priors)
    except (GenerateError, OSError) as err:
        say(f"fragment: FAILED: {err}")
        return 1
    header = next(iter(csv.reader(summary_csv(folder).open(encoding="utf-8"))), [])
    ok = "Linker size" in header
    say(f"fragment (linker): {made.count} molecules kept, 'Linker size' in the CSV: {ok}")
    return 0 if ok else 1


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
    # Only chemsuite's own scorer sends a raw value as metadata; REINVENT writes its own
    # components' raw numbers as a "<name> (raw)" column instead.
    absent += [n + VALUE_SUFFIX for n in objective.local_names if n + VALUE_SUFFIX not in stems]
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
    parser.add_argument(
        "--transforms",
        action="store_true",
        help="check every curve a REINVENT component may use against the install's own",
    )
    parser.add_argument(
        "--components",
        action="store_true",
        help="also run a campaign scored by chemsuite and by REINVENT's own components",
    )
    parser.add_argument(
        "--component-steps", type=int, default=COMPONENT_STEPS, help="steps of that campaign"
    )
    parser.add_argument(
        "--staged",
        action="store_true",
        help="also run a campaign with inception and a filter of REINVENT's own, then carry it on",
    )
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
