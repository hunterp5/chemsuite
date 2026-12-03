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
"""A staged-learning run: REINVENT optimizing against a chemsuite objective.

:mod:`chemsuite.generate.config` writes sampling's config; this writes reinforcement learning's,
whose extra part is the ``[stage.scoring]`` block. chemsuite goes in as **one ordinary
``ExternalProcess`` component**, one endpoint per property, so REINVENT's own components can sit
beside it in the same block and its own weights and mean do the aggregating. The shape is the one
phase 0 §4b ran end to end, not a reading of the documentation.

The awkward part is which side of the WSL boundary each path belongs to, and it is asymmetric:

- ``params.executable`` is **chemsuite's own interpreter as REINVENT sees it** — a
  ``/mnt/c/…/python.exe`` when REINVENT lives in WSL. REINVENT passes it through
  ``os.path.abspath`` and WSL interop executes it, which phase 0 §6a measured.
- ``params.args`` keeps the **Windows** path of the objective, because the program that resolves
  that argument is the Windows interpreter, not WSL.
- REINVENT splits ``args`` with :func:`shlex.split`, which is POSIX even on Windows, so a path
  written there is quoted the POSIX way (:func:`shlex.quote`) — unquoted, a Windows path's
  backslashes would be eaten as escapes.
"""

from __future__ import annotations

import shlex
import sys
from dataclasses import dataclass, replace
from pathlib import Path

from .config import (
    GENERATOR_BY_KEY,
    a_bool,
    a_float,
    a_str,
    an_int,
    generator_for,
    model_in,
    toml_bool,
    toml_string,
    wsl_file,
)
from .objective import Objective

#: how :data:`chemsuite.analysis.mpo.COMBINE` is spelled in REINVENT's scoring block
AGGREGATORS = {"geometric": "geometric_mean", "arithmetic": "arithmetic_mean"}
#: REINVENT's learning strategies (``docs/generate/phase0.md`` §4b used ``dap``)
STRATEGIES = ("dap", "mauli", "mascof", "sdap")
#: how a seeded generator samples its batch each step (``runmodes/RL/validation.py``)
SEED_STRATEGIES = ("multinomial", "beamsearch")
#: the diversity filters offered, by the name REINVENT knows; ``""`` is no filter at all. The
#: others in its registry each need a parameter of their own, so they are left for a chemist who
#: asks: these two need only a bucket and a threshold.
FILTERS = ("", "IdenticalMurckoScaffold", "IdenticalTopologicalScaffold")
#: the module the scorer is run as, in chemsuite's own interpreter
SCORER = "chemsuite.generate.score"
#: what the objective is saved as in a run's folder
SPEC_FILE = "objective.json"
#: what REINVENT calls the checkpoint it writes, inside the run's folder
CHECKPOINT = "learning.chkpt"
#: the stem of the summary CSV; REINVENT appends the stage's number
PREFIX = "learning"


@dataclass(frozen=True)
class LearnOptions:
    """What a reinforcement-learning run does, as a dialog would collect it."""

    generator: str = "denovo"
    steps: int = 100
    min_steps: int = 1
    #: a stage ends early when the batch's mean score reaches this
    max_score: float = 1.0
    batch_size: int = 64
    strategy: str = "dap"
    sigma: float = 128.0
    rate: float = 0.0001
    device: str = "auto"  # auto | cuda | cpu, as sampling's options spell it
    randomize: bool = False
    #: how a seeded generator samples each step (the transformer-style models only)
    seed_strategy: str = "multinomial"
    #: a diversity filter's name, or ``""`` for none (:data:`FILTERS`)
    filter_kind: str = ""
    #: the filter's memory, in molecules per scaffold, and the score one has to beat to be
    #: remembered at all
    bucket_size: int = 25
    minscore: float = 0.4
    #: how many of the campaign's molecules reach the table, best score first (0: all of them)
    limit: int = 1000
    #: a fine-tuned model to start the agent from (phase 4), as a path on *this* machine; the
    #: prior it was fine-tuned from stays the prior, because that is what the KL term anchors to
    model: str = ""

    def to_json(self) -> dict:
        return {
            "generator": self.generator,
            "steps": int(self.steps),
            "min_steps": int(self.min_steps),
            "max_score": float(self.max_score),
            "batch_size": int(self.batch_size),
            "strategy": self.strategy,
            "sigma": float(self.sigma),
            "rate": float(self.rate),
            "device": self.device,
            "randomize": bool(self.randomize),
            "seed_strategy": self.seed_strategy,
            "filter_kind": self.filter_kind,
            "bucket_size": int(self.bucket_size),
            "minscore": float(self.minscore),
            "limit": int(self.limit),
            "model": self.model,
        }

    @classmethod
    def from_json(cls, raw: object) -> LearnOptions:
        """*raw* as options, falling back to the defaults field by field."""
        blank = cls()
        if not isinstance(raw, dict):
            return blank
        strategy = raw.get("strategy")
        device = raw.get("device")
        generator = raw.get("generator")
        seeding = raw.get("seed_strategy")
        kind = raw.get("filter_kind")
        return replace(
            blank,
            generator=generator if generator in GENERATOR_BY_KEY else blank.generator,
            steps=an_int(raw.get("steps"), blank.steps),
            min_steps=an_int(raw.get("min_steps"), blank.min_steps),
            max_score=a_float(raw.get("max_score"), blank.max_score),
            batch_size=an_int(raw.get("batch_size"), blank.batch_size),
            strategy=strategy if strategy in STRATEGIES else blank.strategy,
            sigma=a_float(raw.get("sigma"), blank.sigma),
            rate=a_float(raw.get("rate"), blank.rate),
            device=device if device in ("auto", "cuda", "cpu") else blank.device,
            randomize=a_bool(raw.get("randomize"), blank.randomize),
            seed_strategy=seeding if seeding in SEED_STRATEGIES else blank.seed_strategy,
            filter_kind=kind if kind in FILTERS else blank.filter_kind,
            bucket_size=an_int(raw.get("bucket_size"), blank.bucket_size),
            minscore=a_float(raw.get("minscore"), blank.minscore),
            limit=an_int(raw.get("limit"), blank.limit),
            model=a_str(raw.get("model"), blank.model),
        )

    def problem(self) -> str:
        """Why these options cannot be run, or ``""``.

        Checked here rather than at launch: REINVENT validates its config after the run has
        started, so a bad number costs a start-up and reads as a crash (phase 0 §3a).
        """
        if self.steps < 1:
            return "A run takes at least one step."
        if self.min_steps > self.steps:
            return "The smallest number of steps is more than the largest."
        if not 0.0 < self.max_score <= 1.0:
            return "The score a stage stops at is above 0 and at most 1."
        if self.batch_size < 1:
            return "A step generates at least one molecule."
        if self.sigma <= 0:
            return "Sigma is above 0."
        if self.rate <= 0:
            return "The learning rate is above 0."
        if self.filter_kind:
            if self.bucket_size < 1:
                return "The diversity filter remembers at least one molecule per scaffold."
            if not 0.0 <= self.minscore <= 1.0:
                return "The score the diversity filter remembers from is between 0 and 1."
        if self.limit < 0:
            return "The number of molecules to keep is 0 (all of them) or more."
        return ""


@dataclass(frozen=True)
class LearnPaths:
    """A learning run's files, each named for the program that will open it.

    Every path here is already translated, so nothing downstream decides which side of the WSL
    boundary it is on.
    """

    #: the prior and the starting agent, as REINVENT sees them
    prior: str
    agent: str
    #: the checkpoint and the summary CSV's stem, as REINVENT sees them
    checkpoint: str
    prefix: str
    #: chemsuite's own interpreter, as REINVENT sees it
    executable: str
    #: the objective, as *that interpreter* sees it (so a Windows path for a Windows app)
    spec: str
    #: the seed structures, for a generator that takes them (``""`` for de novo)
    seeds: str = ""


def spec_file(folder: Path) -> Path:
    """Where a run's objective is written, beside its config."""
    return folder / SPEC_FILE


def seeds_file(folder: Path) -> Path:
    """Where a seeded campaign's structures are written, as sampling writes its own."""
    return folder / "seeds.smi"


def summary_csv(folder: Path, stage: int = 1) -> Path:
    """The CSV REINVENT grows as the run goes: one row per molecule sampled, not only the kept
    ones (phase 0 §4b)."""
    return folder / f"{PREFIX}_{stage}.csv"


def learn_paths(options: LearnOptions, folder: Path, priors: Path, wsl: bool) -> LearnPaths:
    """Where a learning run's files are, named for the program that opens each one."""
    generator = generator_for(options.generator)
    prior = wsl_file(priors / generator.prior, wsl)
    return LearnPaths(
        prior=prior,
        # A fresh campaign starts the agent as a copy of the prior; a fine-tuned model takes the
        # agent's place and leaves the prior alone, which is what the run's KL term pulls against.
        agent=wsl_file(model_in(options.model, generator, priors), wsl),
        checkpoint=wsl_file(folder / CHECKPOINT, wsl),
        prefix=wsl_file(folder / PREFIX, wsl),
        executable=wsl_file(sys.executable, wsl),
        spec=str(spec_file(folder)),
        seeds=wsl_file(seeds_file(folder), wsl) if generator.seeds else "",
    )


def scorer_args(spec: str) -> str:
    """The command line REINVENT hands chemsuite's interpreter, as one string it will split.

    REINVENT splits this with :func:`shlex.split`, which is POSIX **even on Windows**, so the
    path is quoted the way POSIX reads back literally: single quotes, which is what
    :func:`shlex.quote` writes. Nothing else survives a Windows path — its backslashes are
    escapes to that parser, inside double quotes as well as bare.
    """
    return f"-I -m {SCORER} {shlex.quote(str(spec))}"


def render_scoring(objective: Objective, paths: LearnPaths) -> list[str]:
    """The ``[stage.scoring]`` block: chemsuite as one component, one endpoint per property.

    Every endpoint repeats the same executable and arguments, which the component requires — it
    raises if two endpoints disagree on them.
    """
    lines = ["", "[stage.scoring]", f'type = "{AGGREGATORS[objective.method]}"']
    lines.extend(["", "[[stage.scoring.component]]", "[stage.scoring.component.ExternalProcess]"])
    args = scorer_args(paths.spec)
    for item in objective.endpoints:
        lines.extend(
            [
                "[[stage.scoring.component.ExternalProcess.endpoint]]",
                f"name = {toml_string(item.name)}",
                f"weight = {float(item.desirability.weight)}",
                f"params.executable = {toml_string(paths.executable)}",
                f"params.args = {toml_string(args)}",
                f"params.property = {toml_string(item.name)}",
            ]
        )
    return lines


def render_toml(options: LearnOptions, paths: LearnPaths, objective: Objective) -> str:
    """The whole staged-learning config for *options*, scored by *objective*.

    Only keys a run was seen to accept are written (phase 0 §3a), and the device is passed on the
    command line as sampling's is.
    """
    generator = generator_for(options.generator)
    lines = ['run_type = "staged_learning"']
    lines.extend(
        [
            "",
            "[parameters]",
            f"summary_csv_prefix = {toml_string(paths.prefix)}",
            "use_checkpoint = false",
            f"prior_file = {toml_string(paths.prior)}",
            f"agent_file = {toml_string(paths.agent)}",
            f"batch_size = {max(1, int(options.batch_size))}",
        ]
    )
    if generator.seeds:
        # The seeded generators read their scaffolds, warheads or starting molecules from a file,
        # exactly as sampling does; only the transformer-style ones take a strategy with it
        # (upstream's own ``configs/staged_learning.toml``).
        lines.append(f"smiles_file = {toml_string(paths.seeds)}")
        if generator.strategies:
            lines.append(f'sample_strategy = "{options.seed_strategy}"')
    if generator.randomizes:
        lines.append(f"randomize_smiles = {toml_bool(options.randomize)}")
    if options.filter_kind:
        lines.extend(
            [
                "",
                "[diversity_filter]",
                f'type = "{options.filter_kind}"',
                f"bucket_size = {max(1, int(options.bucket_size))}",
                f"minscore = {float(options.minscore)}",
            ]
        )
    lines.extend(
        [
            "",
            "[learning_strategy]",
            f'type = "{options.strategy}"',
            f"sigma = {float(options.sigma)}",
            f"rate = {float(options.rate)}",
            "",
            "[[stage]]",
            f"chkpt_file = {toml_string(paths.checkpoint)}",
            'termination = "simple"',
            f"max_score = {float(options.max_score)}",
            f"min_steps = {max(1, int(options.min_steps))}",
            f"max_steps = {max(1, int(options.steps))}",
        ]
    )
    lines.extend(render_scoring(objective, paths))
    return "\n".join(lines) + "\n"
