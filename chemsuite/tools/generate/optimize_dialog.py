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
"""The Optimize dialog: REINVENT learns to make molecules chemsuite scores well.

Where Generate asks a prior for molecules it already knows how to make, this trains the generator
against an objective of chemsuite's own endpoints, step by step: each batch is scored in
chemsuite's interpreter (``chemsuite/generate/score.py``) and the score steers the next one. The
campaign is kept with the document, the curve is drawn in the Campaign pane, and the molecules
reach the table when the run ends — or when it is stopped, which keeps everything up to the last
finished step (``docs/generate/phase0.md`` §5).
"""

from __future__ import annotations

import time

from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QSpinBox

from chemsuite.analysis.mpo import COMBINE
from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.settings_hub import settings_hub
from chemsuite.app.widgets.dialogs import RowsChoice, Segmented, ToolDialog
from chemsuite.generate.config import (
    GENERATORS,
    generator_for,
    interpreter,
    ready_problem,
    seed_problem,
)
from chemsuite.generate.learn import LearnResult, StepLine, summary
from chemsuite.generate.objective import Objective
from chemsuite.generate.priors import priors_folder
from chemsuite.generate.runner import learn, missing_prior_for
from chemsuite.generate.stage import FILTERS, LearnOptions

from .campaign import DONE, FAILED, PART_KEY, STOPPED, Campaigns, new_campaign
from .model_row import ModelChoice
from .objective_grid import ObjectiveGrid

DEVICES = (("auto", "Automatic"), ("cuda", "GPU"), ("cpu", "CPU"))
SEED_STRATEGIES = (("multinomial", "Multinomial"), ("beamsearch", "Beam search"))
OUTPUTS = (("new", "New window"), ("append", "Add to this table"))
FILTER_TITLES = {
    "": "None",
    "IdenticalMurckoScaffold": "Murcko scaffold",
    "IdenticalTopologicalScaffold": "Topological scaffold",
}

GENERATOR_HELP = (
    "De novo optimizes molecules from scratch. Analogs stays around each input structure, "
    "R-groups grows substituents on a scaffold marked with two [*], and Linker joins two "
    "warheads separated by a pipe."
)
STEPS_HELP = (
    "Each step generates a batch, scores it in chemsuite and trains the generator on the result. "
    "A few hundred steps is usual."
)
SCORE_HELP = "The run ends early once a batch's mean score reaches this."
AGENT_HELP = (
    "What the campaign trains: the prior REINVENT ships, or a model fine-tuned on this "
    "document's own molecules. The stock prior stays the anchor either way."
)
SIGMA_HELP = "How hard the score pulls the generator away from its prior. REINVENT's default 128."
RATE_HELP = "The optimizer's learning rate."
FILTER_HELP = (
    "Stops a run settling on one scaffold: once this many molecules of a scaffold have scored "
    "above the threshold, further ones score 0."
)
KEEP_HELP = "The best molecules by score reach the table. 0 keeps every one that was sampled."
DEVICE_HELP = "Automatic uses the GPU when REINVENT's environment has one."
SEED_HELP = {
    "analogs": "The structures to optimize around.",
    "rgroups": "The scaffolds to grow R-groups on, each with two [*] attachment points.",
    "linker": "The warhead pairs to link, the two parts separated by a pipe.",
}

#: the objective the dialog opens with, remembered for the session (as the MPO dialog does)
_last: Objective | None = None


class OptimizeDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Optimize Molecules", guide="optimize")
        self.ctx = ctx
        settings = settings_hub().settings
        self.found = interpreter(settings)
        self.priors = priors_folder(settings, ctx.cache_folder("reinvent") / "priors")

        self.inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        default = ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        self.inputs.row("Structures", self.structure)
        start = "selected" if len(ctx.selection) else "all"
        self.rows = self.inputs.row("Rows", RowsChoice(ctx, start))

        goal = self.section("Objective")
        self.grid = ObjectiveGrid()
        goal.wide(self.grid)
        self.method = QComboBox()
        for key, title in COMBINE.items():
            self.method.addItem(title, key)
        goal.row(
            "Combine with",
            self.method,
            help="Geometric: one endpoint scoring 0 makes the whole score 0. "
            "Arithmetic: a good endpoint can make up for a poor one.",
        )

        method = self.section("Method")
        self.generator = QComboBox()
        for item in GENERATORS:
            self.generator.addItem(item.label, item.key)
        self.generator.setCurrentIndex(max(0, self.generator.findData("denovo")))
        method.row("Generator", self.generator, help=GENERATOR_HELP)
        self.model = ModelChoice(ctx)
        method.row("Model", self.model, help=AGENT_HELP)
        self.steps = QSpinBox()
        self.steps.setRange(1, 100_000)
        self.steps.setValue(100)
        method.row("Steps", self.steps, help=STEPS_HELP)
        self.batch = QSpinBox()
        self.batch.setRange(1, 10_000)
        self.batch.setValue(64)
        method.row("Batch", self.batch, help="Molecules generated and scored each step.")
        self.max_score = QDoubleSpinBox()
        self.max_score.setRange(0.01, 1.0)
        self.max_score.setDecimals(2)
        self.max_score.setSingleStep(0.05)
        self.max_score.setValue(1.0)
        method.row("Stop at score", self.max_score, help=SCORE_HELP)

        more = self.section("More Options", collapsed=True)
        self.sigma = QDoubleSpinBox()
        self.sigma.setRange(1.0, 10_000.0)
        self.sigma.setDecimals(0)
        self.sigma.setValue(128.0)
        more.row("Sigma", self.sigma, help=SIGMA_HELP)
        self.rate = QDoubleSpinBox()
        self.rate.setRange(1e-6, 1.0)
        self.rate.setDecimals(6)
        self.rate.setSingleStep(0.0001)
        self.rate.setValue(0.0001)
        more.row("Learning rate", self.rate, help=RATE_HELP)
        self.filter_kind = QComboBox()
        for key in FILTERS:
            self.filter_kind.addItem(FILTER_TITLES[key], key)
        more.row("Diversity filter", self.filter_kind, help=FILTER_HELP)
        self.bucket = QSpinBox()
        self.bucket.setRange(1, 10_000)
        self.bucket.setValue(25)
        more.row("Scaffold memory", self.bucket, help="Molecules remembered per scaffold.")
        self.minscore = QDoubleSpinBox()
        self.minscore.setRange(0.0, 1.0)
        self.minscore.setDecimals(2)
        self.minscore.setSingleStep(0.05)
        self.minscore.setValue(0.4)
        more.row("Remember above", self.minscore, help="The score a molecule has to beat.")
        self.seed_strategy = Segmented(SEED_STRATEGIES, "multinomial")
        more.row("Sampling", self.seed_strategy, help="How a seeded generator samples each step.")
        self.device = Segmented(DEVICES, "auto")
        more.row("Run on", self.device, help=DEVICE_HELP)
        self.randomize = QCheckBox("Randomize input SMILES")
        self.randomize.setChecked(True)
        more.row("", self.randomize, help="Shuffle the atom order the generator is shown.")

        output = self.section("Output")
        self.limit = QSpinBox()
        self.limit.setRange(0, 1_000_000)
        self.limit.setValue(1000)
        output.row("Keep best", self.limit, help=KEEP_HELP)
        self.output = Segmented(OUTPUTS, "new")
        output.row("Molecules", self.output)

        self.generator.currentIndexChanged.connect(self._follow_generator)
        self.filter_kind.currentIndexChanged.connect(self._follow_filter)
        self.grid.changed.connect(self.refresh)
        self.model.changed.connect(self.refresh)
        self.steps.valueChanged.connect(self.refresh)  # the button counts them
        self.rows.changed.connect(self.refresh)
        self.remember(
            ctx,
            "generate_optimize",
            {
                "generator": self.generator,
                "steps": self.steps,
                "batch": self.batch,
                "max_score": self.max_score,
                "sigma": self.sigma,
                "rate": self.rate,
                "filter_kind": self.filter_kind,
                "bucket": self.bucket,
                "minscore": self.minscore,
                "seed_strategy": self.seed_strategy,
                "device": self.device,
                "randomize": self.randomize,
                "limit": self.limit,
                "method": self.method,
                "output": self.output,
            },
        )
        if _last is not None:
            self.grid.set_objective(_last)
        elif not self.grid.endpoints():
            self.grid.add_endpoint()
        self._follow_generator()
        self._follow_filter()

    # -- what the chosen generator and filter need -----------------------------------------------
    def chosen(self):
        return generator_for(self.generator.currentData())

    def _follow_generator(self) -> None:
        generator = self.chosen()
        self.inputs.setVisible(generator.seeds > 0)
        self.inputs.set_help(self.structure, SEED_HELP.get(generator.key, ""))
        self.model.set_generator(generator.key)
        self.seed_strategy.setEnabled(generator.strategies)
        self.randomize.setEnabled(generator.randomizes)
        self.refresh()

    def _follow_filter(self) -> None:
        on = bool(self.filter_kind.currentData())
        self.bucket.setEnabled(on)
        self.minscore.setEnabled(on)
        self.refresh()

    def seeds(self) -> list[str]:
        """The structures to optimize around, in row order (blank cells are not seeds)."""
        if self.chosen().seeds == 0:
            return []
        texts = self.ctx.texts(self.structure.currentText(), self.rows.oids())
        return [text.strip() for text in texts if text.strip()]

    def options(self) -> LearnOptions:
        return LearnOptions(
            generator=self.generator.currentData(),
            steps=self.steps.value(),
            max_score=self.max_score.value(),
            batch_size=self.batch.value(),
            sigma=self.sigma.value(),
            rate=self.rate.value(),
            device=self.device.value(),
            randomize=self.randomize.isChecked() and self.chosen().randomizes,
            seed_strategy=self.seed_strategy.value(),
            filter_kind=self.filter_kind.currentData(),
            bucket_size=self.bucket.value(),
            minscore=self.minscore.value(),
            limit=self.limit.value(),
            model=self.model.value(),
        )

    def problem(self) -> str:
        ready = ready_problem(settings_hub().settings)
        if ready:
            return ready
        chosen = self.model.problem()
        if chosen:
            return chosen
        options = self.options()
        gap = missing_prior_for(options.generator, self.priors)
        if gap:
            return gap
        generator = self.chosen()
        if generator.seeds:
            if not self.structure.currentText():
                return "There is no structure column to optimize around."
            if not len(self.rows.oids()):
                return "There are no rows to optimize around."
        seeds = seed_problem(generator, self.seeds())
        if seeds:
            return seeds
        said = options.problem()
        if said:
            return said
        return self.grid.problem()

    def verb(self) -> str:
        return f"Optimize for {self.steps.value():,} Steps"

    # -- running -----------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        options = self.options()
        objective = self.grid.objective(self.method.currentData())
        global _last
        _last = objective
        seeds = self.seeds()
        found = self.found
        priors = self.priors
        key = _stamp(options.generator)
        folder = ctx.cache_folder("reinvent") / "campaigns" / key
        append = self.output.value() == "append"
        title = self.chosen().label

        part: Campaigns = ctx.document_part(PART_KEY, Campaigns)
        campaign = part.add(new_campaign(key, title, options, objective, folder))

        def work(job):
            return learn(
                found,
                folder,
                options,
                objective,
                seeds,
                priors,
                progress=job.report,
                cancel=job.cancel_token,
                steps=job.emit_partial,
            )

        def done(made: LearnResult) -> None:
            finish(ctx, part, campaign.key, made, title, options, append=append)

        # keep_partial, unlike sampling: a stopped campaign's CSV is complete to its last
        # finished step, and the checkpoint is written as well (phase 0 §5).
        job = ctx.run(
            f"Optimizing molecules with {title}…", work, done, keep_partial=True, counted=True
        )
        job.partial.connect(lambda point: _step(part, campaign.key, point))
        job.failed.connect(lambda err: part.finish(campaign.key, FAILED, str(err)))
        panel = open_pane(ctx)
        panel.show_campaign(campaign.key)
        panel.watch_job(campaign.key, job)
        return job


def _step(part: Campaigns, key: str, point: object) -> None:
    """One step, from the worker thread by way of the job's own signal (so: the GUI thread)."""
    if isinstance(point, StepLine):
        part.add_step(key, point)


def _stamp(generator: str) -> str:
    return f"{time.strftime('%Y%m%d-%H%M%S')}-{generator}"


def open_pane(ctx: ToolContext):
    """The Campaign pane, opened or raised."""
    from .campaign_panel import open_campaigns

    return open_campaigns(ctx)


def finish(
    ctx: ToolContext,
    part: Campaigns,
    key: str,
    made: LearnResult,
    title: str,
    options: LearnOptions,
    *,
    append: bool,
) -> None:
    """Write the campaign's molecules, and record how it went in the document."""
    stopped = made.steps < options.steps
    text = summary(made, options.steps)
    part.finish(
        key,
        STOPPED if stopped else DONE,
        text,
        kept=made.count,
        sampled=made.sampled,
    )
    if not made.count:
        ctx.show_message(f"{title} optimized nothing; see the run's log for why")
        return
    if append:
        ctx.add_rows(made.columns, f"Optimize ({title})", structures=made.structures)
    else:
        from chemsuite.tools.reactions.enumerate import new_table

        from .table import table_of

        ctx.open_table(new_table(table_of(made)), text)
    ctx.show_message(text)
