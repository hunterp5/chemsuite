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
"""The Fine-tune dialog: a generator taught this project's own molecules.

A stock prior knows PubChem. A fine-tune points it at the rows a chemist chose, and writes a model
Generate and Optimize can use in its place — which is the difference between a generator that makes
plausible molecules and one that makes molecules like this series.

Two things are deliberate. The model is **not** put in the document: it is the size of the prior,
so the file stays in the cache and the document keeps the path (``models.py``). And a tenth of the
rows is held back by default, because REINVENT names the epoch that trained best only when it has
a validation set — and that epoch's model, not the last one, is what chemsuite keeps.
"""

from __future__ import annotations

import time

from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QLineEdit, QSpinBox

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.generate.config import generator_for, interpreter, ready_problem
from chemsuite.apps.table.generate.priors import priors_folder
from chemsuite.apps.table.generate.runner import TuneResult, missing_prior_for, tune
from chemsuite.apps.table.generate.tune import TUNABLE, TuneOptions
from chemsuite.core.wording import plural
from chemsuite.ui.shell.settings_hub import settings_hub
from chemsuite.ui.widgets.dialogs import RowsChoice, Segmented, ToolDialog

from .models import PART_KEY, TunedModels, new_model

DEVICES = (("auto", "Automatic"), ("cuda", "GPU"), ("cpu", "CPU"))

#: the fewest molecules worth training on. REINVENT itself will train on two — measured, and it
#: takes 7 s — but a prior fine-tuned on a handful of structures only learns to copy them
#: (``docs/generate/phase4.md`` §3). This refusal is chemsuite's judgment, not REINVENT's.
FEWEST = 20

GENERATOR_HELP = (
    "De novo learns to make molecules like these from scratch. Analogs learns to make molecules "
    "near a structure it is given, from the pairs of these that are alike enough."
)
EPOCHS_HELP = (
    "Each epoch trains on every molecule once. Ten to fifty is usual: too many and the generator "
    "makes little but copies of the training set."
)
VALIDATION_HELP = (
    "Molecules held back to measure the loss on, so the epoch that trained best can be kept "
    "rather than the last one. 0 trains on all of them and keeps the last epoch."
)
SAVE_HELP = (
    "How often the training is measured and a model written. Each one is the size of the prior, "
    "so 0 spreads about ten over the run."
)
PAIRS_HELP = "How alike two molecules have to be to be trained on as a pair. Analogs only."
DEVICE_HELP = "Automatic uses the GPU when REINVENT's environment has one. Fine-tuning wants one."
NAME_HELP = "What the model is called in this document, and in Generate and Optimize."


class TuneDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Fine-tune a Generator", guide="fine-tune")
        self.ctx = ctx
        settings = settings_hub().settings
        self.found = interpreter(settings)
        self.priors = priors_folder(settings, ctx.cache_folder("reinvent") / "priors")

        inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        default = ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        inputs.row("Structures", self.structure, help="The molecules to teach the generator.")
        start = "selected" if len(ctx.selection) else "all"
        self.rows = inputs.row("Rows", RowsChoice(ctx, start))

        method = self.section("Method")
        self.generator = QComboBox()
        for key in TUNABLE:
            self.generator.addItem(generator_for(key).label, key)
        method.row("Generator", self.generator, help=GENERATOR_HELP)
        self.epochs = QSpinBox()
        self.epochs.setRange(1, 10_000)
        self.epochs.setValue(20)
        method.row("Epochs", self.epochs, help=EPOCHS_HELP)
        self.batch = QSpinBox()
        self.batch.setRange(1, 10_000)
        self.batch.setValue(50)
        method.row("Batch", self.batch, help="Molecules trained on at a time.")

        more = self.section("More Options", collapsed=True)
        self.validation = QSpinBox()
        self.validation.setRange(0, 50)
        self.validation.setValue(10)
        self.validation.setSuffix("%")
        more.row("Hold back", self.validation, help=VALIDATION_HELP)
        self.save_every = QSpinBox()
        self.save_every.setRange(0, 1_000)
        self.save_every.setValue(0)
        self.save_every.setSpecialValueText("Automatic")
        more.row("Measure every", self.save_every, help=SAVE_HELP)
        self.pair_similarity = QDoubleSpinBox()
        self.pair_similarity.setRange(0.05, 1.0)
        self.pair_similarity.setDecimals(2)
        self.pair_similarity.setSingleStep(0.05)
        self.pair_similarity.setValue(0.7)
        more.row("Pair similarity", self.pair_similarity, help=PAIRS_HELP)
        self.device = Segmented(DEVICES, "auto")
        more.row("Run on", self.device, help=DEVICE_HELP)
        self.randomize = QCheckBox("Randomize input SMILES")
        self.randomize.setChecked(True)
        more.row("", self.randomize, help="Shuffle the atom order the generator is shown.")
        self.standardize = QCheckBox("Standardize input SMILES")
        self.standardize.setChecked(True)
        more.row("", self.standardize, help="Let REINVENT clean the molecules before training.")

        output = self.section("Output")
        self.name = QLineEdit()
        self.name.setPlaceholderText("Series")
        output.row("Name", self.name, help=NAME_HELP)

        self.generator.currentIndexChanged.connect(self._follow_generator)
        self.epochs.valueChanged.connect(self.refresh)  # the button counts them
        self.rows.changed.connect(self.refresh)  # and the molecule floor follows them
        self.remember(
            ctx,
            "generate_tune",
            {
                "generator": self.generator,
                "epochs": self.epochs,
                "batch": self.batch,
                "validation": self.validation,
                "save_every": self.save_every,
                "pair_similarity": self.pair_similarity,
                "device": self.device,
                "randomize": self.randomize,
                "standardize": self.standardize,
            },
        )
        self._follow_generator()

    # -- what the chosen generator needs -----------------------------------------------------
    def chosen(self):
        return generator_for(self.generator.currentData())

    def _follow_generator(self) -> None:
        self.pair_similarity.setEnabled(self.chosen().strategies)
        self.refresh()

    def molecules(self) -> list[str]:
        """The molecules to train on, in row order (blank cells are not molecules)."""
        if not self.structure.currentText():
            return []
        texts = self.ctx.texts(self.structure.currentText(), self.rows.oids())
        return [text.strip() for text in texts if text.strip()]

    def options(self) -> TuneOptions:
        return TuneOptions(
            generator=self.generator.currentData(),
            epochs=self.epochs.value(),
            batch_size=self.batch.value(),
            validation=self.validation.value() / 100.0,
            save_every=self.save_every.value(),
            pair_similarity=self.pair_similarity.value(),
            device=self.device.value(),
            randomize=self.randomize.isChecked(),
            standardize=self.standardize.isChecked(),
        )

    def title_for(self) -> str:
        """What the model will be called: what was typed, else the generator and the day."""
        typed = self.name.text().strip()
        return typed or f"{self.chosen().label} — {time.strftime('%Y-%m-%d')}"

    def problem(self) -> str:
        ready = ready_problem(settings_hub().settings)
        if ready:
            return ready
        options = self.options()
        gap = missing_prior_for(options.generator, self.priors)
        if gap:
            return gap
        if not self.structure.currentText():
            return "There is no structure column to fine-tune on."
        molecules = self.molecules()
        if len(molecules) < FEWEST:
            return (
                f"Fine-tuning needs at least {FEWEST} structures to learn from; "
                f"there are {len(molecules)}."
            )
        return options.problem()

    def verb(self) -> str:
        return f"Fine-tune for {self.epochs.value():,} Epochs"

    # -- running -----------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        options = self.options()
        molecules = self.molecules()
        found = self.found
        priors = self.priors
        title = self.title_for()
        key = _stamp(options.generator)
        folder = ctx.cache_folder("reinvent") / "models" / key
        part: TunedModels = ctx.document_part(PART_KEY, TunedModels)

        def work(job):
            return tune(
                found,
                folder,
                options,
                molecules,
                priors,
                progress=job.report,
                cancel=job.cancel_token,
                epochs=job.emit_partial,
            )

        def done(made: TuneResult) -> None:
            finish(ctx, part, key, title, options, made, folder)

        # keep_partial: a fine-tune stopped halfway has still written a model, and a chemist who
        # stops one at epoch 12 of 50 usually wants exactly that model.
        job = ctx.run(
            f"Fine-tuning {self.chosen().label} on {plural(len(molecules), 'molecule')}…",
            work,
            done,
            keep_partial=True,
            counted=True,
        )
        return job


def _stamp(generator: str) -> str:
    return f"{time.strftime('%Y%m%d-%H%M%S')}-{generator}"


def finish(
    ctx: ToolContext,
    part: TunedModels,
    key: str,
    title: str,
    options: TuneOptions,
    made: TuneResult,
    folder,
) -> None:
    """Put the model in the document, and say how the training went."""
    if not made.ok or made.model is None:
        ctx.show_message(f"{title} trained no model; see the run's log for why")
        return
    text = summary(title, made, options)
    part.add(
        new_model(
            key,
            title,
            options,
            made.model,
            folder,
            trained=made.trained,
            held_back=made.held_back,
            epochs=made.epochs,
            best_epoch=made.best_epoch,
            best_loss=made.best_loss,
            size=made.size,
            message=text,
        )
    )
    open_pane(ctx).show_model(key)
    ctx.show_message(text)


def summary(title: str, made: TuneResult, options: TuneOptions) -> str:
    """One line on how the fine-tune went, for the status bar and the pane."""
    where = f"{made.epochs:,} of {options.epochs:,} epochs"
    if made.epochs >= options.epochs:
        where = plural(made.epochs, "epoch")
    text = f"{title}: {where} on {plural(made.trained, 'molecule')}"
    if made.best_epoch:
        text += f", kept epoch {made.best_epoch:,} (loss {made.best_loss:.3f})"
    return text


def open_pane(ctx: ToolContext):
    """The Models pane, opened or raised."""
    from .models_panel import open_models

    return open_models(ctx)
