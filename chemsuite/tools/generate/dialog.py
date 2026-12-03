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

"""The Generate dialog: pick rows and a generator, run REINVENT, open the molecules."""

from __future__ import annotations

import time

from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QSpinBox

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.settings_hub import settings_hub
from chemsuite.app.widgets.dialogs import RowsChoice, Segmented, ToolDialog
from chemsuite.core.wording import plural
from chemsuite.generate.config import (
    GENERATORS,
    SampleOptions,
    generator_for,
    interpreter,
    ready_problem,
    seed_problem,
)
from chemsuite.generate.priors import priors_folder
from chemsuite.generate.result import Generated
from chemsuite.generate.runner import missing_prior, sample

from .model_row import STOCK, ModelChoice

DEVICES = (("auto", "Automatic"), ("cuda", "GPU"), ("cpu", "CPU"))
STRATEGIES = (("multinomial", "Multinomial"), ("beamsearch", "Beam search"))
OUTPUTS = (("new", "New window"), ("append", "Add to this table"))

GENERATOR_HELP = (
    "Analogs explores around each structure. R-groups grows substituents on a scaffold marked "
    "with two [*] attachment points. Linker joins two warheads separated by a pipe. De novo "
    "needs no input structure at all."
)
STRATEGY_HELP = (
    "Multinomial samples at random and gives varied molecules. Beam search returns the most "
    "likely ones in order, which is reproducible but narrower, and always returns the input "
    "molecule as its own top hit."
)
TEMPERATURE_HELP = (
    "Above 1 samples more adventurously, below 1 more conservatively. Beam search ignores it."
)
DEVICE_HELP = (
    "Automatic uses the GPU when REINVENT's environment has one. A thousand molecules take a "
    "few seconds either way."
)
SEED_HELP = {
    "analogs": "The structures to find analogs of.",
    "rgroups": "The scaffolds to grow R-groups on, each with two [*] attachment points.",
    "linker": "The warhead pairs to link, the two parts separated by a pipe.",
}


class GenerateDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Generate Molecules", guide="generate")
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

        method = self.section("Method")
        self.generator = QComboBox()
        for item in GENERATORS:
            self.generator.addItem(item.label, item.key)
        method.row("Generator", self.generator, help=GENERATOR_HELP)
        self.model = ModelChoice(ctx)
        method.row("Model", self.model, help=STOCK)
        self.per_input = QSpinBox()
        self.per_input.setRange(1, 100_000)
        self.per_input.setValue(100)
        method.row("Molecules", self.per_input, help="Asked of each input structure.")

        more = self.section("More Options", collapsed=True)
        self.strategy = Segmented(STRATEGIES, "multinomial")
        more.row("Sampling", self.strategy, help=STRATEGY_HELP)
        self.temperature = QDoubleSpinBox()
        self.temperature.setRange(0.1, 10.0)
        self.temperature.setDecimals(2)
        self.temperature.setSingleStep(0.1)
        self.temperature.setValue(1.0)
        more.row("Temperature", self.temperature, help=TEMPERATURE_HELP)
        self.device = Segmented(DEVICES, "auto")
        more.row("Run on", self.device, help=DEVICE_HELP)
        self.unique = QCheckBox("Unique molecules only")
        self.unique.setChecked(True)
        more.row("", self.unique, help="Drop a molecule REINVENT generated more than once.")
        self.drop_input = QCheckBox("Drop molecules identical to their input")
        self.drop_input.setChecked(True)
        more.row("", self.drop_input)

        output = self.section("Output")
        self.output = Segmented(OUTPUTS, "new")
        output.row("Results", self.output)

        self.generator.currentIndexChanged.connect(self._follow_generator)
        self.strategy.changed.connect(self._follow_strategy)
        self.model.changed.connect(self.refresh)
        # The button says how many molecules the run asks for, which is the count times
        # the seeds: both have to bring it up to date as they are changed.
        self.per_input.valueChanged.connect(self.refresh)
        self.rows.changed.connect(self.refresh)
        self.remember(
            ctx,
            "generate",
            {
                "generator": self.generator,
                "per_input": self.per_input,
                "strategy": self.strategy,
                "temperature": self.temperature,
                "device": self.device,
                "unique": self.unique,
                "drop_input": self.drop_input,
                "output": self.output,
            },
        )
        self._follow_generator()

    # -- what the chosen generator needs ---------------------------------------------------------
    def chosen(self):
        return generator_for(self.generator.currentData())

    def _follow_generator(self) -> None:
        """De novo takes no input at all; the others name what their seeds are."""
        generator = self.chosen()
        self.inputs.setVisible(generator.seeds > 0)
        self.inputs.set_help(self.structure, SEED_HELP.get(generator.key, ""))
        self.model.set_generator(generator.key)
        self._follow_strategy()

    def _follow_strategy(self) -> None:
        """Only the transformer-style models take a strategy, and beam search ignores
        temperature (phase 0 §4a: REINVENT rejects a config that sets it alongside)."""
        generator = self.chosen()
        self.strategy.setEnabled(generator.strategies)
        beam = generator.strategies and self.strategy.value() == "beamsearch"
        self.temperature.setEnabled(generator.strategies and not beam)
        self.refresh()

    def seeds(self) -> list[str]:
        """The structures to generate from, in row order (blank cells are not seeds)."""
        if self.chosen().seeds == 0:
            return []
        texts = self.ctx.texts(self.structure.currentText(), self.rows.oids())
        return [text.strip() for text in texts if text.strip()]

    def options(self) -> SampleOptions:
        return SampleOptions(
            generator=self.generator.currentData(),
            per_input=self.per_input.value(),
            unique=self.unique.isChecked(),
            randomize=self.chosen().randomizes,
            strategy=self.strategy.value(),
            temperature=self.temperature.value(),
            device=self.device.value(),
            drop_input=self.drop_input.isChecked(),
            model=self.model.value(),
        )

    def problem(self) -> str:
        ready = ready_problem(settings_hub().settings)
        if ready:
            return ready
        chosen = self.model.problem()
        if chosen:
            return chosen
        gap = missing_prior(self.options(), self.priors)
        if gap:
            return gap
        generator = self.chosen()
        if generator.seeds:
            if not self.structure.currentText():
                return "There is no structure column to generate from."
            if not len(self.rows.oids()):
                return "There are no rows to generate from."
        return seed_problem(generator, self.seeds())

    def verb(self) -> str:
        return f"Generate {self.wanted():,} Molecules"

    def wanted(self) -> int:
        """How many molecules the run is asked for, as the button says."""
        if self.chosen().seeds == 0:
            return self.per_input.value()
        return self.per_input.value() * max(1, len(self.seeds()))

    # -- running -----------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        options = self.options()
        seeds = self.seeds()
        found = self.found
        priors = self.priors
        folder = ctx.cache_folder("reinvent") / "runs" / _stamp(options.generator)
        append = self.output.value() == "append"
        title = self.chosen().label

        def work(job):
            # No messages callback: every set_summary in the app is called from the GUI thread,
            # and the run's log file is on disk for anyone who wants the detail. The worker's
            # events still arrive — their job is to keep the request from timing out.
            return sample(
                found,
                folder,
                options,
                seeds,
                priors,
                progress=job.report,
                cancel=job.cancel_token,
            )

        def done(made: Generated) -> None:
            finish(ctx, made, title, append=append)

        # No keep_partial: REINVENT writes its CSV once, when the run ends (``run_sampling.py``
        # opens the file after sampling), so a cancelled sampling run has nothing to keep and
        # saying "partial results kept" would be a lie. Verified against 4.9.34 on 2026-12-01.
        return ctx.run(f"Generating molecules with {title}…", work, done)


def _stamp(generator: str) -> str:
    return f"{time.strftime('%Y%m%d-%H%M%S')}-{generator}"


def finish(ctx: ToolContext, made: Generated, title: str, *, append: bool) -> None:
    """Open the generated molecules as a table, or add them to this one."""
    if not made.count:
        ctx.show_message(f"{title} generated no new molecules; see the run's log for why")
        return
    if append:
        ctx.add_rows(made.columns, f"Generate ({title})", structures=made.structures)
    else:
        from chemsuite.tools.reactions.enumerate import new_table

        from .table import table_of

        ctx.open_table(new_table(table_of(made)), _summary(made, title))
    ctx.show_message(_summary(made, title))


def _summary(made: Generated, title: str) -> str:
    text = f"{title} generated {plural(made.count, 'molecule')}"
    dropped = []
    if made.invalid:
        dropped.append(f"{made.invalid:,} did not parse")
    if made.same_as_input:
        dropped.append(f"{made.same_as_input:,} were the input")
    return text + (f"; {', '.join(dropped)}" if dropped else "")
