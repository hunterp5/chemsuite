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
"""Activity Cliffs (SALI)…: similar compounds with very different activity (the panel is in
:mod:`.sali_panel`)."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import RowsChoice, ToolDialog
from chemsuite.core.table.columns import NUMBER, TEXT, NumberColumn
from chemsuite.core.wording import plural
from chemsuite.plotting.data import numbers
from chemsuite.sar.sali import Cliffs, sali_pairs
from chemsuite.tools.shared.features import FeatureChooser, fingerprint_task, labels
from chemsuite.tools.shared.panels import RerunPanel
from chemsuite.tools.shared.rows import activity_combo, saved_rows

from .sali_panel import SALI_COLUMN, SaliPanel

PARTNER_COLUMN = "Cliff Partner"
NO_GROUPS = "(none)"


class SaliDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Activity Cliffs (SALI)", guide="activity-cliffs-sali")
        self.ctx = ctx
        self.panel: SaliPanel | None = None
        inputs = self.section("Input")
        self.features = FeatureChooser(ctx, numbers_allowed=False, section=inputs)
        self.activity = inputs.row("Activity", activity_combo(ctx))
        self.rows = inputs.row("Rows", RowsChoice(ctx, "shown"))

        method = self.section("Method")
        self.min_similarity = QDoubleSpinBox()
        self.min_similarity.setRange(0.3, 1.0)
        self.min_similarity.setSingleStep(0.05)
        self.min_similarity.setValue(0.6)
        method.row(
            "Min. similarity",
            self.min_similarity,
            help="Only pairs at least this similar are compared. "
            "SALI = |Δ activity| / (1 − similarity).",
        )
        self.skip_identical = QCheckBox("Skip identical fingerprints")
        self.skip_identical.setChecked(True)
        method.row(
            "Identical",
            self.skip_identical,
            help="Salts and stereoisomers share a fingerprint and would divide by zero.",
        )
        more = self.section("More Options", collapsed=True)
        self.groups = QComboBox()
        table = ctx.table
        self.groups.addItems(
            [NO_GROUPS, *(n for n in table.column_names if table.kind(n) in (TEXT, NUMBER))]
        )
        more.row(
            "Separate by",
            self.groups,
            help="Compare only compounds with the same value in this column (an assay, a "
            "target, a species): activities from different groups are not compared.",
        )

        for signal in (self.features.changed, self.activity.currentIndexChanged, self.rows.changed):
            signal.connect(lambda *_: self.refresh())
        self.refresh()

    def problem(self) -> str:
        if not self.activity.currentText():
            return "There is no number column for activity."
        return self.features.problem()

    def verb(self) -> str:
        return f"Find Cliffs in {len(self.rows.oids()):,} Rows"

    def run(self):
        return self.find_cliffs()

    def recipe(self) -> dict:
        """Everything the analysis needs, saved with its panel to rerun it on reopening."""
        groups = self.groups.currentText()
        return {
            "oids": self.rows.oids().tolist(),
            "activity": self.activity.currentText(),
            "structure": self.features.structure.currentText(),
            "fingerprint": self.features.kind.currentData(),
            "metric": self.features.metric.currentData(),
            "min_similarity": self.min_similarity.value(),
            "skip_identical": self.skip_identical.isChecked(),
            "groups": groups if groups != NO_GROUPS else None,
        }

    def find_cliffs(self):
        recipe = self.recipe()
        return _compute(
            self.ctx,
            recipe,
            lambda oids, activity, cliffs, cells: self.finish(
                oids, activity, recipe["activity"], cliffs, recipe, cells
            ),
        )

    def finish(
        self, oids, activity, name: str, cliffs: Cliffs, recipe: dict | None = None, cells=None
    ):
        ctx = self.ctx
        best, partner = cliffs.per_row(len(oids))
        names = labels(ctx, oids)
        partners = [names[p] if p >= 0 else "" for p in partner.tolist()]
        written = ctx.apply_results(
            {
                SALI_COLUMN: (oids, NumberColumn.from_floats(best, 2)),
                PARTNER_COLUMN: (oids, partners),
            },
            label="Activity cliffs",
        )
        if recipe is not None:
            recipe["sali_column"] = written[SALI_COLUMN]
        self.panel = SaliPanel(ctx, oids, activity, name, cliffs, names, recipe, cells)
        ctx.add_panel(self.panel, self.panel.title())
        ctx.show_message(
            f"Scored {plural(len(cliffs), 'similar pair')}; highest SALI per compound in "
            f"“{written[SALI_COLUMN]}”"
        )
        return self.panel


def _compute(ctx: ToolContext, recipe: dict, done):
    """Score the pairs *recipe* describes in the background; then
    ``done(oids, activity, cliffs, cells)`` (*cells*: the structures, for drawing pairs)."""
    oids = np.asarray(recipe["oids"], dtype=np.int64)
    activity = numbers(ctx.table, recipe["activity"], oids)
    threshold, metric = float(recipe["min_similarity"]), recipe["metric"]
    skip_identical = bool(recipe["skip_identical"])
    column = recipe.get("groups")
    groups = ctx.texts(column, oids) if column and column in ctx.table else None
    cells = ctx.structure_inputs(recipe["structure"], oids)
    compute, remember = fingerprint_task(ctx, recipe["structure"], recipe["fingerprint"], oids)

    def work(job):
        fps = compute(job)
        cliffs = sali_pairs(
            fps,
            activity,
            min_similarity=threshold,
            metric=metric,
            skip_identical=skip_identical,
            groups=groups,
            progress=job.report,
            cancel=job.cancel_token,
        )
        return fps, cliffs

    def finished(result) -> None:
        fps, cliffs = result
        remember(fps)
        done(oids, activity, cliffs, cells)

    return ctx.run("Finding activity cliffs…", work, finished)


def restore(ctx: ToolContext, state: dict) -> RerunPanel:
    """Reopen a saved panel: rerun the analysis on the rows it covered (columns stay as they
    were saved)."""
    used = [
        state["activity"],
        state["structure"],
        *([state["groups"]] if state.get("groups") else []),
    ]
    recipe = {**state, "oids": saved_rows(ctx, state, *used)}
    holder = RerunPanel(SaliPanel.tool_id, f"Activity Cliffs: {recipe['activity']}", recipe)
    ctx.add_panel(holder, holder.title())

    def done(oids, activity, cliffs, cells) -> None:
        names = labels(ctx, oids)
        panel = SaliPanel(ctx, oids, activity, recipe["activity"], cliffs, names, recipe, cells)
        holder.fill(panel)

    holder.job = _compute(ctx, recipe, done)
    return holder
