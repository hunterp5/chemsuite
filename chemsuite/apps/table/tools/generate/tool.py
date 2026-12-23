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

"""Chemistry ▸ Design ▸ Generate…, Optimize… and Fine-tune… (docs/GENERATE_PLAN.md, phases 1, 3
and 4)."""

from __future__ import annotations

from chemsuite.apps.table.document.tool_api import Tool, ToolContext

CAMPAIGN_TOOL_ID = "generate_campaign"
MODELS_TOOL_ID = "generate_models"


def _generate(ctx: ToolContext):
    from .dialog import GenerateDialog  # imported on first use: keeps startup fast

    return ctx.show_dialog(GenerateDialog(ctx))


def _optimize(ctx: ToolContext):
    from .optimize_dialog import OptimizeDialog

    return ctx.show_dialog(OptimizeDialog(ctx))


def _tune(ctx: ToolContext):
    from .tune_dialog import TuneDialog

    return ctx.show_dialog(TuneDialog(ctx))


def _models(ctx: ToolContext, state: dict | None = None):
    """Open (or reopen) the Models pane. The document's fine-tuned models come back with it."""
    from .models_panel import open_models

    return open_models(ctx, state)


def _campaigns(ctx: ToolContext, state: dict | None = None):
    """Open (or reopen) the Campaign pane. The document's campaigns come back with it."""
    from .campaign_panel import open_campaigns

    return open_campaigns(ctx, state)


TOOLS = (
    Tool(
        id="generate",
        title="Generate…",
        menu=("Chemistry", "Design"),
        open=_generate,
        requires=("rdkit",),
        tip="Generate molecules from the chosen structures with a local REINVENT install: "
        "analogs, R-groups on a scaffold, a linker between two warheads, or de novo.",
    ),
    Tool(
        id="optimize",
        title="Optimize…",
        menu=("Chemistry", "Design"),
        open=_optimize,
        requires=("rdkit",),
        tip="Train a local REINVENT install to generate molecules that score well on an "
        "objective of chemsuite's own endpoints, and watch the score climb.",
    ),
    Tool(
        id="fine_tune",
        title="Fine-tune…",
        menu=("Chemistry", "Design"),
        open=_tune,
        requires=("rdkit",),
        separator_after=True,
        tip="Teach a generator the chosen molecules, and keep the model it learns for "
        "Generate and Optimize.",
    ),
    Tool(
        id=CAMPAIGN_TOOL_ID,
        title="Campaign",
        menu=("Chemistry", "Design"),
        open=_campaigns,
        restore=_campaigns,
        requires=("rdkit",),
        tip="The generative campaigns this document holds, and how each one went.",
    ),
    Tool(
        id=MODELS_TOOL_ID,
        title="Models",
        menu=("Chemistry", "Design"),
        open=_models,
        restore=_models,
        requires=("rdkit",),
        tip="The generators this document has fine-tuned, and what each one learned.",
    ),
)
