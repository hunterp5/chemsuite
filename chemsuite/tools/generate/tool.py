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

"""Design ▸ Generate… and Optimize… (docs/GENERATE_PLAN.md, phases 1 and 3)."""

from __future__ import annotations

from chemsuite.app.document.tools import Tool, ToolContext

CAMPAIGN_TOOL_ID = "generate_campaign"


def _generate(ctx: ToolContext):
    from .dialog import GenerateDialog  # imported on first use: keeps startup fast

    return ctx.show_dialog(GenerateDialog(ctx))


def _optimize(ctx: ToolContext):
    from .optimize_dialog import OptimizeDialog

    return ctx.show_dialog(OptimizeDialog(ctx))


def _campaigns(ctx: ToolContext, state: dict | None = None):
    """Open (or reopen) the Campaign pane. The document's campaigns come back with it."""
    from .campaign_panel import open_campaigns

    return open_campaigns(ctx, state)


TOOLS = (
    Tool(
        id="generate",
        title="Generate…",
        menu=("Design",),
        open=_generate,
        requires=("rdkit",),
        tip="Generate molecules from the chosen structures with a local REINVENT install: "
        "analogs, R-groups on a scaffold, a linker between two warheads, or de novo.",
    ),
    Tool(
        id="optimize",
        title="Optimize…",
        menu=("Design",),
        open=_optimize,
        requires=("rdkit",),
        separator_after=True,
        tip="Train a local REINVENT install to generate molecules that score well on an "
        "objective of chemsuite's own endpoints, and watch the score climb.",
    ),
    Tool(
        id=CAMPAIGN_TOOL_ID,
        title="Campaign",
        menu=("Design",),
        open=_campaigns,
        restore=_campaigns,
        requires=("rdkit",),
        tip="The generative campaigns this document holds, and how each one went.",
    ),
)
