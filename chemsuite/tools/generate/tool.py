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

"""Design ▸ Generate… (docs/GENERATE_PLAN.md, phase 1)."""

from __future__ import annotations

from chemsuite.app.document.tools import Tool, ToolContext


def _generate(ctx: ToolContext):
    from .dialog import GenerateDialog  # imported on first use: keeps startup fast

    return ctx.show_dialog(GenerateDialog(ctx))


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
)
