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

"""Chemistry ▸ Sketcher: a blank sketcher with File and Edit menus; File ▸ Add to Table appends
the drawing as a new row and leaves the window open."""

from __future__ import annotations

from chemsuite.apps.table.document.tool_api import Tool, ToolContext


def _open(ctx: ToolContext):
    from chemsuite.ui.sketcher import SketcherDialog

    dialog = SketcherDialog(
        "", "Sketcher", ctx.parent, ok_text="Add to Table", keep_open=True, keeps_drawing=True
    )

    def added() -> None:
        if dialog.molblock and ctx.add_compound(dialog.molblock, dialog.drawing) is not None:
            ctx.show_message("Added the drawing as a new row")

    dialog.submitted.connect(added)
    ctx.show_dialog(dialog)
    return dialog


TOOL = Tool(
    id="sketcher",
    title="Sketcher…",
    menu=("Chemistry",),
    open=_open,
    requires=("rdkit",),
    tip="Draw a structure and add it to the table as a new row.",
)
