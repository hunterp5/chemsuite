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

"""The viewer in the table's menus: the Protein button, which starts its program."""

from __future__ import annotations

from chemsuite.apps.table.document.tool_api import Tool, ToolContext

from .table_host import LinkedSession, linked_session

TOOL_ID = "protein"


def show_viewer(ctx: ToolContext) -> LinkedSession:
    """Bring the document's viewer forward, or start it."""
    session = linked_session(ctx)
    session.show()
    return session


def reopen(ctx: ToolContext, state: dict) -> LinkedSession:
    """The viewer was open when the document was saved; or (``meet``) a viewer started this
    table and waits for it."""
    session = linked_session(ctx)
    meet = state.get("meet")
    if isinstance(meet, str):
        session.meet(meet)
    else:
        session.show()
    return session


TOOLS = [
    Tool(
        id=TOOL_ID,
        title="Protein Viewer",
        menu=(),
        bar_button="&Protein",
        open=show_viewer,
        restore=reopen,
        requires=("gemmi",),
        shortcut="Ctrl+Shift+R",
        tip="A workspace for macromolecules: open or fetch structures, cartoon and surface, "
        "selections, interactions and ligand pockets",
    ),
]
