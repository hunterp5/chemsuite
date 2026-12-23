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
"""Every tool dialog a macro can record puts its settings back exactly (docs/MACRO_PLAN.md, M2)."""

from __future__ import annotations

import pytest

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table import Table
from tests.gui import gui

from .test_macros import SMILES, show

pytestmark = gui

REACTION = ["CC(=O)O.NC>>CC(=O)NC"] * len(SMILES)


def a_wide_table() -> Table:
    """One table with a column of every kind the tools ask for."""
    table = Table()
    table.add_rows(
        {
            "Structure": SMILES,
            "Structure 3D": SMILES,
            "Reaction": REACTION,
            "pIC50": [str(5 + i / 4) for i in range(len(SMILES))],
            "Label": [f"CS-{i}" for i in range(len(SMILES))],
            "BRICS 1": ["[16*]c1ccccc1"] * len(SMILES),
        },
        undoable=False,
    )
    for name in ("Structure", "Structure 3D", "BRICS 1"):
        table.convert_column(name, "structure")
    table.convert_column("Reaction", "reaction")
    table.convert_column("pIC50", "number")
    table.history.mark_clean()
    return table


#: dialogs that have nothing to capture until something is added
PREPARE = {"mpo": lambda dialog: dialog.add_property()}


def a_dialog(window, tool, qtbot):
    """A tool's dialog, built unshown and filled in far enough to have settings."""
    dialog = tool.dialog(ToolContext(window))
    qtbot.addWidget(dialog)
    prepare = PREPARE.get(tool.id)
    if prepare is not None:
        prepare(dialog)
    return dialog


def recordable_tools() -> dict:
    from chemsuite.apps.table.document.main_window import registered_tools

    return {tool.id: tool for tool in registered_tools() if tool.dialog is not None}


@pytest.fixture
def wide(window):
    show(window, a_wide_table())
    return window


@pytest.mark.parametrize("tool_id", sorted(recordable_tools()))
def test_a_dialogs_settings_go_back_exactly(wide, qtbot, tool_id) -> None:
    """Build it, capture, put that into another of the same, and capture again."""
    tool = recordable_tools()[tool_id]
    dialog = a_dialog(wide, tool, qtbot)
    assert dialog.recorded, f"{tool_id} has no recordable settings"
    found = dialog.capture()
    assert all(name in wide.workspace.table for name in found.columns)
    again = a_dialog(wide, tool, qtbot)
    again.apply_capture(found.settings)
    assert again.capture() == found


@pytest.mark.parametrize("tool_id", sorted(recordable_tools()))
def test_a_dialog_opens_the_same_after_a_replay(wide, qtbot, tool_id) -> None:
    """Building a dialog and putting a step's settings in never changes what the dialog opens
    with next: only a user's own OK does (keep_settings)."""
    tool = recordable_tools()[tool_id]
    first = a_dialog(wide, tool, qtbot)
    opening = first.capture()
    second = a_dialog(wide, tool, qtbot)
    second.apply_capture(opening.settings)
    third = a_dialog(wide, tool, qtbot)
    assert third.capture() == opening
