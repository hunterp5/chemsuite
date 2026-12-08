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
"""The command registry: scopes decide which shortcuts clash."""

from __future__ import annotations

import pytest

from chemsuite.app.shell import commands
from chemsuite.app.shell.commands import GLOBAL, TABLE, VIEWER, conflicts, register


@pytest.fixture
def scoped(qapp):
    ids = {"t.save": TABLE, "t.other": TABLE, "v.save": VIEWER, "g.help": GLOBAL}
    for command_id, scope in ids.items():
        register(command_id, command_id, "Test", scope=scope)
    yield
    for command_id in ids:
        commands._commands.pop(command_id, None)


def test_the_same_shortcut_in_two_windows_is_no_clash(scoped) -> None:
    assert conflicts({"t.save": ["Ctrl+S"], "v.save": ["Ctrl+S"]}) == {}


def test_a_shortcut_clashes_within_a_window(scoped) -> None:
    assert conflicts({"t.save": ["Ctrl+S"], "t.other": ["Ctrl+S"]}) == {
        "Ctrl+S": ["t.save", "t.other"]
    }


def test_a_global_command_clashes_with_every_window(scoped) -> None:
    shortcuts = {"t.save": ["F1"], "v.save": ["F1"], "g.help": ["F1"]}
    assert conflicts(shortcuts) == {"F1": ["t.save", "v.save", "g.help"]}
