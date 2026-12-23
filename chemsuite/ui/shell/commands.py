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
"""Every menu command by a stable id, so its keyboard shortcut can be changed in Settings.

Windows register each command once (id, title, menu, default shortcuts); the user's overrides
live in ``Settings.shortcuts`` and replace a command's defaults entirely (an empty list removes
its shortcut). Shortcuts are stored in Qt's portable text form ("Ctrl+Shift+D"), which Qt shows
as ⌘⇧D on macOS.

Each command has a *scope*: the window it works in (``TABLE``, ``VIEWER``) or ``GLOBAL`` for one
that works everywhere. Ctrl+S may save the table in one window and the session in the viewer:
only commands whose scopes meet can clash.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass

from PySide6.QtGui import QAction, QKeySequence

from chemsuite.core.settings import Settings

Portable = QKeySequence.SequenceFormat.PortableText
TABLE, VIEWER, GLOBAL = "table", "viewer", "global"


@dataclass(frozen=True)
class Command:
    id: str
    title: str
    menu: str  # where it lives, e.g. "Analyze ▸ SAR"
    defaults: tuple[str, ...] = ()
    scope: str = TABLE  # the window it works in, or GLOBAL


_commands: dict[str, Command] = {}


def portable(sequences: Iterable[QKeySequence | QKeySequence.StandardKey | str]) -> tuple[str, ...]:
    out: list[str] = []
    for item in sequences:
        if isinstance(item, QKeySequence.StandardKey):
            keys = QKeySequence.keyBindings(item)
        else:
            keys = [QKeySequence(item)]
        for key in keys:
            text = key.toString(Portable)
            if text and text not in out:
                out.append(text)
    return tuple(out)


def register(command_id: str, title: str, menu: str, defaults=(), scope: str = TABLE) -> Command:
    command = Command(
        command_id, title.replace("&", ""), menu.replace("&", ""), portable(defaults), scope
    )
    _commands[command_id] = command
    return command


def unregister(command_id: str) -> None:
    """Forget a command that is gone (a deleted macro)."""
    _commands.pop(command_id, None)


def commands() -> list[Command]:
    return sorted(_commands.values(), key=lambda c: (c.menu, c.title))


def command(command_id: str) -> Command | None:
    return _commands.get(command_id)


def shortcuts_for(command_id: str, settings: Settings) -> list[str]:
    if command_id in settings.shortcuts:
        return list(settings.shortcuts[command_id])
    known = _commands.get(command_id)
    return list(known.defaults) if known else []


def apply_shortcuts(actions: Mapping[str, QAction], settings: Settings) -> None:
    for command_id, action in actions.items():
        action.setShortcuts([QKeySequence(s) for s in shortcuts_for(command_id, settings)])


def scope_of(command_id: str) -> str:
    known = _commands.get(command_id)
    return known.scope if known else TABLE


def _meet(a: str, b: str) -> bool:
    return a == b or GLOBAL in (a, b)


def conflicts(shortcuts: Mapping[str, list[str]]) -> dict[str, list[str]]:
    """``{sequence: [command ids]}`` for every sequence bound to more than one command whose
    scopes meet (the same window's, or a global one)."""
    owners: dict[str, list[str]] = defaultdict(list)
    for command_id, sequences in shortcuts.items():
        for sequence in sequences:
            owners[QKeySequence(sequence).toString(Portable)].append(command_id)
    clashes: dict[str, list[str]] = {}
    for seq, ids in owners.items():
        scopes = {i: scope_of(i) for i in ids}
        clashing = [i for i in ids if any(j != i and _meet(scopes[i], scopes[j]) for j in ids)]
        if seq and clashing:
            clashes[seq] = clashing
    return clashes


def all_shortcuts(settings: Settings) -> dict[str, list[str]]:
    return {c.id: shortcuts_for(c.id, settings) for c in commands()}
