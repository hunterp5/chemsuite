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
"""Which columns a macro needs, and what they are called on the table it runs on."""

from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import Any

from .model import ANY, Step

_NUMBER = re.compile(r" \(\d+\)$")


def base(name: str) -> str:
    """*name* without the " (2)" a taken name is given."""
    return _NUMBER.sub("", name)


def needed(steps: Iterable[Step]) -> dict[str, str]:
    """``{column: kind}`` the table must have before the steps run: what they use that no
    earlier step writes. Steps turned off neither need nor write anything. A column one step
    takes as any kind and a later one as a number must be a number."""
    wanted: dict[str, str] = {}
    written: set[str] = set()
    for step in steps:
        if not step.enabled:
            continue
        for name, kind in step.inputs.items():
            if name not in written and wanted.get(name, ANY) == ANY:
                wanted[name] = kind
        written.update(step.outputs)
    return wanted


def misplaced(steps: Sequence[Step]) -> dict[int, dict[str, int]]:
    """``{step: {column: its maker}}`` for the steps that use a column no earlier step writes but
    another would: one that comes later, or is turned off. (A step that uses the column itself,
    to convert it, is not its maker.)"""
    found: dict[int, dict[str, int]] = {}
    written: set[str] = set()
    for at, step in enumerate(steps):
        if not step.enabled:
            continue
        for name in step.inputs:
            makers = [i for i, s in enumerate(steps) if name in s.outputs and name not in s.inputs]
            if name not in written and makers:
                later = [i for i in makers if steps[i].enabled]
                found.setdefault(at, {})[name] = (later or makers)[0]
        written.update(step.outputs)
    return found


def renamed_outputs(step: Step, settings: Mapping[str, Any]) -> dict[str, str]:
    """*step*'s ``called`` once its settings are *settings* (only those that do not name columns it
    uses): a setting that was an output's name is still that output's."""
    called = dict(step.called)
    before = dict(_texts(step.settings))
    for where, name in _texts(settings):
        old = before.get(where, "")
        if not old or not name or name == old:
            continue
        same = [o for o in step.outputs if base(called.get(o, o)) == base(old)]
        if len(same) == 1:
            called[same[0]] = name
    return called


def _texts(value: Any, where: tuple[Any, ...] = ()) -> Iterator[tuple[tuple[Any, ...], str]]:
    """Every text in *value*, with where it is."""
    if isinstance(value, str):
        yield where, value
    elif isinstance(value, Mapping):
        for key, item in value.items():
            yield from _texts(item, (*where, key))
    elif isinstance(value, (list, tuple)):
        for at, item in enumerate(value):
            yield from _texts(item, (*where, at))


def follow(
    recorded: Sequence[str],
    written: Sequence[str],
    called: Mapping[str, str] | None = None,
    inputs: Mapping[str, str] | None = None,
) -> tuple[dict[str, str], set[str]]:
    """What a step's columns are called this time: ``({recorded: written}, not written)``.

    Columns are matched by name without the number a taken name gets, never by position: a tool
    may write more or fewer columns on another table (one for each R-group). Several of one name
    are matched in order. *called* has the new names of columns renamed since the recording.
    One named after a column the step uses (“Structure (Standardized)”) is found under that
    column's name here, which *inputs* gives.
    """
    found: dict[str, list[str]] = defaultdict(list)
    for name in written:
        found[base(name)].append(name)
    names: dict[str, str] = {}
    lost: set[str] = set()
    for name in recorded:
        same = found[base((called or {}).get(name, name))]
        if same:
            names[name] = same.pop(0)
        else:
            lost.add(name)
    for name in [n for n in recorded if n in lost]:
        for old, here in (inputs or {}).items():
            same = found[base((called or {}).get(name, name).replace(old, here))]
            if old != here and old in name and same:
                names[name] = same.pop(0)
                lost.remove(name)
                break
    return names, lost
