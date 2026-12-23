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
from collections.abc import Iterable, Sequence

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


def follow(recorded: Sequence[str], written: Sequence[str]) -> tuple[dict[str, str], set[str]]:
    """What a step's columns are called this time: ``({recorded: written}, not written)``.

    Columns are matched by name without the number a taken name gets, never by position: a tool
    may write more or fewer columns on another table (one for each R-group). Several of one name
    are matched in order.
    """
    found: dict[str, list[str]] = defaultdict(list)
    for name in written:
        found[base(name)].append(name)
    names: dict[str, str] = {}
    lost: set[str] = set()
    for name in recorded:
        same = found[base(name)]
        if same:
            names[name] = same.pop(0)
        else:
            lost.add(name)
    return names, lost
