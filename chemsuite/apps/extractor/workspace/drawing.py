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

"""A sketcher drawing as JSON, whole: it reopens exactly as it was drawn, which no molfile or
ChemDraw file promises."""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import fields
from enum import Enum
from typing import Any

from chemsuite.chem.sketch.model import (
    Arrow,
    ArrowKind,
    Atom,
    Bond,
    Group,
    Look,
    Order,
    Plus,
    SGroup,
    Sketch,
    Stereo,
)

#: how the values that JSON has no kind for are read back, by class and field
_READ: dict[type, dict[str, Callable[[Any], Any]]] = {
    Atom: {"atom_list": tuple},
    Bond: {"order": Order, "stereo": Stereo, "look": Look},
    Group: {"atoms": frozenset},
    SGroup: {"atoms": frozenset, "bonds": frozenset, "repeat": frozenset,
             "props": lambda pairs: tuple((str(name), str(value)) for name, value in pairs)},
    Arrow: {"kind": ArrowKind},
    Plus: {},
}  # fmt: skip


def to_plain(sketch: Sketch) -> dict:
    """What :func:`json.dumps` can write of *sketch*, without the values that are the usual ones."""
    held = {"next_id": sketch.next_id}
    parts = {"atoms": sketch.atoms, "bonds": sketch.bonds, "groups": sketch.groups,
             "arrows": sketch.arrows, "pluses": sketch.pluses, "sgroups": sketch.sgroups,
             }  # fmt: skip
    for name, items in parts.items():
        if items:
            held[name] = [[number, _values(item)] for number, item in items.items()]
    return held


def _values(item: object) -> dict:
    values = vars(item)
    return {f.name: _plain(values[f.name]) for f in fields(item) if values[f.name] != f.default}


def _plain(value: object) -> object:
    if isinstance(value, Enum):
        return value.value
    return sorted(value) if isinstance(value, frozenset) else value


def from_plain(held: dict) -> Sketch:
    """The drawing :func:`to_plain` was given. Raises ValueError, KeyError or TypeError when it
    is none: files are not trusted."""

    def items(name: str, kind: type) -> dict[int, Any]:
        return {_number(n): _item(kind, values) for n, values in held.get(name, ())}

    made = Sketch(items("atoms", Atom), items("bonds", Bond), _number(held["next_id"]),
                  items("groups", Group), items("arrows", Arrow), items("pluses", Plus),
                  items("sgroups", SGroup))  # fmt: skip
    for bond in made.bonds.values():
        _known((bond.begin, bond.end), made.atoms)
    for group in made.groups.values():
        _known((*group.atoms, group.attach), made.atoms)
    for sgroup in made.sgroups.values():
        _known((*sgroup.atoms, *sgroup.repeat), made.atoms)
        _known(sgroup.bonds, made.bonds)
    used = [n for part in (made.atoms, made.bonds, made.groups, made.arrows, made.pluses,
                           made.sgroups) for n in part]  # fmt: skip
    if used and made.next_id <= max(used):
        raise ValueError("a drawing that would use a number twice")
    return made


def _item(kind: type, values: dict) -> Any:
    read = _READ[kind]
    item = kind(**{name: read[name](v) if name in read else v for name, v in values.items()})
    if kind in (Atom, Plus):
        float(item.x), float(item.y)
    return item


def _number(value: object) -> int:
    if not isinstance(value, int):
        raise TypeError(f"not a number of an atom or bond: {value!r}")
    return value


def _known(numbers: Iterable[int], among: dict) -> None:
    if any(number not in among for number in numbers):
        raise ValueError("a drawing that refers to what it does not have")
