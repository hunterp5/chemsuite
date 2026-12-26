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
"""A whole drawing as bytes: what a table cell keeps beside its structure, and what the sketcher's
own clipboard carries. Everything the model holds comes back exactly, unlike a molfile (no colors
or bond styles) or an RXN file (no layout or arrow styles).

The bytes are JSON written from the model's own fields, so a field added to the model is kept
without a change here. They come from files and the clipboard, so reading checks each value and
that the drawing holds together; :class:`DrawingError` says it does not.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from dataclasses import MISSING, fields
from enum import Enum
from functools import cache
from types import MappingProxyType
from typing import Any, get_args, get_origin, get_type_hints

from rdkit import Chem

from chemsuite.chem.sketch import annotations, attachments, convert, periodic_table, reaction, style
from chemsuite.chem.sketch.model import (
    ATOM_LIST,
    QUERY_ATOMS,
    RGROUP,
    Arrow,
    Atom,
    Bond,
    Group,
    Plus,
    SGroup,
    Sketch,
)
from chemsuite.core.mols import display_text, mol_from_text
from chemsuite.core.reactions import reaction_from_text, reaction_smiles

VERSION = 1
MAX_BYTES = 20_000_000
MAX_COORDINATE = 1e6  # bond lengths; past this a drawing cannot be shown or measured
#: the model's stores and what each holds (:data:`annotations.KINDS` says what annotations are)
STORES = MappingProxyType({
    "atoms": Atom, "bonds": Bond, "groups": Group, "arrows": Arrow, "pluses": Plus,
    "sgroups": SGroup,
})  # fmt: skip


class DrawingError(ValueError):
    """The bytes are not a drawing this version reads."""


# -- writing ------------------------------------------------------------------------------------


def write(sketch: Sketch) -> bytes:
    """The whole drawing. Values a class has by default are left out."""
    out: dict[str, Any] = {"version": VERSION, "next_id": sketch.next_id}
    for name, store in _stores(sketch).items():
        if store:
            out[name] = [[id_, _plain(item)] for id_, item in store.items()]
    if sketch.annotations:
        names = {kind: name for name, kind in annotations.KINDS.items()}
        out["annotations"] = [
            [id_, names[type(note)], _plain(note)] for id_, note in sketch.annotations.items()
        ]
    return json.dumps(out, ensure_ascii=False, separators=(",", ":")).encode("utf-8")


def _stores(sketch: Sketch) -> dict[str, dict]:
    return {
        "atoms": sketch.atoms, "bonds": sketch.bonds, "groups": sketch.groups,
        "arrows": sketch.arrows, "pluses": sketch.pluses, "sgroups": sketch.sgroups,
    }  # fmt: skip


def _plain(item: Any) -> dict[str, Any]:
    values = vars(item)
    return {f.name: _value(values[f.name]) for f in fields(item) if values[f.name] != f.default}


def _value(value: Any) -> Any:
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, frozenset):
        return sorted(value)
    if isinstance(value, tuple):
        return [_value(v) for v in value]
    return value


# -- reading ------------------------------------------------------------------------------------


def read(data: bytes) -> Sketch:
    """The drawing :func:`write` wrote. Raises :class:`DrawingError` for anything else."""
    if len(data) > MAX_BYTES:
        raise DrawingError("The drawing is too large.")
    try:
        found = json.loads(data)
    except (ValueError, RecursionError) as err:
        raise DrawingError("The drawing is damaged.") from err
    if not isinstance(found, dict) or found.get("version") != VERSION:
        raise DrawingError("The drawing is damaged, or needs a newer chemsuite.")
    sketch = Sketch()
    try:
        sketch.next_id = _whole(found.get("next_id"))
        for name, store in _stores(sketch).items():
            for id_, values in found.get(name, []):
                store[_whole(id_)] = _item(STORES[name], values)
        for id_, kind, values in found.get("annotations", []):
            sketch.annotations[_whole(id_)] = _item(annotations.KINDS[kind], values)
    except (KeyError, TypeError, ValueError) as err:
        raise DrawingError("The drawing is damaged.") from err
    if not _holds_together(sketch):
        raise DrawingError("The drawing is damaged.")
    return sketch


def _whole(value: Any) -> int:
    if type(value) is not int or abs(value) > 2**31:
        raise ValueError(f"not a whole number: {value!r}")
    return value


def _number(value: Any) -> float:
    if type(value) not in (int, float) or not abs(value) <= MAX_COORDINATE:  # NaN fails too
        raise ValueError(f"not a coordinate: {value!r}")
    return float(value)


def _exactly(kind: type) -> Callable[[Any], Any]:
    def check(value: Any) -> Any:
        if type(value) is not kind:
            raise ValueError(f"not a {kind.__name__}: {value!r}")
        return value

    return check


@cache
def _reader(hint: Any) -> Callable[[Any], Any]:
    """What turns a JSON value into a field of this type, or raises ``ValueError``."""
    if hint is int:
        return _whole
    if hint is float:
        return _number
    if hint in (str, bool):
        return _exactly(hint)
    if isinstance(hint, type) and issubclass(hint, Enum):
        return hint
    origin, args = get_origin(hint), get_args(hint)
    if origin is frozenset:
        inside = _reader(args[0])
        return lambda value: frozenset(inside(v) for v in _exactly(list)(value))
    if origin is tuple and args[-1] is Ellipsis:
        inside = _reader(args[0])
        return lambda value: tuple(inside(v) for v in _exactly(list)(value))
    if origin is tuple:
        each = [_reader(a) for a in args]
        return lambda value: tuple(r(v) for r, v in zip(each, _exactly(list)(value), strict=True))
    raise TypeError(f"no reader for {hint!r}")


@cache
def _readers(kind: type) -> dict[str, Callable[[Any], Any]]:
    return {name: _reader(hint) for name, hint in get_type_hints(kind).items()}


def _item(kind: type, values: Any) -> Any:
    readers = _readers(kind)
    needed = {f.name for f in fields(kind) if f.default is MISSING}
    if not isinstance(values, dict) or not needed <= set(values) <= set(readers):
        raise ValueError(f"not a {kind.__name__}")
    return kind(**{name: readers[name](value) for name, value in values.items()})


def _holds_together(sketch: Sketch) -> bool:
    """Whether ids are used once and point at what exists, and symbols and colors are real."""
    ids = [id_ for store in (*_stores(sketch).values(), sketch.annotations) for id_ in store]
    if len(set(ids)) != len(ids) or any(not 0 < id_ < sketch.next_id for id_ in ids):
        return False
    atoms, pairs = set(sketch.atoms), set()
    for atom in sketch.atoms.values():
        known = atom.symbol in (RGROUP, ATOM_LIST) or atom.symbol in QUERY_ATOMS
        if not known and atom.symbol not in _elements():
            return False
        if not set(atom.atom_list) <= _elements():
            return False
    for bond in sketch.bonds.values():
        pair = frozenset((bond.begin, bond.end))
        if len(pair) != 2 or not pair <= atoms or pair in pairs:
            return False
        pairs.add(pair)
    notes = sketch.annotations.values()
    if not all(note.holds() for note in notes) or not attachments.together(sketch):
        return False
    painted = [*sketch.atoms.values(), *sketch.bonds.values(), *sketch.annotations.values()]
    if any(item.color and not style.is_color(item.color) for item in painted):
        return False
    return all(
        g.atoms and g.atoms <= atoms and g.attach in g.atoms for g in sketch.groups.values()
    ) and all(
        g.atoms and g.atoms | g.repeat <= atoms and g.bonds <= set(sketch.bonds)
        for g in sketch.sgroups.values()
    )  # fmt: skip


@cache
def _elements() -> frozenset[str]:
    return frozenset(e.symbol for e in periodic_table.elements())


# -- beside a cell --------------------------------------------------------------------------------


def beside_structure(sketch: Sketch) -> bytes:
    """What a structure cell keeps beside its molecule: the drawing when it has something a
    molecule cannot hold, otherwise nothing."""
    return write(sketch) if style.lost(sketch) else b""


def beside_reaction(sketch: Sketch) -> bytes:
    """What a reaction cell keeps: always the drawing, since a reaction holds neither where its
    parts are drawn nor the kind of its arrow."""
    return b"" if sketch.is_empty() else write(sketch)


def of_structure(data: bytes, mol: Chem.Mol) -> Sketch | None:
    """The drawing kept beside *mol*, or None when it cannot be read or is another molecule:
    the cell's structure always wins."""
    if not data:
        return None
    try:
        sketch = read(data)
        drawn = mol_from_text(convert.to_molblock(sketch))
    except (DrawingError, convert.SketchError):
        return None
    same = drawn is not None and display_text(drawn) == display_text(mol)
    return sketch if same else None


def of_reaction(data: bytes, rxn: Any) -> Sketch | None:
    """As :func:`of_structure`, for a reaction cell."""
    if not data:
        return None
    try:
        sketch = read(data)
        drawn = reaction_from_text(reaction.to_rxn_block(sketch))
    except (DrawingError, convert.SketchError, reaction.ReactionError):
        return None
    same = drawn is not None and reaction_smiles(drawn) == reaction_smiles(rxn)
    return sketch if same else None
