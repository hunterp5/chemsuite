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
"""The table edits a macro can hold: read from what the undo history kept of one, and made again.

A step is read from the edit's own operations, so it does not matter which menu, shortcut or
dialog made it. An edit that belongs to one table (typed cells, hand-picked rows) gives None.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from typing import Any

import numpy as np

from chemsuite.apps.table.model.table import NUMBER, Table
from chemsuite.apps.table.model.table.columns import Column
from chemsuite.apps.table.model.table.history import (
    DeleteRows,
    DuplicateColumn,
    RemoveColumn,
    RenameColumn,
    ReplaceColumn,
    SetStyle,
)
from chemsuite.apps.table.model.table.style import ColourRule
from chemsuite.core.history import Command, Op

from .model import ANY, MacroError, Step

RENAME = "column.rename"
DELETE = "column.delete"
DUPLICATE = "column.duplicate"
CONVERT = "column.convert"
LOG10 = "column.log10"
PRECISION = "column.precision"
COLOR = "column.color"
SMILES = "column.smiles"
SORT = "rows.sort"
DELETE_SHOWN = "rows.delete_shown"


# -- reading an edit ------------------------------------------------------------------------------
def step_of(command: Command, table: Table, shown: np.ndarray | None) -> Step | None:
    """The step that makes *command*'s edit again, or None. *table* is as the edit left it, and
    *shown* the rows its filters showed before (None: nothing was filtered)."""
    ops = command.ops
    removed = [op for op in ops if isinstance(op, RemoveColumn)]
    if removed and len(removed) == len(ops):
        names = [op.name for op in reversed(removed)]  # they are removed right to left
        title = f"Delete {names[0]}" if len(names) == 1 else f"Delete {len(names)} Columns"
        return Step(DELETE, title, {"columns": names}, dict.fromkeys(names, ANY))
    return _single(ops[0], table, shown) if len(ops) == 1 else None


def _single(op: Op, table: Table, shown: np.ndarray | None) -> Step | None:
    if isinstance(op, RenameColumn):
        settings = {"column": op.old, "name": op.new}
        inputs = {op.old: table.kind(op.new)}
        return Step(RENAME, f"Rename {op.old}", settings, inputs, (op.new,))
    if isinstance(op, DuplicateColumn):
        settings = {"column": op.source, "name": op.name}
        inputs = {op.source: op.column.kind}
        return Step(DUPLICATE, f"Duplicate {op.source}", settings, inputs, (op.name,))
    if isinstance(op, ReplaceColumn):
        return _replaced(op)
    if isinstance(op, SetStyle):
        return _styled(op, table.kind(op.name))
    if not isinstance(op, DeleteRows) or shown is None:
        return None
    every = np.array_equal(np.sort(shown), np.sort(op.oids))
    return Step(DELETE_SHOWN, "Delete Shown Rows", {}, {}) if every else None


def _replaced(op: ReplaceColumn) -> Step | None:
    name, old, new = op.name, op.old, op.new
    if old.kind != new.kind:
        # "written" as well, so that a later step may ask for the new kind
        settings = {"column": name, "kind": new.kind, "force": _blanks(new) > _blanks(old)}
        title = f"Convert {name} to {new.kind.capitalize()}"
        return Step(CONVERT, title, settings, {name: ANY}, (name,))
    if old.style.log10 != new.style.log10:
        on = new.style.log10
        title = f"Logarithmic {name}" if on else f"Undo Logarithmic {name}"
        return Step(LOG10, title, {"column": name, "on": on}, {name: NUMBER})
    return None


def _blanks(column: Column) -> int:
    return int(np.count_nonzero(column.blank_mask()))


def _styled(op: SetStyle, kind: str) -> Step | None:
    """A change to one of the three things a style holds; each has its own menu entry."""
    name, old, new = op.name, op.old, op.new
    if new == old.with_(precision=new.precision, number_format=new.number_format):
        settings = {"column": name, "precision": new.precision, "format": new.number_format}
        return Step(PRECISION, f"Precision of {name}", settings, {name: kind})
    if new == old.with_(colour=new.colour):
        color = None if new.colour is None else new.colour.to_json()
        # a color for each value suits any column; a gradient needs its numbers
        needs = kind if new.colour is not None and new.colour.numeric else ANY
        return Step(COLOR, f"Color {name}", {"column": name, "color": color}, {name: needs})
    if new == old.with_(as_text=new.as_text):
        title = f"Show {name} as {'SMILES' if new.as_text else 'Drawings'}"
        return Step(SMILES, title, {"column": name, "on": new.as_text}, {name: kind})
    return None


def sort_step(table: Table) -> Step:
    """The table's sort order as a step."""
    keys = table.sort_keys
    title = f"Sort by {', '.join(name for name, _asc in keys)}" if keys else "Clear Sort"
    settings = {"keys": [[name, ascending] for name, ascending in keys]}
    return Step(SORT, title, settings, dict.fromkeys((name for name, _asc in keys), ANY))


# -- making it again ------------------------------------------------------------------------------
def apply(table: Table, step: Step, names: Mapping[str, str]) -> dict[str, str]:
    """Make *step*'s edit on *table*, *names* giving the columns called otherwise here. Returns
    what the columns it writes are called ({recorded: here}); raises :class:`MacroError`."""
    make = _MAKE.get(step.kind)
    if make is None:
        raise MacroError("This version of chemsuite has no such step.")
    try:
        return make(table, step.settings, names)
    except (KeyError, TypeError):  # settings missing, or of another type: an edited file
        raise MacroError(f"The settings of “{step.title}” are not readable.") from None


def _text(settings: Mapping[str, Any], key: str) -> str:
    value = settings[key]
    if not isinstance(value, str) or not value:
        raise TypeError(key)
    return value


def _flag(settings: Mapping[str, Any], key: str) -> bool:
    value = settings[key]
    if not isinstance(value, bool):
        raise TypeError(key)
    return value


def _here(settings: Mapping[str, Any], names: Mapping[str, str]) -> str:
    name = _text(settings, "column")
    return names.get(name, name)


def _rename(table: Table, settings: Mapping[str, Any], names: Mapping[str, str]) -> dict[str, str]:
    here, wanted = _here(settings, names), _text(settings, "name")
    new = here if here == wanted else table.unique_name(wanted)
    table.rename_column(here, new)
    return {wanted: new}


def _delete(table: Table, settings: Mapping[str, Any], names: Mapping[str, str]) -> dict[str, str]:
    table.remove_columns([names.get(name, name) for name in settings["columns"]])
    return {}


def _duplicate(
    table: Table, settings: Mapping[str, Any], names: Mapping[str, str]
) -> dict[str, str]:
    wanted = _text(settings, "name")
    new = table.unique_name(wanted)
    return {wanted: table.duplicate_column(_here(settings, names), new)}


def _convert(table: Table, settings: Mapping[str, Any], names: Mapping[str, str]) -> dict[str, str]:
    here, kind = _here(settings, names), _text(settings, "kind")
    try:
        table.convert_column(here, kind, force=_flag(settings, "force"))
    except ValueError:
        raise MacroError(f"“{here}” has values that are not plain numbers.") from None
    return {_text(settings, "column"): here}


def _log10(table: Table, settings: Mapping[str, Any], names: Mapping[str, str]) -> dict[str, str]:
    here = _here(settings, names)
    try:
        table.set_log10(here, _flag(settings, "on"))
    except ValueError:
        raise MacroError(f"log₁₀ needs numbers above zero in all of “{here}”.") from None
    return {}


def _precision(
    table: Table, settings: Mapping[str, Any], names: Mapping[str, str]
) -> dict[str, str]:
    here = _here(settings, names)
    style = table.column(here).style
    try:
        style = style.with_(precision=settings["precision"], number_format=settings["format"])
    except ValueError:
        raise MacroError(f"The number format for “{here}” is not one chemsuite has.") from None
    table.set_style(here, style, label=f"Number format of {here}")
    return {}


def _color(table: Table, settings: Mapping[str, Any], names: Mapping[str, str]) -> dict[str, str]:
    here, color = _here(settings, names), settings["color"]
    if color is not None and not isinstance(color, dict):
        raise TypeError("color")
    try:
        rule = None if color is None else ColourRule.from_json(color)
    except ValueError:
        raise MacroError(f"The colors for “{here}” are not readable.") from None
    table.set_style(here, table.column(here).style.with_(colour=rule), label=f"Color {here}")
    return {}


def _smiles(table: Table, settings: Mapping[str, Any], names: Mapping[str, str]) -> dict[str, str]:
    here, on = _here(settings, names), _flag(settings, "on")
    label = f"Show {here} as {'SMILES' if on else 'drawings'}"
    table.set_style(here, table.column(here).style.with_(as_text=on), label=label)
    return {}


def _sort(table: Table, settings: Mapping[str, Any], names: Mapping[str, str]) -> dict[str, str]:
    try:
        keys = [(names.get(name, name), bool(ascending)) for name, ascending in settings["keys"]]
        table.set_sort(keys)
    except ValueError:
        raise MacroError("The table cannot be sorted by a structure or reaction column.") from None
    return {}


def _delete_shown(
    table: Table, _settings: Mapping[str, Any], _names: Mapping[str, str]
) -> dict[str, str]:
    if not table.filters:
        raise MacroError("No filter is on, so this would delete every row.")
    table.remove_rows(table.visible_oids(), label="Delete shown rows")
    return {}


_MAKE: dict[str, Callable[[Table, Mapping[str, Any], Mapping[str, str]], dict[str, str]]] = {
    RENAME: _rename,
    DELETE: _delete,
    DUPLICATE: _duplicate,
    CONVERT: _convert,
    LOG10: _log10,
    PRECISION: _precision,
    COLOR: _color,
    SMILES: _smiles,
    SORT: _sort,
    DELETE_SHOWN: _delete_shown,
}
KINDS = frozenset(_MAKE)

__all__ = ["DELETE_SHOWN", "KINDS", "SORT", "apply", "sort_step", "step_of"]
