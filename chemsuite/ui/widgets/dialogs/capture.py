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
"""What a dialog was run with, as plain JSON, and putting it back: what a macro's step keeps.

A dialog names its settings once with ``ToolDialog.recordable``, each a widget (its value, as
:mod:`.memory` reads it) or a :class:`Field` for anything else. A setting that names columns says
which, so a macro can run on a table where they are called something else. Unlike a remembered
dialog, which skips what no longer fits, a step that cannot be put back exactly is refused
(:class:`Unfit`): it would calculate something other than what was recorded.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

from PySide6.QtWidgets import QComboBox, QWidget


class Unfit(ValueError):
    """Why a step cannot run here, in words for the user."""


def _always() -> bool:
    return True


def _no_columns(_value: Any) -> list[str]:
    return []


def _unchanged(value: Any, _names: Mapping[str, str]) -> Any:
    return value


@dataclass(frozen=True)
class Field:
    """One setting. ``columns`` lists the columns a value names and ``rename`` gives the value
    with other names for them. A setting that is not ``used`` as the others stand (the structure
    column while comparing number columns) is left out."""

    read: Callable[[], Any]
    write: Callable[[Any], object]
    columns: Callable[[Any], list[str]] = _no_columns
    rename: Callable[[Any, Mapping[str, str]], Any] = _unchanged
    used: Callable[[], bool] = _always


@dataclass(frozen=True)
class Captured:
    """A dialog's settings, and the columns they name (each once, in order)."""

    settings: dict[str, Any]
    columns: tuple[str, ...]


def widget_field(widget: QWidget) -> Field:
    from .memory import set_value, value_of

    return Field(lambda: value_of(widget), lambda value: set_value(widget, value))


def column_field(box: QComboBox, used: Callable[[], bool] = _always) -> Field:
    """A combo box of column names."""

    def write(name: Any) -> None:
        index = box.findText(name) if isinstance(name, str) else -1
        if index >= 0:
            box.setCurrentIndex(index)

    return Field(
        box.currentText,
        write,
        lambda name: [name] if name else [],
        lambda name, names: names.get(name, name),
        used,
    )


def columns_field(
    read: Callable[[], list[str]],
    write: Callable[[list[str]], object],
    used: Callable[[], bool] = _always,
) -> Field:
    """A list of column names (ticked ones)."""
    return Field(
        read,
        write,
        list,
        lambda chosen, names: [names.get(name, name) for name in chosen],
        used,
    )


__all__ = [
    "Captured",
    "Field",
    "Unfit",
    "column_field",
    "columns_field",
    "widget_field",
]
