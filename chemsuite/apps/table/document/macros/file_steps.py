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
"""A macro's Append, Merge and Export: what File ▸ Append…, Merge… and Export do, with the file and
the choices taken from the step."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any

from chemsuite.apps.table.macros.files import APPEND, EXPORT, MERGE
from chemsuite.apps.table.macros.model import MacroError, Step
from chemsuite.apps.table.model.save import EXPORT_DELIMITERS
from chemsuite.apps.table.model.table import Table
from chemsuite.ui.widgets.dialogs import Unfit

from .. import file_actions

if TYPE_CHECKING:
    from ..main_window import MainWindow


def run(
    window: MainWindow, step: Step, names: Mapping[str, str], failed: Callable[[str], object]
) -> None:
    """Start *step*. Raises :class:`MacroError` when it cannot; *failed* is told what is found wrong
    only once the file has been read."""
    path = Path(step.settings["file"])
    if step.kind == EXPORT:
        _export(window, path, step, names)
    elif step.kind == APPEND:
        file_actions.read(window, path, lambda other: file_actions.append_file(window, other, path))
    else:
        assert step.kind == MERGE
        file_actions.read(
            window, path, lambda other: _merge(window, path, other, step, names, failed)
        )


def _merge(
    window: MainWindow,
    path: Path,
    other: Table,
    step: Step,
    names: Mapping[str, str],
    failed: Callable[[str], object],
) -> None:
    settings = {key: value for key, value in step.settings.items() if key != "file"}
    theirs = settings.get("other_column")
    if theirs not in other.column_names:
        failed(f"{path.name} has no column named “{theirs}”.")
        return
    dialog = file_actions.MergeDialog(window, other, path)
    try:
        dialog.apply_capture(settings, names)
        dialog.replay()
    except Unfit as err:
        failed(str(err))
    finally:
        dialog.done(0)
        dialog.deleteLater()


def _export(window: MainWindow, path: Path, step: Step, names: Mapping[str, str]) -> None:
    settings = step.settings
    rows = settings.get("rows")
    if rows not in ("all", "visible", "selected"):
        raise MacroError(f"The settings of “{step.title}” are not readable.")
    oids = file_actions.rows_of(window, rows)
    if oids is not None and not len(oids):
        raise MacroError(f"No rows are {rows}.")
    options: dict[str, Any] = {}
    if "delimiter" in settings:
        options["delimiter"] = settings["delimiter"]
        if options["delimiter"] not in [character for _label, character in EXPORT_DELIMITERS]:
            raise MacroError("The delimiter is not one chemsuite writes.")
    if "header" in settings:
        options["header"] = settings["header"] is True
    for key in ("structure", "name_column"):
        if key in settings:
            options[key] = names.get(settings[key], settings[key])
    file_actions.write(window, path, rows, **options)


__all__ = ["run"]
