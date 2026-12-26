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
"""The Template menu at the top of a plot's settings: apply, save, rename and delete the user's
plot templates."""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from dataclasses import replace
from typing import TYPE_CHECKING

from PySide6.QtWidgets import QMenu, QPushButton

from chemsuite.apps.table.plotdata.data import number_columns
from chemsuite.apps.table.plotdata.templates import (
    MANY_COLUMNS,
    ONE_COLUMN,
    Template,
    TemplateFolder,
    for_columns_found,
)
from chemsuite.ui.shell.settings_hub import config_folder
from chemsuite.ui.widgets.dialogs import ask

from .dialog_button import out_of_popup

if TYPE_CHECKING:
    from .controls import PlotControls

log = logging.getLogger(__name__)
#: settings of one document: a GTM plot's map is an asset of its own
NOT_KEPT = ("gtm_map", "brushes")


def template_folder() -> TemplateFolder:
    return TemplateFolder(config_folder() / "plot_templates")


def kept_settings(controls: PlotControls) -> dict[str, object]:
    return {key: value for key, value in controls.state().items() if key not in NOT_KEPT}


def apply_settings(controls: PlotControls, settings: Mapping[str, object]) -> None:
    """Set *controls* to a template's *settings*, keeping the plot's own column wherever the table
    has none of the name, or none the setting can use."""
    known = kept_settings(controls)
    given = {key: value for key, value in settings.items() if key in known}
    kind = given.pop("kind", None)
    if isinstance(kind, str) and controls.kind.findData(kind) >= 0:
        controls.set_values({"kind": kind})  # first: it decides which columns are offered
    before = controls.state()
    columns = {key: given.pop(key) for key in ONE_COLUMN if key in given}
    lists = {key: given.pop(key) for key in MANY_COLUMNS if key in given}
    missing = _several(controls, lists, before)
    missing |= _without_a_default(controls, columns)
    controls.set_values({**columns, **lists})
    after = controls.state()
    missing |= {key for key, name in columns.items() if name is not None and after[key] != name}
    controls.set_values(for_columns_found(given, before, missing))
    controls.changed.emit()


def _several(
    controls: PlotControls, lists: dict[str, object], before: Mapping[str, object]
) -> set[str]:
    """Narrow each of *lists* to the table's columns; those with none left keep the plot's own.
    Returns the keys of these."""
    numbers = set(number_columns(controls.table))
    missing = set()
    for key, names in lists.items():
        listed = names if isinstance(names, Sequence) and not isinstance(names, str) else ()
        found = [name for name in listed if isinstance(name, str) and name in numbers]
        if listed and not found:
            missing.add(key)
            found = list(before[key])
        lists[key] = found
    for key, other in (("more_y", "right_y"), ("right_y", "more_y")):
        if key in missing and other not in missing:  # a column is on one axis
            lists[key] = [name for name in lists[key] if name not in lists.get(other, ())]
    return missing


def _without_a_default(controls: PlotControls, columns: dict[str, object]) -> set[str]:
    """Take out of *columns* the names that would put their setting back to its default."""
    missing = set()
    value, replicates = columns.get("gtm_value"), columns.get("replicates")
    if value is not None and controls.gtm_value.findText(str(value)) < 0:
        missing.add("gtm_value")
    if replicates is not None and controls.series.replicates.findData(replicates) < 0:
        missing.add("replicates")
    for key in missing:
        del columns[key]
    return missing


class TemplateButton(QPushButton):
    """Opens the menu of templates for *controls*' plot."""

    def __init__(self, controls: PlotControls) -> None:
        super().__init__("Choose")
        self.setAutoDefault(False)
        self.setToolTip(
            "Settings saved under a name, for any table. Columns are matched by name; where the "
            "table has none of the name, the plot keeps its own column"
        )
        self.plot = controls
        self._menu = QMenu(self)
        self._menu.aboutToShow.connect(self.fill)
        self.setMenu(self._menu)

    def fill(self) -> None:
        """The templates as they are now: another window may have saved one."""
        self._menu.clear()
        found = template_folder().templates()
        for template in found.values():
            action = self._menu.addAction(template.name.replace("&", "&&"))
            action.triggered.connect(
                lambda _on=False, t=template: apply_settings(self.plot, t.settings)
            )
        self._menu.addSeparator()
        self._menu.addAction("Save as Template…", self.save)
        for title, act in (("Rename…", self.rename), ("Delete…", self.delete)):
            self._menu.addAction(title, act).setEnabled(bool(found))

    def save(self) -> None:
        parent = out_of_popup(self)
        folder = template_folder()
        taken = {t.name.casefold() for t in folder.templates().values()}
        name = ask.text(
            parent,
            "Save as Template",
            "Name",
            action=lambda typed: "Replace" if typed.casefold() in taken else "Save",
            help="The name of a template that exists replaces it",
        )
        if name is not None:
            self._write(folder, Template(name, kept_settings(self.plot)), folder.named(name))

    def rename(self) -> None:
        parent = out_of_popup(self)
        folder = template_folder()
        found = folder.templates()
        old = self._choose(found, "Rename Template", "Next")
        if old is None:
            return
        others = {t.name.casefold() for key, t in found.items() if key != old}
        name = ask.text(
            parent,
            "Rename Template",
            "Name",
            found[old].name,
            action="Rename",
            problem=lambda typed: (
                "Another template has this name" if typed.casefold() in others else ""
            ),
        )
        if name is not None:
            self._write(folder, replace(found[old], name=name), old)

    def delete(self) -> None:
        folder = template_folder()
        old = self._choose(folder.templates(), "Delete Template", "Delete")
        if old is None:
            return
        try:
            folder.delete(old)
        except OSError as err:
            log.warning("could not delete the plot template %s: %s", old, err)
            ask.tell(out_of_popup(self), "Delete Template", "The template could not be deleted.")

    def _choose(self, found: Mapping[str, Template], title: str, action: str) -> str | None:
        """The id of the template the user picks."""
        names = {template.name: key for key, template in found.items()}
        name = ask.choose(out_of_popup(self), title, "Template", list(names), action=action)
        return names.get(name) if name is not None else None

    def _write(self, folder: TemplateFolder, template: Template, over: str | None) -> None:
        try:
            folder.save(template, over)
        except OSError as err:
            log.warning("could not save the plot template %s: %s", template.name, err)
            ask.tell(out_of_popup(self), "Save as Template", "The template could not be saved.")
