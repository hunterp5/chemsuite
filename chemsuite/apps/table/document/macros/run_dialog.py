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
"""What a macro asks before it runs: which of this table's columns stand for the ones it needs."""

from __future__ import annotations

from collections.abc import Callable, Mapping

from PySide6.QtWidgets import QComboBox, QWidget

from chemsuite.apps.table.macros.columns import needed
from chemsuite.apps.table.macros.model import ANY, Macro
from chemsuite.apps.table.model.table import Table
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import ToolDialog


def missing(macro: Macro, table: Table) -> dict[str, str]:
    """``{column: kind}`` the macro needs and *table* does not have as that kind."""
    return {
        name: kind
        for name, kind in needed(macro.steps).items()
        if name not in table or kind not in (ANY, table.kind(name))
    }


def _kind(kind: str) -> str:
    """*kind* before the word "column"."""
    return "" if kind == ANY else f"{kind} "


class RunMacroDialog(ToolDialog):
    """One row for each *wanted* column (name to kind); *start* gets the columns chosen."""

    def __init__(
        self,
        parent: QWidget,
        macro: Macro,
        wanted: Mapping[str, str],
        table: Table,
        start: Callable[[dict[str, str]], object],
    ) -> None:
        super().__init__(parent, f"Run {macro.name}", guide="macros")
        self.macro = macro
        self.wanted = dict(wanted)
        self._start = start
        section = self.section("Columns")
        self.boxes: dict[str, QComboBox] = {}
        for name, kind in self.wanted.items():
            box = QComboBox()
            box.setPlaceholderText("Choose a column")
            box.addItems([n for n in table.column_names if kind in (ANY, table.kind(n))])
            box.setCurrentIndex(-1)  # never a guess: the wrong column would run without a word
            box.currentIndexChanged.connect(lambda _i: self.refresh())
            section.row(name, box, help=f"The {_kind(kind)}column to use for “{name}”.")
            self.boxes[name] = box
        self.refresh()

    def problem(self) -> str:
        for name, box in self.boxes.items():
            if not box.count():
                kind = _kind(self.wanted[name])
                return f"“{name}” needs a {kind}column, and this table has none."
        if any(box.currentIndex() < 0 for box in self.boxes.values()):
            return "Choose a column for each."
        return ""

    def verb(self) -> str:
        return f"Run {plural(sum(step.enabled for step in self.macro.steps), 'Step')}"

    def run(self):
        self._start({name: box.currentText() for name, box in self.boxes.items()})


__all__ = ["RunMacroDialog", "missing"]
