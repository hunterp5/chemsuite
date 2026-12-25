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
"""A button whose menu ticks number columns: Radar's spokes and Heatmap's columns."""

from __future__ import annotations

from collections.abc import Callable, Sequence

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QMenu, QPushButton, QWidget

ELIDE_WIDTH = 180  # pixels of the button's text before it is cut short with "…"


class ColumnsPicker(QPushButton):
    """The ticked columns, in the order they were ticked; :attr:`changed` on a tick."""

    changed = Signal()

    def __init__(
        self,
        choices: Callable[[], list[str]],
        parent: QWidget | None = None,
        *,
        taken: Callable[[], str] | None = None,
    ) -> None:
        """*taken* names a choice picked elsewhere, which the menu leaves out."""
        super().__init__("None", parent)
        self._choices = choices
        self._taken = taken
        self.names: list[str] = []
        self._menu = QMenu(self)
        self._menu.aboutToShow.connect(self._fill)
        self.setMenu(self._menu)
        self.setStyleSheet("text-align: left; padding: 3px 8px;")

    def _fill(self) -> None:
        self._menu.clear()
        taken = None if self._taken is None else self._taken()
        for name in self._choices():
            if name == taken:
                continue
            action = self._menu.addAction(name)
            action.setCheckable(True)
            action.setChecked(name in self.names)
            action.toggled.connect(lambda on, n=name: self._toggle(n, on))

    def _toggle(self, name: str, on: bool) -> None:
        names = [n for n in self.names if n != name]
        if on:
            names.append(name)
        self.set_names(names)
        self.changed.emit()

    def set_names(self, names: object) -> None:
        """Tick *names* (those still offered), telling no one."""
        offered = set(self._choices())
        listed = names if isinstance(names, Sequence) and not isinstance(names, str) else ()
        self.names = [n for n in listed if isinstance(n, str) and n in offered]
        self._show()

    def _show(self) -> None:
        text = ", ".join(self.names) if self.names else "None"
        self.setText(self.fontMetrics().elidedText(text, Qt.TextElideMode.ElideRight, ELIDE_WIDTH))
