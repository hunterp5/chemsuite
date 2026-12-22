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
"""A menu whose toggles leave it open, so several can be ticked in one visit.

Only what :meth:`ToggleMenu.toggle` adds stays: commands and either/or choices close the menu
as usual. Where the system draws the menu bar (macOS) it closes its menus itself.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QKeyEvent, QMouseEvent
from PySide6.QtWidgets import QMenu, QWidget

ACTIVATE = (Qt.Key.Key_Return, Qt.Key.Key_Enter, Qt.Key.Key_Space)


class ToggleMenu(QMenu):
    def __init__(self, title: str, parent: QWidget) -> None:
        super().__init__(title, parent)
        self._toggles: dict[QAction, Callable[[], bool] | None] = {}
        self.aboutToShow.connect(self._forget_removed)

    def toggle(
        self,
        title: str,
        flip: Callable[[], object],
        on: bool,
        now: Callable[[], bool] | None = None,
    ) -> QAction:
        """Add a ticked or unticked item that leaves the menu open. *flip* must read the state
        when it is called, as it may be called again; *now* reads it for the tick after a flip
        (None: the tick simply changes)."""
        action = self.addAction(title, flip)
        action.setCheckable(True)
        action.setChecked(on)
        self._toggles[action] = now
        return action

    def _forget_removed(self) -> None:
        present = set(self.actions())
        self._toggles = {a: now for a, now in self._toggles.items() if a in present}

    def _flip(self, action: QAction | None) -> bool:
        """Flip *action* with the menu open; False when it is not a toggle that can be."""
        if action is None or action not in self._toggles or not action.isEnabled():
            return False
        now = self._toggles[action]
        action.trigger()
        if now is not None:
            action.setChecked(now())
        return True

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        action = self.actionAt(event.position().toPoint())
        if action is not self.activeAction() or not self._flip(action):
            super().mouseReleaseEvent(event)

    def keyPressEvent(self, event: QKeyEvent) -> None:
        if event.key() not in ACTIVATE or not self._flip(self.activeAction()):
            super().keyPressEvent(event)
