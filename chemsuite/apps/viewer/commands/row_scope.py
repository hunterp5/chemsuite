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
"""Which of the table's rows a viewer's dialog works on: All, Shown or Selected."""

from __future__ import annotations

import numpy as np
import shiboken6

from chemsuite.bridge.protocols import Bridge
from chemsuite.ui.widgets.dialogs import RowsChoice, Segmented


class LinkedRowsChoice(RowsChoice):
    """The dialogs' own row choice, its counts and rows asked of the :class:`~.bridge.Bridge`.
    It opens on Selected when rows are."""

    def __init__(self, bridge: Bridge) -> None:
        self._bridge = bridge
        Segmented.__init__(
            self,
            (("all", "All"), ("shown", "Shown"), ("selected", "Selected")),
            "selected" if bridge.counts().selected else "all",
        )
        self._unsubscribe = [bridge.watch_counts(self._counted)]
        self.update_counts()

    def _counted(self) -> None:
        if not shiboken6.isValid(self):  # the dialog closed with its window
            self.detach()
            return
        self.update_counts()
        self.changed.emit(self.value())

    def update_counts(self) -> None:
        counts = self._bridge.counts()
        self.set_text("all", f"All ({counts.all:,})")
        self.set_text("shown", f"Shown ({counts.shown:,})")
        self.set_text("selected", f"Selected ({counts.selected:,})")

    def count(self) -> int:
        """How many rows are chosen."""
        counts = self._bridge.counts()
        return {"all": counts.all, "shown": counts.shown, "selected": counts.selected}[self.value()]

    def problem(self) -> str:
        if self.value() == "selected" and not self._bridge.counts().selected:
            return "No rows are selected. Select rows in the table, or choose All or Shown."
        return ""

    def oids(self) -> np.ndarray:
        return self._bridge.ids(self.value())
