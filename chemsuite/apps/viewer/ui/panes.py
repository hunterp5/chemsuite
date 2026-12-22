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
"""View ▸ Panels: the panes a viewer's window can hold, each ticked while it is open.

Which panes there are, and how each opens and closes, is told to the panel by whoever hosts it
(``apps/viewer/commands/panes.py``), as its commands are.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

from .toggle_menu import ToggleMenu


@dataclass(frozen=True)
class Pane:
    title: str
    open: bool
    #: there is something for it to show (an open pane can always be closed)
    available: bool
    #: open it, or close it when it is open
    toggle: Callable[[], object]


#: the panes as they stand now
Panes = Callable[[], Sequence[Pane]]


def fill(menu: ToggleMenu, panes: Sequence[Pane]) -> None:
    for pane in panes:
        # no reading back after a flip: a closed pane's dock is deleted a moment later
        action = menu.toggle(pane.title, pane.toggle, pane.open)
        action.setEnabled(pane.open or pane.available)
