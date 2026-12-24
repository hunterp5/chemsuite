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

"""The color of each state, in the list and on the page."""

from __future__ import annotations

from PySide6.QtGui import QColor, QGuiApplication, QPalette

from chemsuite.apps.extractor.workspace.review import State
from chemsuite.ui.shell.look import error_color, success_color


def state_color(state: State) -> QColor:
    palette = QGuiApplication.palette()
    if state is State.ACCEPTED:
        return success_color(palette)
    if state is State.REJECTED:
        return error_color(palette)
    return palette.color(QPalette.ColorRole.Highlight)
