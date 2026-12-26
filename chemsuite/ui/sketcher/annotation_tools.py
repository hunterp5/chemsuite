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
"""The tools that write and draw beside the chemistry (``chemsuite.chem.sketch.annotations``)."""

from __future__ import annotations

from PySide6.QtCore import Qt

from chemsuite.ui.sketcher import text_editor
from chemsuite.ui.sketcher.tools import Tool


class TextTool(Tool):
    """Click to write; click text to change it. Over or under a reaction arrow the text becomes
    its conditions, centered on it."""

    name = "text"
    cursor = Qt.CursorShape.IBeamCursor

    def click(self, canvas, pos, hit, event) -> None:
        text_editor.open_editor(canvas, pos, canvas.text_at(hit))
