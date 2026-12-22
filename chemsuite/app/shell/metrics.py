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
"""The chrome's measurements, in one place: the gap you drag to resize, and the status strip.

Qt gives a ``QSplitter``'s handle and a ``QMainWindow``'s dock separator different widths (4 and
6 px under Fusion), so a panel split inside a pane and one split from its neighbouring pane did
not look alike. :data:`GAP` is the one width both use, and :func:`splitter` is how a splitter is
made so a new one cannot drift from it (``tests/test_architecture.py`` holds that).

Both kinds of gap draw the same thing: a 1 px line down the middle of :data:`GAP` px you can
grab, as native split views do. :data:`SEPARATOR_STYLE` is the dock separator's, which every
window holding panes wears, and :func:`splitter` gives a splitter's handles the same.
"""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QSplitter, QSplitterHandle, QWidget

#: the gap you drag to resize, whether it splits panels or panes: wide enough to grab, narrow
#: enough that two panes still read as meeting at a line
GAP = 5
#: the height of every pane's title bar, with or without a toolbar or tabs
HEADER_HEIGHT = 26
#: pixels above and below a status strip's text: a slim bar that does not grow with its contents
STATUS_PADDING = 2
#: between a status strip's zones
STATUS_SPACING = 18
#: left and right of a status strip's text
STATUS_MARGIN = 6

#: the line itself: transparent but for a hairline of ``palette(mid)`` across the middle
_LINE = (
    "stop:0 transparent, stop:0.4 transparent, stop:0.41 palette(mid), "
    "stop:0.59 palette(mid), stop:0.6 transparent, stop:1 transparent"
)
#: across the gap (a vertical gap's line runs left to right, and the other way about)
_ACROSS = f"qlineargradient(x1:0, y1:0, x2:1, y2:0, {_LINE})"
_DOWN = f"qlineargradient(x1:0, y1:0, x2:0, y2:1, {_LINE})"
#: Panes meet at a 1 px line in the middle of a :data:`GAP` px separator that is easy to grab.
SEPARATOR_STYLE = (
    f"QMainWindow::separator {{ width: {GAP}px; height: {GAP}px; }}"
    f"QMainWindow::separator:vertical {{ background: {_ACROSS}; }}"
    f"QMainWindow::separator:horizontal {{ background: {_DOWN}; }}"
)


class _Handle(QSplitterHandle):
    """A splitter handle that draws the dock separator's hairline.

    The style is set on the handle itself, never on the splitter: a stylesheet on the splitter
    would reach its children and take their native look away.
    """

    def __init__(self, orientation: Qt.Orientation, parent: QSplitter) -> None:
        super().__init__(orientation, parent)
        across = orientation == Qt.Orientation.Horizontal
        self.setStyleSheet(f"background: {_ACROSS if across else _DOWN};")


class _Splitter(QSplitter):
    def createHandle(self) -> QSplitterHandle:
        return _Handle(self.orientation(), self)


def splitter(orientation: Qt.Orientation, parent: QWidget | None = None) -> QSplitter:
    """A splitter whose handle is :data:`GAP` wide and drawn as a dock separator is, so every
    resizable gap in the app looks alike."""
    made = _Splitter(orientation, parent)
    made.setHandleWidth(GAP)
    return made
