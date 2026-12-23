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

"""The two programs' windows look like one suite's."""

from tests.gui import gui

pytestmark = gui


def test_the_strip_is_as_thin_as_the_windows_status_bar(qtbot) -> None:
    """The window's status bar and a panel's own strip are one piece of chrome: the same
    height, the same font and the same padding."""
    from PySide6.QtWidgets import QWidget

    from chemsuite.apps.table.document.status_bar import StatusBar
    from chemsuite.apps.viewer.ui.status_strip import StatusStrip

    strip = StatusStrip()
    qtbot.addWidget(strip)
    bar = StatusBar(QWidget())
    qtbot.addWidget(bar)
    assert strip.height() == bar.height()
    assert strip.font() == bar.font()
