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


from __future__ import annotations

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


def test_the_strip_keeps_its_two_zones_apart(qtbot) -> None:
    """What just happened sits at the left, what the pointer is over at the right; writing
    either one leaves the other alone."""
    from chemsuite.apps.viewer.ui.status_strip import StatusStrip

    strip = StatusStrip()
    qtbot.addWidget(strip)
    strip.setText("Prepared 1ATP")
    strip.set_detail("1ATP  GLU 121/O")
    assert strip.text() == "Prepared 1ATP"
    assert strip.detail.text() == "1ATP  GLU 121/O"
    strip.set_detail("")
    assert strip.text() == "Prepared 1ATP"  # the message outlives the hover
    assert strip.message.toolTip() == "Prepared 1ATP"  # a cut-off message is still readable


def test_every_resizable_gap_is_the_same_width(qtbot) -> None:
    """A splitter's handle is 4 px under Fusion and a dock separator 6, which is why a panel
    split inside a pane and one split from its neighbour did not match. Both are `GAP` now:
    `metrics.splitter` sets the handle, `SEPARATOR_STYLE` the separator."""
    from PySide6.QtCore import Qt

    from chemsuite.ui.shell.metrics import GAP, SEPARATOR_STYLE, splitter

    made = splitter(Qt.Orientation.Horizontal)
    qtbot.addWidget(made)
    assert made.handleWidth() == GAP
    assert f"width: {GAP}px" in SEPARATOR_STYLE and f"height: {GAP}px" in SEPARATOR_STYLE


def test_a_splitters_handle_draws_the_separators_hairline(qtbot) -> None:
    """Panes meet at a hairline down the middle of the gap; so do panels inside a pane, so the
    two gaps look alike and not just measure alike."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QLabel

    from chemsuite.ui.shell.metrics import splitter

    for orientation in (Qt.Orientation.Horizontal, Qt.Orientation.Vertical):
        made = splitter(orientation)
        qtbot.addWidget(made)
        first, second = QLabel("a"), QLabel("b")
        made.addWidget(first)
        made.addWidget(second)
        handle = made.handle(1)
        assert handle is not None
        assert "palette(mid)" in handle.styleSheet()
        # the line runs across the gap, not along it
        down = "x2:0, y2:1" in handle.styleSheet()
        assert down == (orientation == Qt.Orientation.Vertical)
        # the children keep their native look: the sheet is the handle's own
        assert made.styleSheet() == "" and first.styleSheet() == ""
