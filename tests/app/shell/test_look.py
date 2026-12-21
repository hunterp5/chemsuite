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
"""chemsuite's own controls: one height, readable colors, and Automatic following the OS."""

from __future__ import annotations

import pytest

from tests.gui import gui

pytestmark = gui


def _contrast(a, b) -> float:
    def luminance(color) -> float:
        parts = (color.redF(), color.greenF(), color.blueF())
        r, g, b = (p / 12.92 if p <= 0.03928 else ((p + 0.055) / 1.055) ** 2.4 for p in parts)
        return 0.2126 * r + 0.7152 * g + 0.0722 * b

    low, high = sorted((luminance(a), luminance(b)))
    return (high + 0.05) / (low + 0.05)


def _apply(qapp, name: str) -> None:
    from chemsuite.app.shell import theme
    from chemsuite.core.settings import Appearance

    theme.apply_appearance(qapp, Appearance(theme=name))


@pytest.mark.parametrize("name", ["light", "dark", "groovy"])
def test_every_control_has_the_one_height(qapp, qtbot, name) -> None:
    from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QLineEdit, QPushButton, QSpinBox

    from chemsuite.app.shell.look import CONTROL_HEIGHT

    _apply(qapp, name)
    for kind in (QComboBox, QLineEdit, QSpinBox, QDoubleSpinBox, QPushButton):
        widget = kind()
        qtbot.addWidget(widget)
        assert widget.sizeHint().height() == CONTROL_HEIGHT, kind.__name__


@pytest.mark.parametrize("name", ["light", "dark"])
def test_text_is_readable_where_it_is_drawn(name) -> None:
    """4.5:1, WCAG AA for text this size."""
    from chemsuite.app.shell import look, theme

    palette = theme.light_palette() if name == "light" else theme.dark_palette()
    role = look.Role
    window, base = palette.color(role.Window), palette.color(role.Base)
    pairs = {
        "text": (palette.color(role.WindowText), window),
        "muted": (palette.color(role.PlaceholderText), window),
        "muted in a field": (palette.color(role.PlaceholderText), base),
        "accent": (palette.color(role.HighlightedText), palette.color(role.Highlight)),
        "warning": (look.warning_color(palette), window),
        "selected": (palette.color(role.Text), look.selection_tint(palette)),
    }
    faint = {what: _contrast(*pair) for what, pair in pairs.items() if _contrast(*pair) < 4.5}
    assert not faint


def test_system_keeps_the_platforms_controls(qapp) -> None:
    from chemsuite.app.shell.look import LookStyle, PolishStyle

    _apply(qapp, "dark")
    assert isinstance(qapp.style(), LookStyle)
    _apply(qapp, "system")
    assert isinstance(qapp.style(), PolishStyle) and not isinstance(qapp.style(), LookStyle)


def test_automatic_follows_the_os_and_a_fixed_theme_does_not(qapp, monkeypatch) -> None:
    from PySide6.QtCore import Qt

    from chemsuite.app.shell import theme

    dark = [False]
    monkeypatch.setattr(theme, "_os_is_dark", lambda: dark[0])
    _apply(qapp, "auto")
    assert not theme.is_dark(qapp.palette())
    dark[0] = True
    theme._os_switched(Qt.ColorScheme.Dark)
    assert theme.is_dark(qapp.palette())
    _apply(qapp, "light")
    theme._os_switched(Qt.ColorScheme.Dark)
    assert not theme.is_dark(qapp.palette())


def test_a_number_boxs_arrows_can_be_pressed(qapp, qtbot) -> None:
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtWidgets import QSpinBox

    _apply(qapp, "light")
    box = QSpinBox()
    qtbot.addWidget(box)
    box.resize(120, box.sizeHint().height())
    box.setValue(5)
    box.show()
    qtbot.mouseClick(box, Qt.MouseButton.LeftButton, pos=QPoint(110, 6))
    assert box.value() == 6
    qtbot.mouseClick(box, Qt.MouseButton.LeftButton, pos=QPoint(110, 20))
    assert box.value() == 5


def test_a_scroll_bar_pages_and_drags(qapp, qtbot) -> None:
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtWidgets import QScrollBar

    _apply(qapp, "light")
    bar = QScrollBar(Qt.Orientation.Vertical)
    qtbot.addWidget(bar)
    bar.setRange(0, 900)
    bar.setPageStep(100)
    bar.resize(12, 300)
    bar.show()
    qtbot.mouseClick(bar, Qt.MouseButton.LeftButton, pos=QPoint(6, 290))
    assert bar.value() == 100  # below the thumb: a page down
    bar.setValue(0)
    qtbot.mousePress(bar, Qt.MouseButton.LeftButton, pos=QPoint(6, 10))
    qtbot.mouseMove(bar, QPoint(6, 145))
    qtbot.mouseRelease(bar, Qt.MouseButton.LeftButton, pos=QPoint(6, 145))
    assert 400 < bar.value() < 500  # 135 px of the 270 the thumb can travel


def test_an_expanded_table_header_meets_the_pane_headers(window) -> None:
    from chemsuite.app.document.panel_dock import HEADER_HEIGHT

    window.show()
    assert window.view.horizontalHeader().height() == HEADER_HEIGHT
