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


def _dialog(qtbot, rows: int):
    from PySide6.QtWidgets import QLineEdit

    from chemsuite.app.widgets.dialogs.kit import ToolDialog

    dialog = ToolDialog(None, "Test")
    qtbot.addWidget(dialog)
    section = dialog.section("Method")
    fields = [section.row(f"Field {i}", QLineEdit()) for i in range(rows)]
    return dialog, section, fields


def test_tall_dialog_fits_on_the_screen(qtbot) -> None:
    dialog, _section, _fields = _dialog(qtbot, 200)
    dialog.show()
    qtbot.waitExposed(dialog)
    screen = dialog.screen().availableGeometry()
    assert dialog.frameGeometry().height() <= screen.height()
    assert dialog._scroll.verticalScrollBar().maximum() > 0  # the rest scrolls


def test_short_dialog_fits_its_rows_and_follows_them(qtbot) -> None:
    dialog, section, fields = _dialog(qtbot, 3)
    dialog.show()
    qtbot.waitExposed(dialog)
    assert dialog._scroll.verticalScrollBar().maximum() == 0
    height = dialog.height()
    section.set_row_visible(fields[2], False)
    qtbot.waitUntil(lambda: dialog.height() < height)
    section.set_row_visible(fields[2], True)
    qtbot.waitUntil(lambda: dialog.height() == height)
    assert dialog._scroll.verticalScrollBar().maximum() == 0
