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

"""Scrolling moves the pixels already drawn and paints only what comes into view, so the
Browser's row mark and the selection must look the same as when drawn afresh."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication, QTableView

from chemsuite.apps.table.grid.row_mark import set_row_mark
from tests.gui import gui

pytestmark = gui


def _on_screen(view) -> np.ndarray:
    """The viewport as it stands on the screen: unlike ``grab()``, nothing is drawn again."""
    QApplication.processEvents()
    viewport = view.viewport()
    corner = viewport.mapTo(view.window(), viewport.rect().topLeft())
    shot = view.screen().grabWindow(
        view.window().winId(), corner.x(), corner.y(), viewport.width(), viewport.height()
    )
    image = shot.toImage().convertToFormat(QImage.Format.Format_RGB32)
    pixels = np.frombuffer(image.constBits(), np.uint8)
    return pixels.reshape(image.height(), image.bytesPerLine()).copy()


@pytest.fixture
def wide(window, qtbot):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows({f"C{i}": [f"{i}-{r}" for r in range(40)] for i in range(30)}, undoable=False)
    window._install(Workspace(table))
    window.resize(900, 600)
    window.show()
    qtbot.waitExposed(window)
    return window.view


@pytest.mark.parametrize("frozen", [0, 2])
@pytest.mark.parametrize("marked", [False, True])
def test_scrolling_leaves_no_stripes(wide, marked, frozen) -> None:
    view = wide
    view.set_frozen(frozen)
    view.selectRow(2)
    if marked:
        set_row_mark(view, int(view.table_model.table.oids[2]))
    across, down = view.horizontalScrollBar(), view.verticalScrollBar()
    assert across.maximum() > 200
    before = _on_screen(view)
    for _ in range(12):  # small steps, as a wheel or trackpad sends
        across.setValue(across.value() + 13)
        QApplication.processEvents()
    down.setValue(1)
    for _ in range(4):
        across.setValue(across.value() - 7)
        QApplication.processEvents()
    scrolled = _on_screen(view)
    assert not np.array_equal(before, scrolled)
    view.viewport().update()
    for overlay in view.findChildren(QTableView):
        overlay.viewport().update()
    assert np.array_equal(scrolled, _on_screen(view))
