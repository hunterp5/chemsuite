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
"""Parallel coordinates: brushing with the mouse, selecting lines, and moving an axis."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtWidgets import QApplication

from tests.gui import gui

pytestmark = gui
NONE = Qt.KeyboardModifier.NoModifier
LEFT = Qt.MouseButton.LeftButton
NAMES = ["A", "B", "C"]


@pytest.fixture
def panel(window, qtbot):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "A": [str(i) for i in range(11)],
            "B": [str(100 - 10 * i) for i in range(11)],
            "C": ["5", "", *[str(i % 4) for i in range(9)]],
            "Same": ["7"] * 11,
            "Series": ["x", "y"] * 5 + ["x"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    window.resize(1200, 800)
    window.show()
    panel = window.open_tool("parallel")
    panel.set_spec(columns=NAMES)
    qtbot.wait(300)  # the pane has its size
    return panel


class Mouse:
    """The mouse over a plot, at the plot's own coordinates."""

    def __init__(self, panel, qtbot) -> None:
        self.panel, self.qtbot = panel, qtbot

    def send(self, kind, x: float, y: float, buttons) -> None:
        view = self.panel.plot_widget
        pos = QPointF(view.mapFromScene(self.panel.view_box.mapViewToScene(QPointF(x, y))))
        button = Qt.MouseButton.NoButton if kind == QEvent.Type.MouseMove else LEFT
        at = QPointF(view.viewport().mapToGlobal(pos))
        event = QMouseEvent(kind, pos, at, button, buttons, NONE)
        QApplication.sendEvent(view.viewport(), event)
        self.qtbot.wait(15)  # pyqtgraph leaves out moves that come faster than 100 a second

    def drag(self, start: tuple[float, float], *to: tuple[float, float]) -> None:
        self.send(QEvent.Type.MouseMove, *start, Qt.MouseButton.NoButton)
        self.send(QEvent.Type.MouseButtonPress, *start, LEFT)
        for point in to:
            self.send(QEvent.Type.MouseMove, *point, LEFT)
        self.send(QEvent.Type.MouseButtonRelease, *to[-1], Qt.MouseButton.NoButton)

    def click(self, x: float, y: float) -> None:
        self.send(QEvent.Type.MouseMove, x, y, Qt.MouseButton.NoButton)
        self.send(QEvent.Type.MouseButtonPress, x, y, LEFT)
        self.send(QEvent.Type.MouseButtonRelease, x, y, Qt.MouseButton.NoButton)


@pytest.fixture
def mouse(panel, qtbot) -> Mouse:
    return Mouse(panel, qtbot)


def chosen(panel) -> list[int]:
    """The selected rows, by their value of A."""
    return sorted(int(panel.table.cell("A", o)) for o in panel.selection.oids)


def test_what_is_drawn(panel) -> None:
    drawn = panel.renderer
    assert drawn.columns == NAMES and len(drawn.oids) == 11
    assert [(h.toPlainText(), low.toPlainText()) for h, low in drawn._numbers] == [
        ("10", "0"), ("100", "0"), ("5", "0"),
    ]  # fmt: skip
    (x0, x1), (y0, y1) = panel.view_box.viewRange()
    assert x0 < 0 and x1 > 2 and y0 < 0 and y1 > 1  # room for the names round the axes
    assert "11 rows on 3 axes" in panel.summary.text()
    assert panel.controls.labels[panel.controls.axes_button].text() == "Columns:"


def test_brushing_two_axes(panel, mouse) -> None:
    mouse.drag((0, 0.28), (0, 0.5), (0, 0.82))
    assert chosen(panel) == [3, 4, 5, 6, 7, 8]
    mouse.drag((1, 0.42), (1, 0.6), (1, 1.3))  # past the end: up to the highest value
    assert chosen(panel) == [3, 4, 5]
    assert [b[0] for b in panel.controls.brushes] == ["A", "B"]
    assert panel.controls.brushes[1][2] == 100.0


def test_moving_resizing_and_removing_a_brush(panel, mouse) -> None:
    mouse.drag((0, 0.28), (0, 0.4), (0, 0.52))
    assert chosen(panel) == [3, 4, 5]
    mouse.drag((0, 0.4), (0, 0.5), (0, 0.6))  # by its middle
    assert chosen(panel) == [5, 6, 7]
    mouse.drag((0, 0.72), (0, 0.8), (0, 0.92))  # by its upper end
    assert chosen(panel) == [5, 6, 7, 8, 9]
    mouse.drag((0, 0.6), (0, 0.9), (0, 1.5))  # it stops at the axis's end
    span = panel.renderer.axes[0].span
    assert span[1] == pytest.approx(1.0) and span[1] - span[0] == pytest.approx(0.44, abs=0.02)
    mouse.click(0, 0.8)
    assert chosen(panel) == [] and panel.controls.brushes == ()
    assert panel.renderer.axes[0].span is None


def test_selecting_elsewhere_removes_the_brushes(panel, mouse) -> None:
    mouse.drag((0, 0.28), (0, 0.4), (0, 0.52))
    oids = [int(o) for o in panel.oids()]
    panel.selection.set(oids[:2], "elsewhere")
    assert panel.renderer.brushes == {} and panel.controls.brushes == ()
    assert panel.renderer.axes[0].span is None and chosen(panel) == [0, 1]


def test_rows_filtered_out_leave_the_brush(panel, mouse) -> None:
    mouse.drag((0, 0.28), (0, 0.4), (0, 0.52))
    panel.rebuild()
    assert chosen(panel) == [3, 4, 5] and panel.renderer.brushes


def test_a_click_a_box_and_a_lasso_take_lines(panel, mouse) -> None:
    mouse.click(0.05, 0.05)  # row 0 runs from the bottom of A to the top of B
    assert chosen(panel) == [0]
    panel.set_mode("box")
    mouse.drag((0.3, 0.0), (0.4, 0.1), (0.42, 0.2))
    drawn = panel.renderer
    assert chosen(panel) == []  # nothing is that low between the axes
    mouse.drag((0.1, -0.02), (0.2, 0.1), (0.22, 0.28))
    assert chosen(panel) == [0, 1, 2]
    panel.view_box.lassoSelected.emit(np.array([[0.1, -0.02], [0.22, -0.02], [0.16, 0.28]]), NONE)
    assert 0 in chosen(panel)
    assert drawn.brushes == {}


def test_a_drag_on_an_axis_is_a_brush_in_box_mode_too(panel, mouse) -> None:
    panel.set_mode("box")
    mouse.drag((0, 0.28), (0, 0.4), (0, 0.52))
    assert chosen(panel) == [3, 4, 5]


def test_the_plot_does_not_pan_or_zoom(panel, mouse) -> None:
    before = panel.view_box.viewRange()
    mouse.drag((0.5, 0.95), (0.6, 0.8), (0.8, 0.6))
    assert np.allclose(panel.view_box.viewRange(), before)
    panel.set_spec(kind="scatter", x="A", y="B")
    assert panel.view_box.state["mouseEnabled"] == [True, True]
    assert panel.plot.getAxis("left").isVisible()


def test_moving_an_axis_by_its_name(panel, mouse, qtbot) -> None:
    mouse.drag((0, 0.28), (0, 0.4), (0, 0.52))
    y = panel.renderer.names[0].pos().y() + 0.01
    mouse.drag((0, y), (0.8, y), (1.4, y))
    assert panel.renderer.columns == ["B", "A", "C"]
    assert panel.controls.axes_button.names == ["B", "A", "C"]
    assert chosen(panel) == [3, 4, 5] and panel.renderer.axes[1].span is not None
    mouse.drag((2, y), (1.9, y), (1.8, y))  # not past its neighbor
    assert panel.renderer.columns == ["B", "A", "C"]
    assert panel.renderer.names[2].pos().x() == 2


def test_an_axis_with_one_value_is_not_brushed(panel, mouse) -> None:
    panel.set_spec(columns=["Same", "A"])
    mouse.drag((0, 0.2), (0, 0.5), (0, 0.9))
    assert panel.renderer.brushes == {} and chosen(panel) == []


def test_a_missing_value(panel) -> None:
    drawn = panel.renderer
    row = 1  # no C: its line ends at B
    assert drawn.x[row] == 1 and drawn.y[row] == pytest.approx(0.9)
    hover = drawn.hover(panel.table, 0.5, 0.5, 0.002, 0.002)
    assert hover is not None and hover.lines[0].startswith("A: ")


@pytest.mark.parametrize("few", [0, 200])
def test_the_lines_as_a_picture(panel, monkeypatch, few) -> None:
    from chemsuite.apps.table.plots import line_picture

    monkeypatch.setattr(line_picture, "FEW", few)  # each way of drawing them
    panel.set_spec(color="Series")
    assert panel.renderer.legend is not None
    panel.plot_widget.grab()
    lines, *_dots = panel.renderer._layers
    width, height = panel.renderer._area()
    assert abs(lines.image.width() - width) <= 2 and abs(lines.image.height() - height) <= 2
    left = [lines.image.pixelColor(1, y).alpha() for y in range(lines.image.height())]
    assert max(left[-8:]) > 0 and max(left[:8]) > 0  # the lowest and the highest A
    assert left[round(height * 0.25)] == 0  # nothing between A = 7 and A = 8


def test_the_brushes_are_saved_and_select_again(panel, window, mouse, qtbot, tmp_path) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.plots.template_button import kept_settings

    mouse.drag((0, 0.28), (0, 0.4), (0, 0.52))
    saved = panel.controls.brushes
    assert "brushes" not in kept_settings(panel.controls)
    path = tmp_path / "p.csd"
    assert window._save_to(path)
    window._install(Workspace(Table()))
    window.open_path(path)
    qtbot.waitUntil(lambda: len(window.panels) == 1, timeout=10_000)
    (again,) = window.panels
    qtbot.wait(100)
    assert again.renderer.columns == NAMES and again.controls.brushes == saved
    assert again.renderer.axes[0].span is not None
    assert chosen(again) == [3, 4, 5]


def test_a_big_brush_selects_when_let_go(panel, mouse, monkeypatch) -> None:
    from chemsuite.apps.table.plots import parallel as module

    monkeypatch.setattr(module, "MAX_LIVE", 4)
    axis = panel.renderer.axes[0]
    axis.show_span((0.0, 0.75))
    axis.changed.emit(False)
    assert chosen(panel) == [] and panel.renderer._chosen.sum() == 8
    lines, *_dots = panel.renderer._selected
    assert len(lines.scaled) == 4  # a sample
    axis.changed.emit(True)
    assert chosen(panel) == list(range(8))
    assert len(panel.renderer._selected[0].scaled) == 8


def test_another_kind_forgets_the_brushes(panel, mouse) -> None:
    mouse.drag((0, 0.28), (0, 0.4), (0, 0.52))
    kind = panel.kind
    kind.setCurrentIndex(kind.findData("scatter"))
    kind.setCurrentIndex(kind.findData("parallel"))
    assert panel.controls.brushes == () and chosen(panel) == [3, 4, 5]


@pytest.mark.parametrize("kind", ["png", "svg", "pdf"])
def test_exported(panel, mouse, tmp_path, kind) -> None:
    mouse.drag((0, 0.28), (0, 0.4), (0, 0.52))
    path = tmp_path / f"p.{kind}"
    assert panel.export(path) and path.stat().st_size > 2000
    if kind == "svg":
        assert path.read_text().count("<polyline") + path.read_text().count("<path") > 11
    assert chosen(panel) == [3, 4, 5] and panel.renderer.brushes
