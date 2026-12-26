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
"""A plot's axes as the user sets them: range, direction and numbers."""

from __future__ import annotations

import json

import numpy as np
import pytest
from PySide6.QtCore import QPointF, Qt

from tests.gui import gui

pytestmark = gui


@pytest.fixture
def panel(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "Group": ["g", "h", "g", "h", "g", "h"],
            "X": ["1", "1", "2", "2", "4", "4"],
            "P": ["5", "6", "6", "7", "8", "9"],
            "Sol": ["10", "20", "100", "200", "1000", "1010"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    window.resize(1200, 800)
    window.show()
    panel = window.open_tool("scatter")
    panel.set_spec(x="X", y="P")
    return panel


def axes(**looks) -> dict:
    plain = {"low": None, "high": None, "reverse": False, "numbers": "auto"}
    return {key: {**plain, **look} for key, look in looks.items()}


def rows(panel) -> list[int]:
    return [int(o) for o in panel.table.oids]


def shown(panel):
    return panel.view_box.viewRange()


def test_reset_view_returns_to_the_typed_range(panel) -> None:
    panel.set_spec(axes=axes(x={"low": 0, "high": 10}, y={"low": 4}))
    assert shown(panel)[0] == pytest.approx([0, 10])
    assert shown(panel)[1][0] == 4 and shown(panel)[1][1] > 9
    panel.view_box.setRange(xRange=(2, 3), yRange=(5, 6))
    panel.reset_view()
    assert shown(panel)[0] == pytest.approx([0, 10])
    panel.set_spec(axes=axes(x={}, y={}))
    panel.plot_widget.scene().prepareForPaint()
    assert 0.5 < shown(panel)[0][0] <= 1 and 4 <= shown(panel)[0][1] < 5


def test_a_log_axis_takes_the_values_themselves(panel) -> None:
    panel.set_spec(y="Sol", log_y=True, axes=axes(y={"low": 1, "high": 10000}))
    assert shown(panel)[1] == pytest.approx([0, 4])


def test_the_open_end_follows_new_data_until_the_user_moves(panel) -> None:
    panel.set_spec(axes=axes(y={"low": 0}))
    panel.table.set_cells("P", rows(panel)[:1], ["50"])
    panel.rebuild()
    assert shown(panel)[1][1] > 50
    panel.view_box.sigRangeChangedManually.emit([True, True])
    panel.view_box.setRange(yRange=(5, 6), padding=0)
    panel.rebuild()
    assert shown(panel)[1] == pytest.approx([5, 6])


def test_reversed_axes_find_the_right_rows(panel) -> None:
    panel.set_spec(axes=axes(x={"reverse": True}, y={"reverse": True}))
    panel.plot_widget.scene().prepareForPaint()
    box = panel.view_box
    low, high = box.mapViewToScene(QPointF(1, 5)), box.mapViewToScene(QPointF(4, 9))
    assert low.x() > high.x() and low.y() < high.y()  # Y normally runs up the screen
    sx, sy = box.viewPixelSize()
    assert sx > 0 and sy > 0
    at = box.mapSceneToView(low)
    assert panel.renderer.hit_point(at.x(), at.y(), sx, sy).tolist() == [rows(panel)[0]]
    assert panel.renderer.hover(panel.table, at.x(), at.y(), sx, sy).oid == rows(panel)[0]
    assert panel.renderer.hit_box(4.5, 8.5, 3.5, 7.5).tolist() == [rows(panel)[4]]
    lasso = np.array([(4.5, 8.5), (3.5, 8.5), (3.5, 9.5), (4.5, 9.5)])
    assert panel.renderer.hit_lasso(lasso).tolist() == [rows(panel)[5]]
    panel.set_spec(kind="obspred")  # which has no such setting
    assert not box.xInverted() and not box.yInverted()


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("log", [False, True])
def test_the_right_axis_runs_between_its_typed_ends(panel, reverse, log) -> None:
    look = axes(y={"reverse": reverse}, right={"low": 1, "high": 2000})
    panel.set_spec(right_y=["Sol"], log_y=log, axes=look)
    right = panel.plot.getAxis("right")
    ends = [0, np.log10(2000)] if log else [1, 2000]
    assert list(right.range) == pytest.approx(ends[::-1] if reverse else ends)
    renderer = panel.renderer
    last = np.flatnonzero(renderer.several.series == 1)[-1]  # Sol 1010
    low, high = shown(panel)[1]
    part = (renderer.y[last] - low) / (high - low)  # up the view, whichever way it runs
    value = ends[0] + part * (ends[1] - ends[0])
    assert (10**value if log else value) == pytest.approx(1010)


def test_panes_share_the_typed_range(panel) -> None:
    look = axes(x={"low": 0, "high": 10, "reverse": True}, y={"numbers": "2"})
    panel.set_spec(split="Group", axes=look)
    for pane in panel.trellis.panes:
        assert pane.box.viewRange()[0] == pytest.approx([0, 10]) and pane.box.xInverted()
        assert pane.plot.getAxis("left").tickStrings([5], 1, 1) == ["5.00"]
    first = panel.trellis.panes[0].box
    first.setRange(xRange=(2, 3), padding=0)
    panel.reset_view()
    assert first.viewRange()[0] == pytest.approx([0, 10])


def test_numbers_and_log_labels(panel) -> None:
    panel.set_spec(y="Sol", axes=axes(y={"numbers": "thousands"}))
    left = panel.plot.getAxis("left")
    assert left.tickStrings([0, 1000], 1, 1000) == ["0", "1,000"]
    panel.set_spec(log_y=True, axes=axes(y={"numbers": "scientific"}))
    assert left.tickStrings([1, 3], 1, 1) == ["1×10¹", "1×10³"]


def test_names_have_no_range(panel) -> None:
    panel.set_spec(kind="bar", x="Group", y="P", axes=axes(x={"low": 0, "high": 1}))
    spec = panel.spec()
    assert not spec.x_axis.typed
    button = panel.controls.axes_look
    button.open()
    dialog = button.dialog
    assert not dialog.parts["x"].is_row_visible(dialog.fields["x"].range)
    assert dialog.parts["y"].is_row_visible(dialog.fields["y"].range)
    assert dialog.parts["right"].isHidden()
    panel.set_spec(kind="radar", columns=["X", "P", "Sol"])  # no axes at all
    assert button.dialog is None


def test_the_dialog_draws_as_it_is_edited_and_cancel_puts_back(panel, qtbot) -> None:
    panel.set_spec(axes=axes(x={"low": 0, "high": 10}))
    button = panel.controls.axes_look
    button.click()
    dialog = button.dialog
    high = dialog.fields["x"].range.high
    high.selectAll()
    qtbot.keyClicks(high, "20")
    assert shown(panel)[0] == pytest.approx([0, 20])
    dialog.fields["x"].range.low.selectAll()
    qtbot.keyClicks(dialog.fields["x"].range.low, "30")  # past the end: not drawn
    assert "X: the range" in dialog.status.text() and not dialog.primary.isEnabled()
    assert shown(panel)[0][1] == pytest.approx(20)
    dialog.reject()
    assert shown(panel)[0] == pytest.approx([0, 10]) and button.dialog is None
    button.click()
    button.dialog.fields["y"].reverse.setChecked(True)
    qtbot.mouseClick(button.dialog.primary, Qt.MouseButton.LeftButton)
    assert panel.view_box.yInverted() and button.dialog is None


def test_axes_reopen_with_the_document(panel) -> None:
    look = axes(x={"low": 0, "high": 10, "numbers": "1"}, y={"reverse": True}, right={"low": 5})
    panel.set_spec(axes=look)
    state = json.loads(json.dumps(panel.state()))
    panel.set_spec(axes=axes(x={}, y={}, right={}))
    panel.set_state(state)
    assert panel.state()["axes"] == look and shown(panel)[0] == pytest.approx([0, 10])
