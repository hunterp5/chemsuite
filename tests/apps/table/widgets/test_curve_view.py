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

"""The desirability curve panel: what a drag of each handle changes, and what it draws."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import QEvent, QPoint, Qt
from PySide6.QtGui import QKeyEvent

from chemsuite.apps.table.column_math.mpo import SHAPES, Desirability, handles
from chemsuite.apps.table.widgets.curve_view import CurveView
from tests.gui import gui

pytestmark = gui


def a_view(qtbot, curve: Desirability, values: np.ndarray | None = None) -> CurveView:
    view = CurveView()
    qtbot.addWidget(view)
    view.resize(420, 170)
    view.set_values(values)
    view.set_curve(curve)
    return view


def where(view: CurveView, key: str) -> QPoint:
    """The pixel a handle is drawn at."""
    found = next(handle for handle in handles(view.curve()) if handle.key == key)
    return QPoint(round(view._to_x(found.x)), round(view._to_y(found.y)))


def drag(qtbot, view: CurveView, key: str, by: QPoint) -> None:
    start = where(view, key)
    qtbot.mousePress(view, Qt.MouseButton.LeftButton, pos=start)
    qtbot.mouseMove(view, start + by)
    qtbot.mouseRelease(view, Qt.MouseButton.LeftButton, pos=start + by)


@pytest.mark.parametrize("shape", list(SHAPES))
def test_every_shape_draws_and_offers_handles(qtbot, shape: str) -> None:
    curve = Desirability("MW", shape, 260, 480, target=370, width=50)
    view = a_view(qtbot, curve, np.random.default_rng(0).normal(380, 60, 200))
    assert handles(curve)  # something to take hold of, whatever the shape
    view.grab()  # paints, histogram and readout included


def test_a_curve_with_nothing_behind_it_still_draws(qtbot) -> None:
    view = a_view(qtbot, Desirability("x", "doublesigmoid", 1, 4))
    assert view._counts is None
    view.grab()


def test_dragging_a_handle_reports_the_new_curve(qtbot) -> None:
    view = a_view(qtbot, Desirability("MW", "maximize", 260, 480))
    seen: list[Desirability] = []
    view.curveChanged.connect(seen.append)
    with qtbot.waitSignal(view.released):
        drag(qtbot, view, "low", QPoint(40, 0))
    assert seen and seen[-1].low > 260 and seen[-1].high == 480
    assert view.curve() == seen[-1]


def test_a_press_on_bare_canvas_moves_nothing(qtbot) -> None:
    view = a_view(qtbot, Desirability("MW", "maximize", 260, 480))
    before = view.curve()
    qtbot.mousePress(view, Qt.MouseButton.LeftButton, pos=QPoint(3, 3))
    qtbot.mouseMove(view, QPoint(200, 90))
    assert view.curve() == before and not view.is_dragging()


def test_a_limit_cannot_be_dragged_past_the_other(qtbot) -> None:
    view = a_view(qtbot, Desirability("MW", "maximize", 260, 480))
    drag(qtbot, view, "low", QPoint(900, 0))
    assert view.curve().low == view.curve().high == pytest.approx(480)


def test_the_middle_of_an_s_curve_bends_it(qtbot) -> None:
    view = a_view(qtbot, Desirability("MW", "sigmoid", 260, 480))
    drag(qtbot, view, "steepness", QPoint(0, -40))  # upward: sharper
    sharper = view.curve().steepness
    assert sharper > 1.0
    view.set_curve(Desirability("MW", "sigmoid", 260, 480))
    drag(qtbot, view, "steepness", QPoint(0, 40))  # downward: gentler
    assert view.curve().steepness < 1.0
    # the limits are left alone either way
    assert view.curve().low == 260 and view.curve().high == 480


def test_the_arrow_keys_move_the_handle_last_touched(qtbot) -> None:
    view = a_view(qtbot, Desirability("MW", "maximize", 260, 480))
    press = QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_Right, Qt.KeyboardModifier.NoModifier)
    view.keyPressEvent(press)  # nothing touched yet: the leftmost handle
    assert view.curve().low > 260
    moved = view.curve().low
    view.keyPressEvent(press)
    assert view.curve().low > moved


def test_the_axes_hold_still_while_a_handle_is_held(qtbot) -> None:
    """A rescale mid-drag would slide the curve out from under the cursor."""
    view = a_view(qtbot, Desirability("MW", "maximize", 260, 480))
    start = where(view, "high")
    qtbot.mousePress(view, Qt.MouseButton.LeftButton, pos=start)
    domain = view._domain
    qtbot.mouseMove(view, start + QPoint(60, 0))
    assert view.is_dragging() and view._domain == domain
    qtbot.mouseRelease(view, Qt.MouseButton.LeftButton, pos=start)
    assert view._domain != domain  # and catches up once let go
