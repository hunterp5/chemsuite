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
"""Drawing brackets, lines and shapes with the mouse, and changing them."""

from __future__ import annotations

import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest

from chemsuite.chem.sketch.convert import from_text
from chemsuite.chem.sketch.shapes import Kind, Shape
from chemsuite.ui.sketcher import SketcherDialog
from chemsuite.ui.sketcher.annotation_tools import ShapeTool
from chemsuite.ui.sketcher.canvas import Hit
from chemsuite.ui.sketcher.tools import SelectTool


@pytest.fixture
def window(qapp, qtbot):
    window = SketcherDialog("", reactions=True)
    window.show()
    qtbot.waitExposed(window)
    window.canvas.set_sketch(from_text("CC=O"))
    window.canvas.fit()
    yield window
    window.close()


@pytest.fixture
def canvas(window):
    return window.canvas


def drag(canvas, start, end) -> None:
    a, b = canvas.to_screen(start).toPoint(), canvas.to_screen(end).toPoint()
    QTest.mousePress(canvas, Qt.MouseButton.LeftButton, pos=a)
    QTest.mouseMove(canvas, (a + b) / 2)
    QTest.mouseMove(canvas, b)
    QTest.mouseRelease(canvas, Qt.MouseButton.LeftButton, pos=b)


def notes(canvas):
    return list(canvas.sketch.annotations.values())


@pytest.mark.parametrize("kind", list(Kind))
def test_dragging_draws_from_corner_to_corner(canvas, kind):
    x, y = canvas.sketch.atoms[1].pos
    canvas.set_tool(ShapeTool(kind))
    drag(canvas, (x, y + 1.5), (x + 2, y + (1.5 if kind is Kind.LINE else 2.5)))
    (made,) = notes(canvas)
    assert made.kind is kind and made.width == pytest.approx(2, abs=0.05)
    assert made.height == pytest.approx(0 if kind is Kind.LINE else 1, abs=0.05)
    canvas.undo()
    assert not notes(canvas)


def test_a_line_keeps_to_steps_of_15_degrees(canvas):
    x, y = canvas.sketch.atoms[1].pos
    canvas.set_tool(ShapeTool(Kind.LINE, dashed=True))
    drag(canvas, (x, y + 1.5), (x + 2, y + 1.65))
    (line,) = notes(canvas)
    assert line.dashed and line.angle == pytest.approx(0, abs=1e-6)


def test_clicking_a_molecule_puts_brackets_round_it(canvas):
    canvas.set_tool(ShapeTool(Kind.SQUARE))
    spot = canvas.to_screen(canvas.sketch.atoms[1].pos).toPoint()
    QTest.mouseClick(canvas, Qt.MouseButton.LeftButton, pos=spot)
    (made,) = notes(canvas)
    x0, y0, x1, y1 = made.box()
    assert all(x0 < a.x < x1 and y0 < a.y < y1 for a in canvas.sketch.atoms.values())


def test_a_corner_drags_and_the_other_stays(canvas):
    x, y = canvas.sketch.atoms[1].pos
    canvas.edit("x", lambda ch: ch.add_annotation(
        Shape.between((x, y + 1.5), (x + 2, y + 2.5), Kind.RECTANGLE)))  # fmt: skip
    ((nid, made),) = canvas.sketch.annotations.items()
    canvas.set_tool(SelectTool())
    canvas.select_objects([nid])
    drag(canvas, made.handles()[0], (x - 0.5, y + 1.2))
    (now,) = notes(canvas)
    assert now.handles()[2] == pytest.approx(made.handles()[2])
    assert now.handles()[0] == pytest.approx((x - 0.5, y + 1.2), abs=0.05)


def test_a_frame_is_picked_by_its_line_and_not_its_inside(canvas):
    canvas.edit("x", lambda ch: ch.add_annotation(Shape(0, 5, 4, 3, Kind.RECTANGLE)))
    canvas.fit()
    ((nid, _),) = canvas.sketch.annotations.items()
    assert canvas.hit_at((0, 6.5)) == Hit("annotation", nid)
    assert canvas.hit_at((0, 5)) == Hit("")


def test_the_menu_of_a_shape(canvas):
    canvas.edit("x", lambda ch: ch.add_annotation(Shape(0, 5, 4, 3, Kind.RECTANGLE)))
    ((nid, _),) = canvas.sketch.annotations.items()

    def pick(*titles):
        menu = canvas.context_menu(Hit("annotation", nid))
        for title in titles[:-1]:
            menu = next(a for a in menu.actions() if a.text() == title).menu()
        next(a for a in menu.actions() if a.text() == titles[-1]).trigger()

    pick("Shape", "Ellipse")
    pick("Line", "Dashed")
    (made,) = notes(canvas)
    assert made.kind is Kind.ELLIPSE and made.dashed
    canvas.edit("x", lambda ch: ch.set_annotation(nid, Shape(0, 5, 4, 3, Kind.ROUND)))
    texts = [a.text() for a in canvas.context_menu(Hit("annotation", nid)).actions()]
    assert "Shape" in texts and "Line" not in texts  # brackets are always solid


def test_the_toolbar_menus_pick_a_shape(window):
    bar = window.toolbar
    for key, title, kind, dashed in (
        ("bracket", "Curly Brackets", Kind.CURLY, False),
        ("shape", "Dashed Ellipse", Kind.ELLIPSE, True),
    ):
        menu = bar.buttons[key].menu()
        next(a for a in menu.actions() if a.text() == title).trigger()
        tool = window.canvas.tool
        assert isinstance(tool, ShapeTool) and (tool.kind, tool.dashed) == (kind, dashed)
        assert bar.buttons[key].isChecked()
