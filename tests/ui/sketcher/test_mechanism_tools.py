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
"""Drawing a mechanism with the mouse: curved arrows, lone pairs and their handles."""

from __future__ import annotations

import math

import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest

from chemsuite.chem.sketch.convert import from_text
from chemsuite.chem.sketch.mechanisms import CurvedArrow, LonePair
from chemsuite.ui.sketcher import SketcherDialog
from chemsuite.ui.sketcher.annotation_tools import CurvedArrowTool, LonePairTool
from chemsuite.ui.sketcher.canvas import Hit
from chemsuite.ui.sketcher.tools import SelectTool


@pytest.fixture
def canvas(qapp, qtbot):
    window = SketcherDialog("", reactions=True)
    window.show()
    qtbot.waitExposed(window)
    window.canvas.set_sketch(from_text("CC=O"))
    window.canvas.fit()
    yield window.canvas
    window.close()


def drag(canvas, start, end) -> None:
    a, b = canvas.to_screen(start).toPoint(), canvas.to_screen(end).toPoint()
    QTest.mousePress(canvas, Qt.MouseButton.LeftButton, pos=a)
    QTest.mouseMove(canvas, (a + b) / 2)
    QTest.mouseMove(canvas, b)
    QTest.mouseRelease(canvas, Qt.MouseButton.LeftButton, pos=b)


def click(canvas, at) -> None:
    QTest.mouseClick(canvas, Qt.MouseButton.LeftButton, pos=canvas.to_screen(at).toPoint())


def notes(canvas):
    return list(canvas.sketch.annotations.values())


def test_a_pair_then_an_arrow_from_it(canvas):
    oxygen = next(a for a, atom in canvas.sketch.atoms.items() if atom.symbol == "O")
    bond = next(b for b in canvas.sketch.bonds.values() if oxygen not in (b.begin, b.end))
    canvas.set_tool(LonePairTool())
    click(canvas, canvas.sketch.atoms[oxygen].pos)
    ((nid, pair),) = canvas.sketch.annotations.items()
    assert isinstance(pair, LonePair) and pair.atom == oxygen
    a, b = canvas.sketch.atoms[bond.begin].pos, canvas.sketch.atoms[bond.end].pos
    canvas.set_tool(CurvedArrowTool())
    drag(canvas, pair.center, ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2))
    arrow = notes(canvas)[1]
    assert (arrow.pair, arrow.start) == (nid, ()) and set(arrow.end) == {bond.begin, bond.end}
    assert not arrow.half
    before = arrow.bulge
    click(canvas, arrow.handles()[1])
    assert notes(canvas)[1].bulge == pytest.approx(-before)
    canvas.undo()
    canvas.undo()
    assert notes(canvas) == [pair]


def test_a_drag_back_to_the_same_atom_draws_nothing(canvas):
    canvas.set_tool(CurvedArrowTool(half=True))
    at = canvas.sketch.atoms[1].pos
    drag(canvas, at, (at[0] + 0.1, at[1]))
    assert not notes(canvas) and not canvas.previewing


def test_a_new_arrow_curves_away_from_lone_pairs(canvas):
    oxygen = next(a for a, atom in canvas.sketch.atoms.items() if atom.symbol == "O")
    carbon = canvas.sketch.neighbors(oxygen)[0]
    (ox, oy), (cx, cy) = canvas.sketch.atoms[oxygen].pos, canvas.sketch.atoms[carbon].pos
    for side in (1, -1):
        angle = math.atan2(oy - cy, ox - cx) + side * math.pi / 2
        canvas.edit("x", lambda ch, a=angle: ch.add_annotation(LonePair(ox, oy, oxygen, a)))
        canvas.set_tool(CurvedArrowTool())
        drag(canvas, ((ox + cx) / 2, (oy + cy) / 2), (ox, oy))
        assert notes(canvas)[1].bulge * side < 0
        canvas.undo()
        canvas.undo()


def test_handles_bend_and_reattach(canvas):
    canvas.set_tool(CurvedArrowTool(half=True))
    x, y = canvas.sketch.atoms[1].pos
    drag(canvas, (x, y + 2.5), (x + 2.5, y + 2.5))
    ((nid, arrow),) = canvas.sketch.annotations.items()
    assert arrow.half and not arrow.start and not arrow.end
    canvas.set_tool(SelectTool())
    canvas.select_objects([nid])
    middle = arrow.handles()[1]
    drag(canvas, middle, (middle[0], y + 3.6))
    ((_, bent),) = canvas.sketch.annotations.items()
    assert bent.handles()[1][1] == pytest.approx(y + 3.6, abs=0.05) and bent.via != arrow.via
    drag(canvas, bent.handles()[0], (x, y))
    ((_, held),) = canvas.sketch.annotations.items()
    assert held.start == (1,) and (held.x0, held.y0) == (x, y)
    canvas.undo()
    assert notes(canvas) == [bent]


def test_the_menu_of_an_arrow(canvas):
    canvas.edit("x", lambda ch: ch.add_annotation(CurvedArrow(0, 3, 2, 3)))
    ((nid, _),) = canvas.sketch.annotations.items()

    def pick(*titles):
        menu = canvas.context_menu(Hit("annotation", nid))
        for title in titles[:-1]:
            menu = next(a for a in menu.actions() if a.text() == title).menu()
        next(a for a in menu.actions() if a.text() == titles[-1]).trigger()

    pick("Arrow", "One Electron (Fishhook)")
    pick("Flip Curve")
    (arrow,) = notes(canvas)
    assert arrow.half and arrow.bulge < 0
    pick("Delete")
    assert not notes(canvas)


def test_copying_a_molecule_takes_its_pairs_along(canvas):
    canvas.set_tool(LonePairTool())
    oxygen = next(a for a, atom in canvas.sketch.atoms.items() if atom.symbol == "O")
    click(canvas, canvas.sketch.atoms[oxygen].pos)
    canvas.select_atoms(canvas.sketch.atoms)
    assert canvas.copy() and canvas.paste()
    pairs = notes(canvas)
    assert len({p.atom for p in pairs}) == 2 and math.dist(pairs[0].center, pairs[1].center) > 0.5
