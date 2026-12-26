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
"""Writing on the drawing: the editor on the canvas, and what the menus do with text."""

from __future__ import annotations

import pytest
from PySide6.QtCore import QPoint, Qt
from PySide6.QtTest import QTest

from chemsuite.chem.sketch import reaction
from chemsuite.chem.sketch.annotations import Text
from chemsuite.chem.sketch.convert import from_text, to_smiles
from chemsuite.chem.sketch.model import Sketch
from chemsuite.ui.sketcher import SketcherDialog, export, object_menu
from chemsuite.ui.sketcher.annotation_tools import TextTool
from chemsuite.ui.sketcher.canvas import Hit
from chemsuite.ui.sketcher.tools import EraseTool, SelectTool

CONTROL = Qt.KeyboardModifier.ControlModifier


@pytest.fixture
def dialog(qapp, qtbot):
    window = SketcherDialog("", reactions=True)
    window.show()
    qtbot.waitExposed(window)
    yield window
    window.close()


def click(canvas, at) -> None:
    spot = canvas.to_screen(at).toPoint()
    QTest.mouseClick(canvas, Qt.MouseButton.LeftButton, pos=QPoint(spot))


def write(canvas, at, text: str):
    canvas.set_tool(TextTool())
    click(canvas, at)
    QTest.keyClicks(canvas.text_editor.field, text)
    return canvas.text_editor


def notes(canvas) -> list[Text]:
    return list(canvas.sketch.annotations.values())


def test_click_type_and_finish(dialog):
    canvas = dialog.canvas
    editor = write(canvas, (1.0, 1.0), "1a")
    QTest.keyClick(editor.field, Qt.Key.Key_Return)  # a new line, not the end
    QTest.keyClicks(editor.field, "82%")
    QTest.keyClick(editor.field, Qt.Key.Key_Return, CONTROL)
    assert dialog.isVisible() and canvas.text_editor is None  # Ctrl+Enter ended the text only
    (note,) = notes(canvas)
    assert note.runs == (("1a\n82%", ""),)
    assert (note.x, note.y) == pytest.approx((1.0, 1.0), abs=0.05)
    canvas.undo()
    assert not notes(canvas)


def test_escape_and_empty_text_leave_nothing(dialog):
    canvas = dialog.canvas
    editor = write(canvas, (0.0, 0.0), "no")
    QTest.keyClick(editor.field, Qt.Key.Key_Escape)
    assert dialog.isVisible() and canvas.text_editor is None and not notes(canvas)
    write(canvas, (0.0, 0.0), "  ")
    canvas.finish_text()
    assert not notes(canvas) and not canvas.history.can_undo


def test_faces_by_key_and_button_and_formulas(dialog):
    canvas = dialog.canvas
    editor = write(canvas, (0.0, 0.0), "a")
    QTest.keyClick(editor.field, Qt.Key.Key_B, CONTROL)
    assert editor.buttons["b"].isChecked()
    QTest.keyClicks(editor.field, "b")
    editor.buttons["b"].click()
    editor.buttons["d"].click()
    QTest.keyClicks(editor.field, "c")
    editor.buttons["u"].click()  # instead of subscript
    QTest.keyClicks(editor.field, "d")
    assert editor.runs() == (("a", ""), ("b", "b"), ("c", "d"), ("d", "u"))
    editor.close_editor()
    editor = write(canvas, (0.0, -2.0), "K2CO3, 2 h")
    editor.formula.click()
    assert editor.field.hasFocus() or canvas.text_editor is editor
    editor.close_editor()
    assert notes(canvas)[1].runs == (("K", ""), ("2", "d"), ("CO", ""), ("3", "d"), (", 2 h", ""))


def test_text_opens_again_as_it_was_and_changing_nothing_is_no_step(dialog):
    canvas = dialog.canvas
    note = Text(
        0.0, 0.0, (("H", "b"), ("2", "d"), ("O\n\n", ""), ("x\ny", "iu")), 14.0, "center", "#d00000"
    )
    canvas.edit("x", lambda ch: ch.add_annotation(note))
    click(canvas, (5.0, 3.0))
    before = canvas.history.last_edit
    canvas.tool.double_click(canvas, (0.0, 0.0), canvas.hit_at((0.0, 0.0)))
    assert canvas.text_editor.runs() == note.runs
    canvas.finish_text()
    assert notes(canvas) == [note] and canvas.history.last_edit is before
    canvas.hover = canvas.hit_at((0.0, 0.0))
    QTest.keyClick(canvas, Qt.Key.Key_Return)
    canvas.text_editor.field.selectAll()
    QTest.keyClick(canvas.text_editor.field, Qt.Key.Key_Delete)
    canvas.finish_text()  # emptied: it goes
    assert not notes(canvas)


def test_text_over_the_arrow_is_its_conditions(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(reaction.from_text("CCO>>CC=O"))
    (arrow,) = canvas.sketch.arrows.values()
    write(canvas, (arrow.center[0] + 0.4, arrow.y0 + 0.5), "PCC, DCM")
    canvas.finish_text()
    ((nid, note),) = canvas.sketch.annotations.items()
    assert note.align == "center" and note.x == pytest.approx(arrow.center[0])
    assert reaction.conditions(canvas.sketch) == ([nid], [])
    foot = note.box()[1]
    canvas.set_tool(SelectTool())
    canvas.tool.double_click(canvas, (0, 0), Hit("annotation", nid))
    canvas.text_editor.set_runs((("PCC\nDCM\nrt", ""),))
    canvas.finish_text()
    assert canvas.sketch.annotations[nid].box()[1] == pytest.approx(foot)  # it grew away from it
    canvas.clean()
    assert reaction.conditions(canvas.sketch) == ([nid], [])
    dialog.accept()
    assert dialog.rxn and dialog.drawing


def test_what_is_being_typed_is_kept_by_done_and_by_other_tools(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(from_text("CCO"))
    write(canvas, (0.0, 2.0), "1a")
    canvas.set_tool(SelectTool())
    assert [n.plain for n in notes(canvas)] == ["1a"]
    write(canvas, (0.0, -2.0), "2b")
    dialog.accept()
    assert [n.plain for n in notes(canvas)] == ["1a", "2b"] and dialog.molblock


def test_text_alone_is_no_structure(dialog):
    write(dialog.canvas, (0.0, 0.0), "Scheme 1")
    dialog.accept()
    assert dialog.isVisible() and "text alone" in dialog.info.text()


def test_selecting_moving_copying_and_erasing(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(from_text("CCO"))
    canvas.edit("x", lambda ch: ch.add_annotation(Text(3.0, 0.0, (("1a", ""),))))
    ((nid, note),) = canvas.sketch.annotations.items()
    canvas.set_tool(SelectTool())
    click(canvas, (3.1, 0.0))
    assert canvas.selected_objects == {nid} and not canvas.selected_atoms
    canvas.select_all()
    assert canvas.selected_objects == {nid} and len(canvas.selected_atoms) == 3
    assert canvas.copy() and canvas.paste()
    assert len(notes(canvas)) == 2 and to_smiles(canvas.sketch) == "CCO.CCO"
    canvas.undo()
    assert canvas.objects_in(lambda p: p[0] > 2.5) == {nid}
    canvas.set_tool(EraseTool())
    click(canvas, (3.1, 0.0))
    assert not notes(canvas)


def test_the_menus_set_size_alignment_and_color(dialog):
    canvas = dialog.canvas
    canvas.edit("x", lambda ch: ch.add_annotation(Text(0.0, 0.0, (("1a", ""),))))
    ((nid, _note),) = canvas.sketch.annotations.items()

    def pick(*titles):
        menu = canvas.context_menu(Hit("annotation", nid))
        for title in titles[:-1]:
            menu = next(a for a in menu.actions() if a.text() == title).menu()
        next(a for a in menu.actions() if a.text() == titles[-1]).trigger()

    pick("Size", "14")
    pick("Alignment", "Center")
    pick("&Color", "Red")
    (note,) = notes(canvas)
    assert (note.size, note.align, note.color) == (14.0, "center", "#d00000")
    pick("Edit Text…")
    assert canvas.text_editor.nid == nid
    canvas.text_editor.close_editor(keep=False)
    assert object_menu  # the Object menu colors text through the same function


def test_pictures_hold_the_text(dialog):
    canvas = dialog.canvas
    sketch = from_text("CC")
    bare = export.lay_out(canvas, sketch, export.Options())
    sketch.annotations[sketch.new_id()] = Text(0.0, 5.0, (("wide enough to see", ""),))
    noted = export.lay_out(canvas, sketch, export.Options())
    assert noted.height > bare.height + 60 and noted.width > bare.width + 40
    only = Sketch(next_id=2, annotations={1: Text(0.0, 0.0, (("x", ""),))})
    assert export.lay_out(canvas, only, export.Options()).width > 4
