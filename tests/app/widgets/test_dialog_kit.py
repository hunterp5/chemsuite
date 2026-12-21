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

import ast
from pathlib import Path

from tests.gui import gui

#: the repo's own package, scanned as source (no tool module is imported to find a dialog)
PACKAGE = Path(__file__).resolve().parents[3] / "chemsuite"

pytestmark = gui


def _dialog(qtbot, rows: int):
    from PySide6.QtWidgets import QLineEdit

    from chemsuite.app.widgets.dialogs.kit import ToolDialog

    dialog = ToolDialog(None, "Test")
    qtbot.addWidget(dialog)
    section = dialog.section("Method")
    fields = [section.row(f"Field {i}", QLineEdit()) for i in range(rows)]
    return dialog, section, fields


#: Qt virtuals a dialog is meant to override, and QDialog's own slots
INTENDED = {
    "accept",
    "reject",
    "done",
    "close",
    "show",
    "hide",
    "setVisible",
    "event",
    "eventFilter",
    "sizeHint",
    "minimumSizeHint",
    "hasHeightForWidth",
    "heightForWidth",
    "render",
    "closeEvent",
    "showEvent",
    "hideEvent",
    "resizeEvent",
    "changeEvent",
    "paintEvent",
    "keyPressEvent",
    "enterEvent",
    "leaveEvent",
    "contextMenuEvent",
    "wheelEvent",
    "focusInEvent",
    "focusOutEvent",
    "dragEnterEvent",
    "dropEvent",
    "mousePressEvent",
    "mouseMoveEvent",
    "mouseReleaseEvent",
    "mouseDoubleClickEvent",
}


def test_no_tool_dialog_shadows_a_qwidget_method() -> None:
    """A dialog's own method must not take the name of one QWidget already has.

    ``ToolDialog.room_for_sections`` calls ``self.screen()``; a tool that defined its own
    ``screen(search)`` broke every dialog it owned from inside Qt's event loop, where the
    TypeError became a crash rather than a traceback. Any such name is the same trap waiting
    for the next line of shared code: give the method a name of its own.
    """
    from PySide6.QtWidgets import QWidget

    qt_names = {n for n in dir(QWidget) if not n.startswith("_")} - INTENDED
    clashes = []
    for path in sorted(PACKAGE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not isinstance(node, ast.ClassDef) or not _is_tool_dialog(node):
                continue
            for item in node.body:
                if isinstance(item, ast.FunctionDef) and item.name in qt_names:
                    clashes.append(f"{path.name}:{item.lineno} {node.name}.{item.name}")
    assert not clashes, "these take the name of a QWidget method: " + ", ".join(clashes)


def _is_tool_dialog(node: ast.ClassDef) -> bool:
    names = [b.attr if isinstance(b, ast.Attribute) else getattr(b, "id", "") for b in node.bases]
    return any(name.endswith("Dialog") for name in names)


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


def test_output_choice_writes_to_source_or_a_named_new_column(qtbot) -> None:
    from chemsuite.app.widgets.dialogs import OutputChoice

    dialog, section, _fields = _dialog(qtbot, 0)
    base = ["SMILES"]
    choice = OutputChoice(section, lambda: f"{base[0]} (Done)")
    seen = []
    choice.changed.connect(lambda: seen.append(True))
    assert not choice.in_place()  # every dialog opens on New Column
    assert choice.name() == "SMILES (Done)" and choice.target("SMILES") == "SMILES (Done)"
    assert choice.overwrite("SMILES") is False
    choice.set_name("  Clean  ")
    assert choice.name() == "Clean" and seen
    base[0] = "Mol"
    choice.set_name("")
    choice.update()
    assert choice.name_field.placeholderText() == "Mol (Done)" == choice.name()
    choice.set_in_place(True)
    assert choice.target("Mol") == "Mol" and choice.overwrite("Mol") == {"Mol"}
    assert not section.is_row_visible(choice.name_field)
    choice.set_visible(False)
    assert not section.is_row_visible(choice.write_to)
    only_name = OutputChoice(section, "Poses", source=False)
    only_name.set_in_place(True)  # no Source to choose
    assert only_name.write_to is None and not only_name.in_place()
    assert only_name.target("Mol") == "Poses"


def test_a_problem_never_resizes_the_dialog(qtbot) -> None:
    dialog, _section, _fields = _dialog(qtbot, 3)
    dialog.show()
    qtbot.waitExposed(dialog)
    size = dialog.size()
    dialog.report("There are no rows to cluster.")
    qtbot.wait(20)
    assert dialog.footer.isVisible() and dialog.size() == size
    dialog.report("")
    qtbot.wait(20)
    assert not dialog.footer.isVisible() and dialog.size() == size


def test_folded_sections_come_last_and_a_long_label_moves_every_field(qtbot) -> None:
    from PySide6.QtCore import QPoint
    from PySide6.QtWidgets import QLineEdit

    dialog, _section, fields = _dialog(qtbot, 1)
    more = dialog.section("More Options", collapsed=True)
    output = dialog.section("Output")
    other = output.row("A label much longer than the others", QLineEdit())
    dialog.show()
    qtbot.waitExposed(dialog)
    assert output.y() < more.y()
    lefts = {f.mapTo(dialog, QPoint(0, 0)).x() for f in (fields[0], other)}
    assert len(lefts) == 1


def test_a_workbench_has_its_settings_beside_the_stage_and_resizes(qtbot) -> None:
    from PySide6.QtCore import QPoint
    from PySide6.QtWidgets import QLineEdit, QListWidget

    from chemsuite.app.widgets.dialogs.kit import ToolDialog

    dialog = ToolDialog(None, "Test")
    qtbot.addWidget(dialog)
    stage = dialog.workbench()
    table = QListWidget()
    stage.addWidget(table)
    more = dialog.section("More Options", collapsed=True)
    first = dialog.section("Input")
    field = first.row("Name", QLineEdit())
    dialog.show()
    qtbot.waitExposed(dialog)
    assert first.y() < more.y()
    assert table.mapTo(dialog, QPoint(0, 0)).x() > field.mapTo(dialog, QPoint(0, 0)).x() + 300
    width = table.width()
    dialog.resize(dialog.width() + 200, dialog.height() + 100)
    qtbot.waitUntil(lambda: table.width() == width + 200)
