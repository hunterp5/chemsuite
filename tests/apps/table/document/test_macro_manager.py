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
"""Manage Macros: the saved macros and their steps, changed and run."""

from __future__ import annotations

import pytest
from PySide6.QtCore import QModelIndex, Qt
from PySide6.QtWidgets import QFileDialog

from chemsuite.apps.table.document.macros.file_settings import StepFilesDialog
from chemsuite.apps.table.document.macros.manager import ManageMacrosDialog
from chemsuite.apps.table.document.macros.menu import library
from chemsuite.apps.table.macros.files import APPEND, EXPORT, MARK, MERGE, files_of
from chemsuite.apps.table.macros.model import Macro, Step
from chemsuite.ui.shell import ask
from chemsuite.ui.widgets.dialogs import ToolDialog
from tests.gui import gui

from .test_macro_recording import done, formula, saved
from .test_macros import a_table, cells, show

pytestmark = gui


def manage(window) -> ManageMacrosDialog:
    window.macros.manage()
    return next(d for d in window._dialogs if isinstance(d, ManageMacrosDialog))


def the_macro() -> Macro:
    (macro,) = library().macros().values()
    return macro


def lines(dialog) -> list[str]:
    return [dialog.steps.item(row).text() for row in range(dialog.steps.count())]


def tick(dialog, row: int, on: bool) -> None:
    state = Qt.CheckState.Checked if on else Qt.CheckState.Unchecked
    dialog.steps.item(row).setCheckState(state)


def move(dialog, row: int, to: int) -> None:
    """What dropping a step does."""
    assert dialog.steps.model().moveRow(QModelIndex(), row, QModelIndex(), to)


def opened(window) -> ToolDialog:
    return window._dialogs[-1]


@pytest.fixture
def two(window, qtbot, monkeypatch) -> ManageMacrosDialog:
    show(window, a_table())
    window.macros.toggle_recording()
    formula(window, qtbot, "pIC50 * 2", "Double")
    formula(window, qtbot, "Double + 1", "More")
    saved(window, qtbot, monkeypatch)
    show(window, a_table())
    return manage(window)


def test_steps_are_turned_off_and_reordered(window, qtbot, two) -> None:
    assert lines(two) == ["1. Calculator → Double", "2. Calculator → More"]
    assert two.steps.item(1).icon().isNull()
    tick(two, 0, False)
    assert [s.enabled for s in the_macro().steps] == [False, True]
    assert "turned off" in two.steps.item(1).toolTip() and not two.steps.item(1).icon().isNull()
    tick(two, 0, True)
    assert two.steps.item(1).icon().isNull()

    move(two, 0, 2)
    assert lines(two) == ["1. Calculator → More", "2. Calculator → Double"]
    assert [s.outputs for s in the_macro().steps] == [("More",), ("Double",)]
    assert "“Double” is made by step 2, which comes later" in two.steps.item(0).toolTip()
    move(two, 1, 0)
    assert lines(two)[0] == "1. Calculator → Double" and two.steps.item(1).icon().isNull()

    tick(two, 0, False)
    tick(two, 1, False)
    assert not two.primary.isEnabled() and "turned on" in two.status.text()


def test_a_changed_step_runs_as_changed_and_later_steps_find_its_column(window, qtbot, two) -> None:
    two.steps.setCurrentRow(0)
    two.edit_button.click()
    dialog = opened(window)
    assert dialog.primary.text() == "Save Step"
    dialog.edit.setPlainText("[pIC50] * 10")
    dialog.name.setText("Tenfold")
    dialog.accept()
    first, _second = the_macro().steps
    assert first.outputs == ("Double",) and first.called == {"Double": "Tenfold"}
    assert lines(two)[0] == "1. Calculator → Tenfold"
    two.edit_button.click()  # and once more, from the changed name
    opened(window).name.setText("Ten")
    opened(window).accept()
    assert the_macro().steps[0].called == {"Double": "Ten"}
    two.accept()
    done(window, qtbot)
    found = cells(window.workspace.table)
    assert float(found["Ten"][0]) == 50 and float(found["More"][0]) == 51


def test_a_step_changed_meanwhile_is_not_written_over(window, two, monkeypatch) -> None:
    told = []
    monkeypatch.setattr(ask, "tell", lambda *a, **k: told.append(a[2]))
    monkeypatch.setattr(ask, "confirm", lambda *a, **k: True)
    two.steps.setCurrentRow(1)
    two.edit_button.click()
    editor = opened(window)
    two.remove_button.click()
    editor.accept()
    assert len(told) == 1 and lines(two) == ["1. Calculator → Double"]
    two.steps.setCurrentRow(0)
    two.edit_button.click()
    window.macros.save(Macro("Other", ()))  # and one that only moved is
    macro_id, mine = next((i, m) for i, m in library().macros().items() if m.name == "Mine")
    sort = Step("rows.sort", "Clear Sort", {"keys": []}, {})
    window.macros.save(Macro("Mine", (sort, *mine.steps)), macro_id)
    opened(window).name.setText("Twice")
    opened(window).accept()
    mine = next(m for m in library().macros().values() if m.name == "Mine")
    assert [s.called for s in mine.steps] == [{}, {"Double": "Twice"}] and len(told) == 1


def test_macros_are_renamed_deleted_and_followed_in_every_window(window, two, monkeypatch) -> None:
    other = window.new_window()
    second = manage(other)
    monkeypatch.setattr(ask, "text", lambda *a, **k: "Yours")
    two.rename_button.click()
    assert the_macro().name == "Yours" and second.list.item(0).text() == "Yours"
    monkeypatch.setattr(ask, "confirm", lambda *a, **k: False)
    two.delete_button.click()
    assert library().macros()
    monkeypatch.setattr(ask, "confirm", lambda *a, **k: True)
    second.delete_button.click()
    assert not library().macros() and not two.list.count() and not two.steps.count()
    assert not two.rename_button.isEnabled() and not two.primary.isEnabled()
    second.reject()


def test_a_change_that_is_not_saved_is_not_shown(window, two, monkeypatch) -> None:
    def full(*_args, **_kwargs):
        raise OSError("disk full")

    monkeypatch.setattr(type(library()), "save", full)
    monkeypatch.setattr(ask, "tell", lambda *a, **k: None)
    tick(two, 0, False)
    assert two.steps.item(0).checkState() == Qt.CheckState.Checked


def test_running_waits_for_a_recording(window, two) -> None:
    window.macros.toggle_recording()
    assert not two.primary.isEnabled() and "recording" in two.status.text()
    window.macros.recorder.discard()
    assert two.primary.isEnabled()


def test_a_steps_file_is_changed_or_asked_for(window, tmp_path, monkeypatch) -> None:
    show(window, a_table())
    text = {"file": str(tmp_path / "a.txt"), "rows": "all", "delimiter": "\t", "header": True}
    gone = str(tmp_path / "gone" / "b.csv")  # a whole path on every system
    merge = {"file": gone, "column": "ID", "other_column": "ID", "replace": True,
             "add_unmatched": True}  # fmt: skip
    steps = (
        Step(EXPORT, "Export TXT", text, {}),
        Step(MERGE, "Merge File", merge, {"ID": "text"}),
        Step(APPEND, "Append File", {"file": "c.csv"}, {}),
        Step("tool.enumerate", "Enumerate", {"r1": f"{MARK}/gone/d.sdf"}, {}),
        Step("rows.sort", "Clear Sort", {"keys": []}, {}),
    )
    window.macros.save(Macro("Files", steps))
    dialog = manage(window)

    dialog.steps.setCurrentRow(0)
    dialog.edit_button.click()
    editor = opened(window)
    assert isinstance(editor, StepFilesDialog) and editor.recorded["delimiter"].read() == "\t"
    editor.recorded["rows"].write("visible")
    editor.recorded["delimiter"].write(",")
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(tmp_path / "z"), ""))
    editor.files["file"].button.click()
    editor.accept()
    wanted = {"file": str(tmp_path / "z.txt"), "rows": "visible", "delimiter": ",", "header": True}
    assert the_macro().steps[0].settings == wanted

    dialog.steps.setCurrentRow(1)
    dialog.edit_button.click()
    editor = opened(window)
    assert "not found" in editor.status.text() and not editor.primary.isEnabled()
    editor.ask["file"].setChecked(True)
    editor.recorded["replace"].write(False)
    editor.accept()
    assert the_macro().steps[1].settings == {**merge, "file": "b.csv", "replace": False}

    dialog.steps.setCurrentRow(2)
    dialog.edit_button.click()
    assert opened(window).ask["file"].isChecked()
    opened(window).accept()
    assert the_macro().steps[2] == steps[2]

    dialog.steps.setCurrentRow(3)
    dialog.files_button.click()
    opened(window).ask["r1"].setChecked(True)
    opened(window).accept()
    assert the_macro().steps[3].settings == {"r1": f"{MARK}d.sdf"}
    assert files_of(the_macro().steps[3]) == {"r1": "d.sdf"}

    dialog.steps.setCurrentRow(4)
    assert not dialog.edit_button.isEnabled() and not dialog.files_button.isEnabled()
    assert dialog.remove_button.isEnabled()


def test_a_step_this_version_does_not_have_is_marked(window) -> None:
    show(window, a_table())
    window.macros.save(Macro("New", (Step("tool.none", "Odd", {}, {}),)))
    dialog = manage(window)
    assert "no such step" in dialog.steps.item(0).toolTip() and not dialog.edit_button.isEnabled()
