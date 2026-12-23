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
"""Data ▸ Macros: recording what the user runs, saving it, and running it on another table."""

from __future__ import annotations

import pytest
from PySide6.QtWidgets import QLabel

from chemsuite.apps.table.document.macros.menu import COMMAND, KEPT, library
from chemsuite.apps.table.document.macros.run_dialog import RunMacroDialog
from chemsuite.apps.table.macros.model import Macro, Step
from chemsuite.ui.shell import ask, commands
from tests.gui import gui

from .test_macros import a_table, descriptors, show

pytestmark = gui


def formula(window, qtbot, text: str, name: str) -> None:
    """The Calculator, run as the user does."""
    dialog = window.open_tool("calculator")
    dialog.edit.setPlainText(text)
    dialog.name.setText(name)
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=30_000)


def saved(window, qtbot, monkeypatch, name: str = "Mine") -> Macro:
    """Stop recording, naming it *name*."""
    monkeypatch.setattr(ask, "text", lambda *a, **k: name)
    window.macros.toggle_recording()
    qtbot.waitUntil(lambda: not window.macros.recorder.active, timeout=30_000)
    return next(m for m in library().macros().values() if m.name == name)


def play(window, qtbot, name: str = "Mine") -> None:
    action = next(a for a in window.macros.saved.values() if a.text() == name)
    action.trigger()


def done(window, qtbot) -> None:
    qtbot.waitUntil(lambda: window.macros.runner is None, timeout=60_000)


@pytest.fixture
def recorded(window, qtbot, monkeypatch) -> Macro:
    show(window, a_table())
    window.macros.toggle_recording()
    formula(window, qtbot, "pIC50 * 2", "Double")
    formula(window, qtbot, "Double + 1", "More")
    return saved(window, qtbot, monkeypatch)


def test_a_recording_is_saved_and_runs_on_another_table(window, qtbot, recorded) -> None:
    assert [(s.title, s.inputs, s.outputs) for s in recorded.steps] == [
        ("Calculator", {"pIC50": "number"}, ("Double",)),
        ("Calculator", {"Double": "number"}, ("More",)),
    ]
    assert window.macros.strip.isHidden()
    show(window, a_table())
    play(window, qtbot)
    assert window.macros.runner is not None
    done(window, qtbot)
    table = window.workspace.table
    assert float(table.cell("More", int(table.oids[0]))) == 11
    assert "finished: 2 steps" in window.statusBar().currentMessage()


def test_missing_columns_are_asked_for_before_anything_runs(window, qtbot, recorded) -> None:
    table = a_table("Structure", "Potency")
    show(window, table)
    play(window, qtbot)
    dialog = next(d for d in window._dialogs if isinstance(d, RunMacroDialog))
    assert list(dialog.boxes) == ["pIC50"]  # not Double, which the macro writes itself
    assert not dialog.primary.isEnabled() and "Choose" in dialog.status.text()
    assert dialog.boxes["pIC50"].count() == 1  # number columns only
    dialog.boxes["pIC50"].setCurrentText("Potency")
    assert dialog.primary.text() == "Run 2 Steps"
    dialog.accept()
    done(window, qtbot)
    assert float(table.cell("More", int(table.oids[0]))) == 11


def test_a_table_without_such_a_column_cannot_run_it(window, qtbot, recorded) -> None:
    table = a_table()
    table.remove_columns(["pIC50"])
    show(window, table)
    play(window, qtbot)
    dialog = next(d for d in window._dialogs if isinstance(d, RunMacroDialog))
    assert "this table has none" in dialog.status.text() and not dialog.primary.isEnabled()


def test_an_undone_step_is_left_out_and_a_redone_one_is_back(window, qtbot) -> None:
    show(window, a_table())
    recorder = window.macros.recorder
    window.macros.toggle_recording()
    formula(window, qtbot, "pIC50 * 2", "Double")
    formula(window, qtbot, "pIC50 * 3", "Triple")
    window.undo()
    assert [s.outputs for s in recorder.steps()] == [("Double",)]
    window.redo()
    assert len(recorder.steps()) == 2
    window.undo()
    formula(window, qtbot, "pIC50 * 4", "Four")  # Triple can no longer be redone
    assert [s.outputs for s in recorder.steps()] == [("Double",), ("Four",)]
    recorder.discard()


def test_what_cannot_be_replayed_is_named(window, qtbot, monkeypatch) -> None:
    show(window, a_table())
    window.macros.toggle_recording()
    table = window.workspace.table
    table.set_cells("pIC50", [int(table.oids[0])], ["9"], label="Edit pIC50")
    formula(window, qtbot, "pIC50 * 2", "Double")
    assert window.macros.recorder.not_recorded() == ["Edit pIC50"]
    assert "Not recorded: Edit pIC50" in window.macros.strip.recording.toolTip()
    assert len(saved(window, qtbot, monkeypatch).steps) == 1
    assert "not recorded: Edit pIC50" in window.statusBar().currentMessage()


def test_results_are_traced_to_their_own_step(window, qtbot) -> None:
    """Two dialogs run one after the other before either has finished."""
    show(window, a_table())
    recorder = window.macros.recorder
    window.macros.toggle_recording()
    first = window.open_tool("descriptors")
    descriptors(first)
    second = window.open_tool("calculator")
    second.edit.setPlainText("pIC50 * 2")
    second.name.setText("Double")
    first.accept()
    second.accept()
    qtbot.waitUntil(lambda: not (first.job.running or second.job.running), timeout=60_000)
    one, two = recorder.steps()
    assert two.outputs == ("Double",)
    assert len(one.outputs) == 4 and "Double" not in one.outputs
    recorder.discard()


def test_stopping_waits_for_the_running_step(window, qtbot, monkeypatch) -> None:
    show(window, a_table())
    window.macros.toggle_recording()
    dialog = window.open_tool("descriptors")
    descriptors(dialog)
    dialog.accept()
    assert dialog.job.running
    (step,) = saved(window, qtbot, monkeypatch).steps
    assert len(step.outputs) == 4


def test_cancelling_the_name_goes_on_recording(window, qtbot, monkeypatch) -> None:
    show(window, a_table())
    window.macros.toggle_recording()
    formula(window, qtbot, "pIC50 * 2", "Double")
    monkeypatch.setattr(ask, "text", lambda *a, **k: None)
    window.macros.toggle_recording()
    qtbot.wait(20)
    recorder = window.macros.recorder
    assert recorder.active and len(recorder.steps()) == 1
    formula(window, qtbot, "Double * 2", "Four")
    assert len(saved(window, qtbot, monkeypatch).steps) == 2


def test_a_recording_outlives_its_window(window, qtbot) -> None:
    show(window, a_table())
    window.macros.toggle_recording()
    formula(window, qtbot, "pIC50 * 2", "Double")
    window.macros.window_closing()
    (kept,) = library().macros().values()
    assert kept.name == KEPT and len(kept.steps) == 1


def test_a_run_that_stops_says_why_and_goes_on_from_there(window, qtbot, recorded) -> None:
    show(window, a_table())
    first, second = recorded.steps
    needs = Step(second.kind, "Later", second.settings, {"Double": "number", "Extra": "number"})
    macros = window.macros
    macros.begin(Macro("Halves", (first, needs)), {})
    done(window, qtbot)
    assert any("Extra" in label.text() for label in macros.problem_box.findChildren(QLabel))
    assert macros._continue.isVisible() and "Step 2" in macros._continue.text()
    table = window.workspace.table
    table.add_column("Extra", ["1"] * len(table))
    table.convert_column("Extra", "number")
    macros.problem_box.reject()
    macros._continue.trigger()
    done(window, qtbot)
    assert "More" in table and "Double (2)" not in table
    assert not macros._continue.isVisible()


def test_a_saved_macro_is_a_command_in_every_window(window, qtbot, recorded, monkeypatch) -> None:
    (macro_id,) = window.macros.saved
    assert commands.command(COMMAND + macro_id).title == "Mine"
    other = window.new_window()
    assert macro_id in other.macros.saved
    monkeypatch.setattr(ask, "choose", lambda *a, **k: "Mine")
    monkeypatch.setattr(ask, "text", lambda *a, **k: "Yours")
    window.macros.rename()
    assert other.macros.saved[macro_id].text() == "Yours"  # the same id, so its shortcut stays
    monkeypatch.setattr(ask, "choose", lambda *a, **k: "Yours")
    window.macros.delete()
    assert not other.macros.saved and commands.command(COMMAND + macro_id) is None


def test_a_damaged_file_does_not_hide_the_others(window, qtbot, recorded) -> None:
    (library().folder / "bad.json").write_text("{", encoding="utf-8")
    assert [m.name for m in library().macros().values()] == ["Mine"]
    assert (library().folder / "bad.json").exists()


def test_nothing_records_while_a_macro_runs(window, qtbot, recorded) -> None:
    show(window, a_table())
    play(window, qtbot)
    window.macros.toggle_recording()
    assert not window.macros.recorder.active
    done(window, qtbot)
