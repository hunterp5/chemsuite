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
"""Column edits, sorting and filters in a macro: recorded from the window, run on another table."""

from __future__ import annotations

import pytest

from chemsuite.apps.table.document.macros.filters import FILTERS
from chemsuite.apps.table.document.macros.runner import DONE, ERROR
from chemsuite.apps.table.document.macros.step_settings import edit_step
from chemsuite.apps.table.macros import edits
from chemsuite.apps.table.macros.model import Macro
from chemsuite.apps.table.model.table.criteria import CriteriaSearch, Criterion
from tests.gui import gui

from .test_macro_recording import formula, saved
from .test_macros import a_table, cells, run, show

pytestmark = gui

OTHER = {"Structure": "SMILES", "pIC50": "Potency"}


def potent(window, low: float = 5.9) -> None:
    card = window.filter_column("pIC50")
    card.set_bounds(low, None)
    window.filters.apply_now()


def rows(window) -> list[int]:
    """The shown rows, in order, by position."""
    table = window.workspace.table
    return table.view().tolist()


@pytest.fixture
def recording(window):
    show(window, a_table())
    window.macros.toggle_recording()
    yield window
    window.macros.recorder.discard()


def test_column_edits_are_recorded_and_run(recording, qtbot, monkeypatch) -> None:
    window = recording
    table = window.workspace.table
    table.rename_column("pIC50", "Potency")
    window.columns.duplicate("Potency")
    formula(window, qtbot, "[Potency] * 2", "Double")
    window.columns.delete(["Potency copy"])
    macro = saved(window, qtbot, monkeypatch)
    assert [s.kind for s in macro.steps] == [
        edits.RENAME, edits.DUPLICATE, "tool.calculator", edits.DELETE,
    ]  # fmt: skip
    wanted = cells(table)
    show(window, a_table("SMILES", "Value"))
    outcome = run(window, qtbot, macro, names={"pIC50": "Value"}).outcome
    assert outcome.state == DONE
    assert list(cells(window.workspace.table).values()) == list(wanted.values())


def test_an_undone_edit_is_left_out(recording) -> None:
    window = recording
    recorder = window.macros.recorder
    window.workspace.table.rename_column("pIC50", "Potency")
    window.undo()
    assert not recorder.steps()
    window.redo()
    assert [s.kind for s in recorder.steps()] == [edits.RENAME]


def test_a_run_of_filter_changes_is_one_step_before_the_next(recording, qtbot) -> None:
    window = recording
    recorder = window.macros.recorder
    potent(window, 5.5)
    window.filters.remove_all()
    potent(window)
    window.columns.sort("pIC50", False)
    assert [s.kind for s in recorder.steps()] == [FILTERS, edits.SORT]  # not yet used, but counted
    formula(window, qtbot, "pIC50 * 2", "Double")
    potent(window, 6.4)
    kinds = [s.kind for s in recorder.steps()]
    assert kinds == [FILTERS, edits.SORT, "tool.calculator", FILTERS]
    first, *_rest, last = recorder.steps()
    assert first.settings["cards"][0]["low"] == 5.9 and len(last.settings["cards"]) == 2


def test_filters_put_back_as_they_were_are_no_step(recording) -> None:
    window = recording
    potent(window)
    window.filters.remove_all()
    assert not window.macros.recorder.steps()


def test_filters_on_when_recording_starts_are_no_step(window, qtbot) -> None:
    show(window, a_table())
    potent(window)
    window.macros.toggle_recording()
    recorder = window.macros.recorder
    assert not recorder.steps()
    window.show_all_rows()
    assert [s.title for s in recorder.steps()] == ["Show All Rows"]
    recorder.discard()


def test_renaming_a_filtered_and_sorted_column_adds_only_the_rename(recording) -> None:
    window = recording
    potent(window)
    window.columns.sort("pIC50", False)
    window.workspace.table.rename_column("pIC50", "Potency")
    steps = window.macros.recorder.steps()
    assert [s.kind for s in steps] == [FILTERS, edits.SORT, edits.RENAME]
    assert steps[0].inputs == {"pIC50": "number"}  # as it was called then


def set_all(window, qtbot) -> None:
    """A range card, a structure card, a search that names its column, and an advanced one."""
    potent(window, 5.2)
    card = window.filter_column("Structure", "structure")
    card.restore({"query": "N", "mode": "substructure"})
    window.search.focus()
    window.search.edit.setText("pIC50<6.6")
    window.search.apply_now()
    potency = Criterion("pIC50", "lt", "6.4")
    carbon = Criterion("Structure", "substructure", "[#6]")
    search = CriteriaSearch((potency, carbon))
    window.advanced_search.set_search(search)
    assert window.advanced_search.run("show"), window.advanced_search.status.text()
    qtbot.waitUntil(lambda: "advanced" in window.workspace.table.filters, timeout=30_000)
    qtbot.waitUntil(lambda: card.hits is not None, timeout=30_000)
    window.filters.apply_now()


def test_every_filter_is_set_again_under_other_names(recording, qtbot, monkeypatch) -> None:
    window = recording
    set_all(window, qtbot)
    window.columns.sort("pIC50", False)
    wanted = rows(window)
    assert 0 < len(wanted) < 8
    macro = saved(window, qtbot, monkeypatch)
    assert [s.kind for s in macro.steps] == [FILTERS, edits.SORT]
    assert set(macro.steps[0].inputs) == {"pIC50", "Structure"}

    show(window, a_table("SMILES", "Potency"))
    window.lists.lists.add("Mine", window.workspace.table.oids[:1])
    window.lists.show_only("Mine")  # replaced, like any filter that was on
    assert run(window, qtbot, macro, names=OTHER).outcome.state == DONE
    assert rows(window) == wanted
    assert window.search.is_open and "Potency" in window.search.edit.text()
    assert window.workspace.table.history.is_clean  # filters and sorting are not edits


def test_shown_rows_are_deleted_on_another_table(recording, qtbot, monkeypatch) -> None:
    window = recording
    potent(window)
    window.workspace.selection.set(window.workspace.table.visible_oids().tolist(), "test")
    window.delete_rows()
    window.show_all_rows()
    left = cells(window.workspace.table)
    macro = saved(window, qtbot, monkeypatch)
    assert [s.title for s in macro.steps] == ["Set Filters", "Delete Shown Rows", "Show All Rows"]
    show(window, a_table())
    assert run(window, qtbot, macro).outcome.state == DONE
    assert cells(window.workspace.table) == left and len(rows(window)) == len(left["pIC50"])

    show(window, a_table())
    alone = Macro("Alone", macro.steps[1:2])
    assert run(window, qtbot, alone).outcome.state == ERROR
    assert len(window.workspace.table) == 8


def test_hand_picked_rows_and_lists_are_only_named(recording) -> None:
    window = recording
    table = window.workspace.table
    window.workspace.selection.set([int(table.oids[0])], "test")
    window.delete_rows()
    window.lists.lists.add("Mine", table.oids[:3])
    window.lists.show_only("Mine")
    window.workspace.selection.set(table.visible_oids().tolist(), "test")
    window.delete_rows()  # every row shown, but another table has no such list
    recorder = window.macros.recorder
    assert not recorder.steps()
    assert recorder.not_recorded() == ["Delete 1 row", "Show Only “Mine”", "Delete 3 rows"]


def split(window) -> None:
    window.workspace.table.add_column("Assay", ["IC50 5"] * 8)
    dialog = window.split_column("Assay")
    dialog.delimiter.setCurrentIndex(dialog.delimiter.findData("custom"))
    dialog.custom.setText(" ")
    dialog.accept()


def join(window) -> None:
    dialog = window.join_columns(["pIC50", "Structure"])
    dialog.delimiter.setCurrentIndex(dialog.delimiter.findData("dot"))
    dialog.accept()


@pytest.mark.parametrize(("make", "outputs"), [
    (split, ("Assay_1", "Assay_2")), (join, ("pIC50_Structure",)),
])  # fmt: skip
def test_split_and_join_are_steps(recording, qtbot, monkeypatch, make, outputs) -> None:
    window = recording
    make(window)
    wanted = [cells(window.workspace.table)[name] for name in outputs]
    macro = saved(window, qtbot, monkeypatch)
    (step,) = macro.steps
    assert step.outputs == outputs
    other = a_table("SMILES", "Potency")
    other.add_column("Test", ["IC50 5"] * 8)
    show(window, other)
    names = {**OTHER, "Assay": "Test"}
    assert run_with_columns(window, qtbot, macro, names).outcome.state == DONE
    assert [cells(other)[name] for name in outputs] == wanted  # called as recorded

    show(window, a_table("Else", "Other"))
    changed = []
    dialog = edit_step(window, window.macros.find_tool(step.tool_id), step, changed.append)
    qtbot.addWidget(dialog)
    dialog.show()
    assert dialog.primary.isEnabled()
    dialog.accept()
    assert changed == [step]


def run_with_columns(window, qtbot, macro, names):
    from chemsuite.apps.table.document.macros.runner import MacroRunner

    runner = MacroRunner(window, macro, window.macros.find_tool, names=names)
    runner.start()
    qtbot.waitUntil(lambda: not runner.running, timeout=30_000)
    return runner


def test_the_search_text_follows_a_renamed_column(window) -> None:
    show(window, a_table())
    window.search.focus()
    window.search.edit.setText("pIC50>6 C")
    window.search.apply_now()
    shown = rows(window)
    window.workspace.table.rename_column("pIC50", "My Value")
    assert window.search.edit.text() == '"My Value">6 C'
    window.search.apply_now()
    assert rows(window) == shown
