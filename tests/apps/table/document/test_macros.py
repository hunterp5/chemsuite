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
"""A macro's steps run through the tools' own dialogs, never shown, and write what the user's
own run wrote (docs/MACRO_PLAN.md, M0)."""

from __future__ import annotations

import pytest

from chemsuite.apps.table.column_math.mpo import Desirability, MpoProfile
from chemsuite.apps.table.document.macros.runner import DONE, ERROR, STOPPED, MacroRunner
from chemsuite.apps.table.document.macros.step_settings import edit_step
from chemsuite.apps.table.macros.model import Macro, Step
from tests.gui import gui

pytestmark = gui

SMILES = ["CC(=O)O", "C1CCNCC1", "NCC(=O)O", "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1", "CCO", "CCCO"]


def a_table(structure: str = "Structure", number: str = "pIC50"):
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {structure: SMILES, number: [str(5 + i / 4) for i in range(len(SMILES))]}, undoable=False
    )
    table.convert_column(structure, "structure")
    table.history.mark_clean()
    return table


def show(window, table) -> None:
    from chemsuite.apps.table.document.main_window import Workspace

    window._install(Workspace(table))


def tools() -> dict:
    from chemsuite.apps.table.document.main_window import registered_tools

    return {tool.id: tool for tool in registered_tools()}


def built(window, tool_id: str):
    from chemsuite.apps.table.document.tool_api import ToolContext

    return tools()[tool_id].dialog(ToolContext(window))


def by_hand(window, qtbot, tool_id: str, set_up) -> Step:
    """Run a dialog as the user does, and the step it makes."""
    table = window.workspace.table
    before = list(table.column_names)
    dialog = built(window, tool_id)
    set_up(dialog)
    found = dialog.capture()
    dialog.accept()
    if dialog.job is not None:
        qtbot.waitUntil(lambda: not dialog.job.running, timeout=120_000)
    outputs = [name for name in table.column_names if name not in before]
    assert outputs
    inputs = {name: table.kind(name) for name in found.columns}
    return Step(f"tool.{tool_id}", tool_id, found.settings, inputs, tuple(outputs))


def run(window, qtbot, macro: Macro, **options) -> MacroRunner:
    """Run *macro* as read back from its file."""
    runner = MacroRunner(window, Macro.from_json(macro.to_json()), tools().get, **options)
    runner.start()
    qtbot.waitUntil(lambda: not runner.running, timeout=120_000)
    return runner


def cells(table) -> dict[str, list[str]]:
    return {
        n: list(table.column(n).displays(table.slots_of(table.oids))) for n in table.column_names
    }


def pka(dialog) -> None:
    dialog.ph.setValue(6.5)
    dialog.outputs["species"].setChecked(True)


def descriptors(dialog) -> None:
    dialog.set_checked([item.data(0, 256) for item in list(dialog._items())[:4]])


def calculator(dialog) -> None:
    dialog.edit.setPlainText("if(pic50 > 6, [pIC50] * 2, 0) + MW([structure])")
    dialog.name.setText("Sum")


def cluster_bits(dialog) -> None:
    dialog.features.set_fingerprint(
        "maccs" if dialog.features.kind.findData("maccs") >= 0 else None
    )
    dialog.method.setCurrentIndex(dialog.method.findData("jarvis_patrick"))
    dialog.neighbors.setValue(5)
    dialog.shared.setValue(2)
    dialog.output.setText("Group")


def cluster_numbers(dialog) -> None:
    dialog.features.use_numbers.setChecked(True)
    dialog.features.set_number_columns(["pIC50"])
    dialog.method.setCurrentIndex(dialog.method.findData("hierarchical"))
    dialog.k.setValue(3)


def cluster_scaffolds(dialog) -> None:
    dialog.features.use_extra.setChecked(True)


def mpo(dialog) -> None:
    curves = (
        Desirability("pIC50", "target", 5.0, 7.0, target=6.123456789),
        Desirability("pIC50", "sigmoid", 5.0, 6.5, steepness=2.0, weight=0.5),
    )
    dialog.set_profile(MpoProfile(curves, "arithmetic"))
    dialog.per_property.setChecked(True)


GATE = {
    "pka": ("predict_pka", pka),
    "descriptors": ("descriptors", descriptors),
    "calculator": ("calculator", calculator),
    "cluster-bits": ("cluster", cluster_bits),
    "cluster-numbers": ("cluster", cluster_numbers),
    "cluster-scaffolds": ("cluster", cluster_scaffolds),
    "mpo": ("mpo", mpo),
}


@pytest.mark.parametrize("case", GATE)
def test_a_replay_writes_what_the_run_wrote(window, qtbot, case) -> None:
    """The gate of M0, on a table with the same columns and on one that calls them otherwise."""
    tool_id, set_up = GATE[case]
    first = a_table()
    show(window, first)
    macro = Macro("Gate", (by_hand(window, qtbot, tool_id, set_up),))
    wanted = cells(first)

    show(window, a_table())
    assert run(window, qtbot, macro).outcome.state == DONE
    assert cells(window.workspace.table) == wanted

    show(window, a_table("SMILES", "Potency"))
    names = {"Structure": "SMILES", "pIC50": "Potency"}
    assert run(window, qtbot, macro, names=names).outcome.state == DONE
    assert list(cells(window.workspace.table).values()) == list(wanted.values())


@pytest.mark.parametrize("case", GATE)
def test_a_steps_settings_open_without_its_columns(window, qtbot, case) -> None:
    """Edit Settings on a table that has none of the step's columns gives the step back."""
    tool_id, set_up = GATE[case]
    show(window, a_table())
    step = by_hand(window, qtbot, tool_id, set_up)
    show(window, a_table("Other", "Else"))
    before = cells(window.workspace.table)
    saved: list[Step] = []
    dialog = edit_step(window, tools()[tool_id], step, saved.append)
    qtbot.addWidget(dialog)
    dialog.show()
    assert dialog.primary.text() == "Save Step" and dialog.primary.isEnabled()
    dialog.accept()
    assert saved == [step]
    assert cells(window.workspace.table) == before


def two_steps(window, qtbot) -> Macro:
    """A calculated column, and another made from it."""

    def first(dialog) -> None:
        dialog.edit.setPlainText("[pIC50] * 2")
        dialog.name.setText("Double")

    def second(dialog) -> None:
        dialog.edit.setPlainText("[Double] + 1")
        dialog.name.setText("More")

    steps = [by_hand(window, qtbot, "calculator", s) for s in (first, second)]
    return Macro("Two", tuple(steps))


def test_a_later_step_follows_a_column_written_under_another_name(window, qtbot) -> None:
    show(window, a_table())
    macro = two_steps(window, qtbot)
    table = a_table()
    table.add_rows({"Double": ["0"]}, undoable=False)
    show(window, table)
    assert run(window, qtbot, macro).outcome.state == DONE
    oid = int(table.oids[0])
    assert float(table.cell("Double (2)", oid)) == 10
    assert float(table.cell("More", oid)) == 11  # not from the column that was there before


def test_a_step_that_does_not_fit_ends_the_run_and_keeps_the_steps_before(window, qtbot) -> None:
    show(window, a_table())
    first, second = two_steps(window, qtbot).steps
    broken = Step(second.kind, "Broken", {**second.settings, "rows": "nowhere"}, second.inputs)
    show(window, a_table())
    outcome = run(window, qtbot, Macro("Broken", (first, broken, second))).outcome
    assert (outcome.state, outcome.step) == (ERROR, 1)
    assert "Rows" in outcome.problem
    assert "Double" in window.workspace.table and "More" not in window.workspace.table


def test_a_missing_column_is_named(window, qtbot) -> None:
    show(window, a_table())
    macro = two_steps(window, qtbot)
    show(window, a_table("Structure", "Potency"))
    outcome = run(window, qtbot, macro).outcome
    assert (outcome.state, outcome.step) == (ERROR, 0)
    assert "pIC50" in outcome.problem


def test_a_cancel_keeps_the_finished_steps(window, qtbot) -> None:
    show(window, a_table())
    macro = two_steps(window, qtbot)
    show(window, a_table())
    runner = MacroRunner(window, macro, tools().get)
    runner.stepStarted.connect(lambda at: at == 1 and runner.cancel())
    runner.start()
    qtbot.waitUntil(lambda: not runner.running, timeout=30_000)
    assert (runner.outcome.state, runner.outcome.step) == (STOPPED, 1)
    assert not runner._jobs  # the step it was canceled at never began
    assert "Double" in window.workspace.table and "More" not in window.workspace.table


def test_another_document_ends_the_run(window, qtbot) -> None:
    show(window, a_table())
    macro = two_steps(window, qtbot)
    runner = MacroRunner(window, macro, tools().get)
    runner.start()
    other = a_table()
    show(window, other)
    qtbot.waitUntil(lambda: not runner.running, timeout=30_000)
    assert runner.outcome.state == STOPPED
    assert "More" not in other


def test_a_replay_leaves_what_the_dialogs_open_with(window, qtbot) -> None:
    show(window, a_table())
    step = by_hand(window, qtbot, "descriptors", descriptors)
    dialog = built(window, "descriptors")
    dialog.set_checked(dialog.chosen_keys()[:1])
    kept = dialog.chosen_keys()
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=60_000)
    show(window, a_table())
    assert run(window, qtbot, Macro("One", (step,))).outcome.state == DONE
    assert built(window, "descriptors").chosen_keys() == kept
