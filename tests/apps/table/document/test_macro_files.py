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
"""Append, Merge and Export in a macro, and macros given to others."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtWidgets import QFileDialog

from chemsuite.apps.table.document import file_actions
from chemsuite.apps.table.document.macros.menu import library
from chemsuite.apps.table.document.macros.run_dialog import RunMacroDialog
from chemsuite.apps.table.document.macros.runner import DONE, ERROR, MacroRunner
from chemsuite.apps.table.macros.files import APPEND, EXPORT, MERGE
from chemsuite.apps.table.macros.model import Macro, Step
from chemsuite.ui.shell import ask
from tests.gui import gui

from .test_macro_recording import done, formula, saved
from .test_macros import a_table, cells, show

pytestmark = gui


def pick(monkeypatch, path, how: str = "getOpenFileName") -> None:
    monkeypatch.setattr(QFileDialog, how, lambda *a, **k: (str(path), ""))


def quiet(window, qtbot) -> None:
    """Every job recorded so far has ended."""
    recorder = window.macros.recorder
    qtbot.waitUntil(lambda: not any(e.pending for e in recorder._entries), timeout=30_000)


def outcome(window, qtbot, macro, **options):
    macro = Macro.from_json(macro.to_json())
    runner = MacroRunner(window, macro, window.macros._tool, **options)
    runner.start()
    qtbot.waitUntil(lambda: not runner.running, timeout=60_000)
    return runner.outcome


@pytest.fixture
def recording(window):
    show(window, a_table())
    window.macros.toggle_recording()
    yield window
    window.macros.recorder.discard()


@pytest.fixture
def more(tmp_path) -> Path:
    path = tmp_path / "more.csv"
    path.write_text("Structure,pIC50,Batch\nCC(=O)O,9,1\nCCCCO,8,2\n")
    return path


def test_append_is_a_step_and_its_columns_are_followed(recording, qtbot, monkeypatch, more) -> None:
    window = recording
    pick(monkeypatch, more)
    file_actions.choose(window, merge=False)
    qtbot.waitUntil(lambda: "Batch" in window.workspace.table, timeout=30_000)
    quiet(window, qtbot)
    formula(window, qtbot, "Batch * 2", "Twice")
    macro = saved(window, qtbot, monkeypatch)
    assert [(s.kind, s.outputs) for s in macro.steps] == [
        (APPEND, ("Batch",)), ("tool.calculator", ("Twice",)),
    ]  # fmt: skip
    wanted = cells(window.workspace.table)
    show(window, a_table())
    assert outcome(window, qtbot, macro).state == DONE
    assert cells(window.workspace.table) == wanted

    table = a_table()
    table.add_column("Batch", ["3"] * len(table), kind="number")
    show(window, table)  # the file's column is here already: nothing new, and nothing lost
    assert outcome(window, qtbot, macro).state == DONE
    assert cells(table)["Twice"][-1] == "4"


def test_merge_is_a_step_with_its_choices(recording, qtbot, monkeypatch, more) -> None:
    window = recording
    pick(monkeypatch, more)
    shown = []
    real = file_actions._merge_dialog
    monkeypatch.setattr(file_actions, "_merge_dialog", lambda *a: shown.append(real(*a)))
    file_actions.choose(window, merge=True)
    qtbot.waitUntil(lambda: bool(shown), timeout=30_000)
    dialog = shown[0]
    dialog.key.setCurrentText("Structure")
    dialog.other_key.setCurrentText("Structure")
    dialog.replace.setCurrentIndex(1)
    dialog.add_unmatched.setChecked(False)
    dialog.accept()
    quiet(window, qtbot)
    macro = saved(window, qtbot, monkeypatch)
    (step,) = macro.steps
    assert (step.kind, step.inputs, step.outputs) == (MERGE, {"Structure": "structure"}, ("Batch",))
    wanted = cells(window.workspace.table)
    assert wanted["Batch"][0] == "1" and len(wanted["Batch"]) == 8

    show(window, a_table("SMILES", "pIC50"))
    assert outcome(window, qtbot, macro, names={"Structure": "SMILES"}).state == DONE
    assert list(cells(window.workspace.table).values()) == list(wanted.values())

    more.write_text("Other\n1\n")
    show(window, a_table())
    found = outcome(window, qtbot, macro)
    assert found.state == ERROR and "no column named “Structure”" in found.problem


def test_export_writes_the_rows_shown_when_it_runs(recording, qtbot, monkeypatch, tmp_path) -> None:
    window = recording
    window.filter_column("pIC50").set_bounds(6.0, None)
    window.filters.apply_now()
    path = tmp_path / "out.csv"
    pick(monkeypatch, path, "getSaveFileName")
    file_actions.export(window, "visible")
    quiet(window, qtbot)
    macro = saved(window, qtbot, monkeypatch)
    assert [s.title for s in macro.steps] == ["Set Filters", "Export CSV"]
    wanted = path.read_text()
    show(window, a_table())
    found = outcome(window, qtbot, macro)
    assert found.state == ERROR and "already exists" in found.problem
    path.unlink()
    assert outcome(window, qtbot, macro).state == DONE
    assert path.read_text() == wanted
    path.write_text("old")
    assert outcome(window, qtbot, macro, replace=[path]).state == DONE
    assert path.read_text() == wanted


def test_export_smiles_follows_the_column(recording, qtbot, monkeypatch, tmp_path) -> None:
    window = recording
    path = tmp_path / "out.smi"
    dialog = file_actions.TextExportDialog(window, path, "all")
    dialog.names.setCurrentIndex(dialog.names.findData("pIC50"))
    dialog.delimiter.setCurrentIndex(dialog.delimiter.findData(","))
    dialog.accept()
    quiet(window, qtbot)
    macro = saved(window, qtbot, monkeypatch)
    assert set(macro.steps[0].inputs) == {"Structure", "pIC50"}
    wanted = path.read_text()
    path.unlink()
    show(window, a_table("SMILES", "Potency"))
    names = {"Structure": "SMILES", "pIC50": "Potency"}
    assert outcome(window, qtbot, macro, names=names).state == DONE
    assert path.read_text() == wanted


def test_exporting_conformers_is_a_step(recording, qtbot, monkeypatch, tmp_path) -> None:
    window = recording
    path = tmp_path / "confs.sdf"
    pick(monkeypatch, path.with_suffix(""), "getSaveFileName")
    dialog = window.open_tool("export_conformers")
    dialog.accept()
    quiet(window, qtbot)
    macro = saved(window, qtbot, monkeypatch)
    assert macro.steps[0].settings["file"] == str(path)
    path.unlink()
    assert outcome(window, qtbot, macro).state == DONE
    assert path.read_text().count("$$$$") == 8


def test_nothing_is_written_when_no_rows_are_selected(window, qtbot, tmp_path) -> None:
    show(window, a_table())
    path = tmp_path / "out.csv"
    step = Step(EXPORT, "Export CSV", {"file": str(path), "rows": "selected"}, {})
    found = outcome(window, qtbot, Macro("m", (step,)))
    assert found.state == ERROR and "selected" in found.problem and not path.exists()


def test_files_are_asked_for_before_anything_runs(window, qtbot, tmp_path, more) -> None:
    show(window, a_table())
    out = tmp_path / "out.csv"
    out.write_text("old")
    steps = (
        Step(APPEND, "Append File", {"file": "theirs.csv"}, {}),
        Step(EXPORT, "Export CSV", {"file": str(out), "rows": "all"}, {}),
    )
    window.macros.run(Macro("m", steps))
    dialog = next(d for d in window._dialogs if isinstance(d, RunMacroDialog))
    assert window.macros.runner is None and not dialog.boxes
    read, write = dialog.files.values()
    assert read.text() == "" and read.placeholderText() == "theirs.csv"
    assert write.text() == str(out)
    assert "Choose a file" in dialog.status.text()
    read.setText(str(more))
    assert "out.csv already exists" in dialog.status.text() and not dialog.primary.isEnabled()
    dialog.replace.setChecked(True)
    assert dialog.primary.isEnabled()
    dialog.accept()
    done(window, qtbot)
    assert len(window.workspace.table) == 10
    assert len(out.read_text().splitlines()) == 11


def test_a_macro_goes_to_a_file_and_back(recording, qtbot, monkeypatch, tmp_path) -> None:
    window = recording
    formula(window, qtbot, "pIC50 * 2", "Double")
    macro = saved(window, qtbot, monkeypatch)
    monkeypatch.setattr(ask, "choose", lambda *a, **k: "Mine")
    pick(monkeypatch, tmp_path / "shared", "getSaveFileName")
    window.macros.export_file()
    path = tmp_path / "shared.csmacro"
    pick(monkeypatch, path)
    window.macros.import_file()
    found = {m.name: m.steps for m in library().macros().values()}
    assert found == {"Mine": macro.steps, "Mine (2)": macro.steps}
    assert window.macros.runner is None and "Double (2)" not in window.workspace.table


@pytest.mark.parametrize("text", ["{", Macro("m", (Step("tool.none", "Odd", {}, {}),)).to_json()])
def test_a_file_that_is_not_understood_is_refused(window, monkeypatch, tmp_path, text) -> None:
    path = tmp_path / "m.csmacro"
    path.write_text(text, encoding="utf-8")
    pick(monkeypatch, path)
    told = []
    monkeypatch.setattr(ask, "tell", lambda *a, **k: told.append(k["detail"]))
    window.macros.import_file()
    assert len(told) == 1 and not library().macros()
