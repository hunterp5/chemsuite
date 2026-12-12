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

"""The Trajectory Analysis pane: the measures of the chosen run's protein, and its buttons."""

from __future__ import annotations

from PySide6.QtCore import Qt

from chemsuite.macromolecule.ui.md_analysis import STABILITY, AnalysisPanel, Calls, Run
from chemsuite.macromolecule.workspace.events import Event
from chemsuite.macromolecule.workspace.md_measures import (
    DISTANCE,
    RMSD,
    AtomSet,
    MdMeasures,
    Measure,
)
from tests.gui import gui

pytestmark = gui


def panel_with(measures: MdMeasures, runs: list[Run], heard: list) -> AnalysisPanel:
    calls = Calls(
        runs=lambda: list(runs),
        problem=lambda key, skip, stride: "",
        analyze=lambda key, skip, stride: heard.append(("analyze", key, skip, stride)),
        add=lambda protein, kind: heard.append(("add", protein, kind)),
        edit=lambda measure: heard.append(("edit", measure.key)),
        preset=lambda protein, preset: heard.append(("preset", protein, preset)),
        from_measurements=lambda protein: heard.append(("measured", protein)),
        describe=lambda measure: "atoms",
        settings=lambda measure: "",
    )
    return AnalysisPanel(measures, calls, runs[-1].key if runs else None, changed)


changed = Event()


def test_the_pane_lists_the_chosen_runs_proteins_measures(qtbot) -> None:
    measures = MdMeasures()
    one = measures.add(Measure("", "1CRN", DISTANCE, "d", (AtomSet("resi 1"), AtomSet("resi 2"))))
    measures.add(Measure("", "2X", RMSD, "r", (AtomSet("name CA"), AtomSet("name CA"))))
    runs = [Run("a", "1CRN · today", "1CRN"), Run("b", "2X · today", "2X")]
    heard: list = []
    panel = panel_with(measures, runs, heard)
    qtbot.addWidget(panel)
    assert panel.run_key == "b" and panel.table.rowCount() == 1
    assert panel.table.item(0, 0).text() == "r" and panel.title() == "Trajectory Analysis · 1"
    assert panel.protein_box.count() == 2 and panel.run_list.count() == 1
    panel.protein_box.setCurrentIndex(0)
    assert panel.protein == "1CRN" and panel.table.item(0, 2).text() == "atoms"
    panel.table.selectRow(0)
    assert panel.edit_button.isEnabled() and panel.remove.isEnabled()
    panel.edit_chosen()
    panel.add("angle")
    panel.preset(STABILITY)
    panel.from_measurements()
    panel.skip.setValue(2.0)
    panel.stride.setValue(5)
    panel.analyze()
    assert heard == [("edit", one.key), ("add", "1CRN", "angle"), ("preset", "1CRN", STABILITY),
                     ("measured", "1CRN"), ("analyze", ["a"], 2.0, 5)]  # fmt: skip
    panel.remove_chosen()
    assert panel.table.rowCount() == 0 and not panel.analyze_button.isEnabled()
    assert panel.problem() == "Add something to measure"
    assert panel.state() == {"run": "a", "runs": ["a"]}
    runs.append(Run("c", "1CRN · later", "1CRN"))
    changed.emit("c")  # a new run is listed, what was ticked kept
    assert panel.run_list.count() == 2 and panel.run_keys == ["a"]
    panel.close_panel()
    changed.emit("")  # no longer heard
    assert panel.analyze() is None


def test_with_no_run_there_is_nothing_to_do(qtbot) -> None:
    panel = panel_with(MdMeasures(), [], [])
    qtbot.addWidget(panel)
    assert panel.problem() == "This document has no run"
    assert not panel.add_button.isEnabled() and not panel.analyze_button.isEnabled()
    assert panel.state() == {}


def test_several_runs_of_one_protein_are_ticked_together(qtbot) -> None:
    measures = MdMeasures()
    measures.add(Measure("", "1CRN", RMSD, "r", (AtomSet("name CA"), AtomSet("name CA"))))
    runs = [Run("new", "1CRN · later", "1CRN"), Run("old", "1CRN · today", "1CRN"),
            Run("x", "2X · today", "2X")]  # fmt: skip
    heard: list = []
    calls = Calls(
        runs=lambda: list(runs),
        problem=lambda keys, skip, stride: "" if len(keys) < 3 else "too many",
        analyze=lambda keys, skip, stride: heard.append(keys),
        add=lambda protein, kind: None,
        edit=lambda measure: None,
        preset=lambda protein, preset: None,
        from_measurements=lambda protein: None,
        describe=lambda measure: "",
        settings=lambda measure: "",
    )
    panel = AnalysisPanel(measures, calls, ["old", "new"], changed)
    qtbot.addWidget(panel)
    assert panel.protein == "1CRN" and panel.run_keys == ["new", "old"]
    assert panel.state() == {"run": "new", "runs": ["new", "old"]}
    panel.analyze()
    panel.tick([])
    assert panel.problem() == "Tick a run to measure" and not panel.analyze_button.isEnabled()
    panel.run_list.item(1).setCheckState(Qt.CheckState.Checked)  # heard through itemChanged
    assert panel.run_keys == ["old"] and panel.analyze_button.isEnabled()
    panel.fill_runs("x")  # another protein: its runs alone
    assert panel.protein == "2X" and panel.run_keys == ["x"] and panel.run_list.count() == 1
    assert heard == [["new", "old"]]
