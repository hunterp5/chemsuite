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
"""Analyze ▸ Dose-Response ▸ Fit Curves: long and wide input, fixed parameters, and the new
document that holds the results and how they were fitted."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from chemsuite.apps.table.doseresponse.model import predict
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import StructureColumn
from chemsuite.apps.table.plotdata.data import numbers
from tests.gui import gui

pytestmark = gui

CONCS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]  # µM
TRUTH = {"A": -0.5, "B": 0.5, "C": None}  # log10 IC50 (µM); C is inactive
SMILES = {"A": "CCO", "B": "c1ccccc1", "C": "CCN"}


def response(name: str, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    log_ic50 = TRUTH[name]
    clean = (
        np.zeros(len(CONCS))
        if log_ic50 is None
        else predict(np.log10(CONCS), 0.0, 100.0, log_ic50, 1.0)
    )
    return clean + rng.normal(0, 2.0, len(CONCS))


def replicates() -> dict[str, list[np.ndarray]]:
    return {name: [response(name, 10 * i + k) for k in range(2)] for i, name in enumerate(TRUTH)}


def long_table() -> Table:
    ids, smiles, conc, resp = [], [], [], []
    for name, runs in replicates().items():
        for run in runs:
            for c, r in zip(CONCS, run, strict=True):
                ids.append(name)
                smiles.append(SMILES[name])
                conc.append(str(c))
                resp.append(f"{r:.3f}")
    table = Table()
    structures = StructureColumn.from_texts(smiles)
    table.add_rows({"Compound": ids, "Smiles": structures, "Conc": conc, "% Inh": resp},
                   undoable=False)  # fmt: skip
    return table


def wide_table() -> Table:
    ids, columns = [], {f"% inh {c * 1000:g} nM": [] for c in CONCS}
    for name, runs in replicates().items():
        for run in runs:
            ids.append(name)
            for header, r in zip(columns, run, strict=True):
                columns[header].append(f"{r:.3f}")
    table = Table()
    table.add_rows({"Compound": ids, **columns}, undoable=False)
    return table


def a_dialog(window, qtbot, table: Table):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.doseresponse.dialog import FitCurvesDialog

    window._install(Workspace(table))
    dialog = FitCurvesDialog(ToolContext(window))
    qtbot.addWidget(dialog)
    return dialog


def fitted(window, qtbot, dialog, timeout: int = 20_000) -> tuple[Table, str, dict]:
    """Run the dialog; the new window is a stand-in recording the tools opened in it."""
    opened: list = []
    tools: list[str] = []

    def open_table(table, message="", parts=None):
        opened.append((table, message, parts))
        return SimpleNamespace(open_tool=tools.append)

    window.open_table = open_table
    assert dialog.problem() == ""
    dialog.run()
    qtbot.waitUntil(lambda: bool(opened), timeout=timeout)
    assert tools == ["doseresponse_review"]  # the review pane opens beside the results
    return opened[0]


def texts(table: Table, name: str) -> list[str]:
    cells = table.column(name)
    return [cells.display(int(slot)) for slot in table.slots_of(table.oids)]


def column(table: Table, name: str) -> np.ndarray:
    return numbers(table, name, table.oids)


def test_long_and_wide_data_give_the_same_table(window, qtbot) -> None:
    long = a_dialog(window, qtbot, long_table())
    assert not long.is_wide()  # no header names a concentration
    assert long.concentration.currentText() == "Conc" and long.response.currentText() == "% Inh"
    assert long.structure.currentText() == "Smiles"
    by_long, _message, parts = fitted(window, qtbot, long)

    wide = a_dialog(window, qtbot, wide_table())
    assert wide.is_wide()  # every header names one, in nM: converted to µM
    assert [c for _n, c in wide.wide_columns()] == pytest.approx(CONCS)
    by_wide, _message, _parts = fitted(window, qtbot, wide)

    assert texts(by_long, "ID") == ["A", "B", "C"]
    assert texts(by_long, "Structure") == ["CCO", "c1ccccc1", "CCN"]
    for name in ("IC50 (µM)", "pIC50", "Hill", "Top", "Bottom", "R²", "n"):
        assert column(by_long, name) == pytest.approx(column(by_wide, name), nan_ok=True), name
    assert column(by_long, "IC50 (µM)")[:2] == pytest.approx([10**-0.5, 10**0.5], rel=0.15)
    assert column(by_long, "n").tolist() == [16, 16, 16]
    assert texts(by_long, "Flags")[2] == "inactive"
    assert texts(by_long, "IC50 qualifier") == ["", "", ">"]
    points = texts(by_long, "Points (µM)")[0]
    assert points.startswith("0.01: ") and points.count(";") == 15
    assert parts["dose_response"]["unit"] == "µM" and parts["dose_response"]["percent"] is True


def test_the_layout_follows_the_table_not_the_last_run(window, qtbot) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext

    ToolContext(window).set_tool_options("doseresponse", {"layout": "long", "unit": "nM"})
    dialog = a_dialog(window, qtbot, wide_table())
    assert dialog.is_wide() and dialog.unit.currentText() == "nM"  # the unit is remembered
    assert dict(dialog.wide_columns())["% inh 30 nM"] == pytest.approx(30.0)


def test_a_unit_change_converts_the_concentrations_given(window, qtbot) -> None:
    dialog = a_dialog(window, qtbot, wide_table())
    dialog.set_wide_concentration("% inh 10 nM", 0.5)  # typed by hand
    dialog.unit.setCurrentText("nM")
    concentrations = dict(dialog.wide_columns())
    assert concentrations["% inh 10 nM"] == pytest.approx(500.0)
    assert concentrations["% inh 30 nM"] == pytest.approx(30.0)


def test_fixed_parameters_reach_every_row(window, qtbot) -> None:
    dialog = a_dialog(window, qtbot, long_table())
    for name in ("top", "bottom"):
        dialog.fixed[name][0].setChecked(True)
    dialog.potency.set_value("EC50")
    table, _message, _parts = fitted(window, qtbot, dialog)
    assert texts(table, "Fixed") == ["bottom=0; top=100"] * 3
    assert column(table, "Top")[:2].tolist() == [100.0, 100.0]
    assert "EC50 (µM)" in table.column_names and "pEC50" in table.column_names


def test_the_dialog_says_what_blocks_it(window, qtbot) -> None:
    dialog = a_dialog(window, qtbot, long_table())
    dialog.response.setCurrentText("Conc")
    assert "different" in dialog.problem()
    wide = a_dialog(window, qtbot, wide_table())
    wide.set_wide_concentration("% inh 10 nM", None)
    assert "% inh 10 nM" in wide.problem()
    for name, _c in wide.wide_columns():
        wide.set_wide_concentration(name, 1.0, ticked=False)
    assert "two" in wide.problem()


def test_the_new_document_keeps_how_its_curves_were_fitted(window) -> None:
    saved = {"version": 1, "unit": "nM", "potency": "IC50"}
    opened = window.open_table(Table.from_values({"ID": ["A"]}), "", {"dose_response": saved})
    assert opened.workspace.extras()["dose_response"] == saved
    assert opened.workspace.is_modified  # never saved


@pytest.mark.slow
def test_a_screening_set_is_fitted_on_the_worker_processes(window, qtbot, monkeypatch) -> None:
    """A large set is fitted in chunks on the app's shared process pool (from 600 here)."""
    from chemsuite.apps.table.tools.doseresponse import dialog as module

    monkeypatch.setattr(module, "POOL_MIN", 500)
    rng = np.random.default_rng(5)
    count = 600
    logs = rng.uniform(-1.5, 1.0, count)
    columns = {
        f"% inh {c * 1000:g} nM": [
            f"{v:.2f}"
            for v in predict(np.log10(c), 0.0, 100.0, logs, 1.0) + rng.normal(0, 3, count)
        ]
        for c in CONCS
    }
    table = Table()
    table.add_rows({"Compound": [f"C{i}" for i in range(count)], **columns}, undoable=False)
    dialog = a_dialog(window, qtbot, table)
    fitted_table, message, _parts = fitted(window, qtbot, dialog, timeout=180_000)  # cold start
    assert len(fitted_table) == count and message.startswith("Fitted 600 curves")
    found = np.log10(column(fitted_table, "IC50 (µM)"))
    assert np.median(np.abs(found - logs)) < 0.1
