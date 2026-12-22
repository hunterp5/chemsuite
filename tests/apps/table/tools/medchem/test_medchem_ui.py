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

import pytest

from tests.gui import gui

pytestmark = gui

WAX = "C" * 26 + "C(=O)O"  # cLogP ≈ 9.7: too lipophilic for the egg
SMILES = ["Cn1c(=O)c2c(ncn2C)n(C)c1=O", "CC(=O)Oc1ccccc1C(=O)O", WAX, ""]


@pytest.fixture
def chem(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {"ID": ["caffeine", "aspirin", "wax", "blank"], "SMILES": SMILES,
         "pIC50": ["6", "7", "8", "5"]},
        undoable=False,
    )  # fmt: skip
    table.convert_column("SMILES", "structure")
    table.convert_column("pIC50", "number")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def _cells(table, name):
    return [table.cell(name, int(o)) for o in table.oids]


def test_boiled_egg_plot(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("boiled_egg")
    assert not dialog.status.text().strip()
    dialog.accept()
    qtbot.waitUntil(lambda: dialog.plot is not None, timeout=20_000)
    assert _cells(table, "BOILED-Egg") == ["HIA (white)", "BBB (yolk)", "Outside", ""]
    plot = dialog.plot
    assert plot.spec().kind == "boiled_egg" and plot.spec().color == "BOILED-Egg"
    assert plot.spec().x == "TPSA (N,O,S,P)" and plot.spec().y == "cLogP"
    assert len(plot.renderer._guide_items) == 2
    assert plot.state()["kind"] == "boiled_egg" and "guide" not in plot.state()
    assert plot.title() == "BOILED-Egg"
    # The axes are fixed: no X, Y or axis title rows, and a typed axis title is not used.
    controls, form = plot.controls, plot.controls.form
    for widget in (controls.x, controls.y, controls.x_label, controls.y_label):
        assert not form.isRowVisible(widget)
    assert form.isRowVisible(controls.color) and form.isRowVisible(controls.size)
    plot.set_spec(x="pIC50", x_label="Mine")
    assert plot.spec().x == "TPSA (N,O,S,P)" and plot.spec().x_label == ""
    # Back to a plain scatter: the regions go, and X and Y can be chosen again.
    plot.set_spec(kind="scatter")
    assert plot.renderer._guide_items == []
    assert form.isRowVisible(controls.x) and form.isRowVisible(controls.x_label)
    # Descriptors now exist, so a second plot needs no job.
    second = chem.open_tool("golden_triangle")
    assert not second.status.text().strip()
    second.accept()
    qtbot.waitUntil(lambda: second.plot is not None, timeout=20_000)
    assert _cells(table, "Golden Triangle")[:3] == ["Outside"] * 3  # MW < 200; too lipophilic


def test_lipe_plot(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("lipe")
    assert dialog.activity.currentText() == "pIC50"
    dialog.accept()
    qtbot.waitUntil(lambda: dialog.plot is not None, timeout=20_000)
    lipe = _cells(table, "LipE")
    logp = _cells(table, "cLogP")
    assert float(lipe[1]) == pytest.approx(7 - float(logp[1]), abs=0.011)
    plot = dialog.plot
    assert plot.spec().kind == "lipe" and plot.spec().y == "pIC50"
    assert plot.spec().x == "cLogP" and plot.renderer._guide_items
    # LipE's Y is the activity the user picks; X stays fixed.
    controls = plot.controls
    assert controls.form.isRowVisible(controls.y) and not controls.form.isRowVisible(controls.x)
    assert controls.labels[controls.y].text() == "pActivity:"


def test_medchem_kind_without_its_columns(chem) -> None:
    plot = chem.open_tool("scatter")
    plot.set_spec(kind="golden_triangle")
    assert plot.spec().x == "cLogP" and plot.spec().y == "MW"
    assert plot.summary.text() == "No cLogP and MW column: use Plot ▸ MedChem ▸ Golden Triangle…"


def test_old_scatter_with_a_guide_reopens_as_the_medchem_kind(chem) -> None:
    """Documents saved while the MedChem plots were scatter plots with a Guide setting."""
    plot = chem.open_tool("scatter")
    plot.set_state({"kind": "scatter", "guide": "lipe", "x": "pIC50", "y": "pIC50"})
    assert plot.spec().kind == "lipe" and plot.spec().y == "pIC50"
    plot.set_state({"kind": "scatter", "guide": None, "x": "pIC50", "y": "pIC50"})
    assert plot.spec().kind == "scatter"
