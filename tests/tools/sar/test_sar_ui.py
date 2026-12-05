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

import math

import numpy as np
import pytest

from tests.gui import gui

pytestmark = gui

R1 = {"H": "", "Cl": "Cl", "C": "C", "OC": "OC"}
R2 = {"H": "", "F": "F", "N": "N"}
EFFECT1 = {"H": 0.0, "Cl": 1.0, "C": 0.5, "OC": -0.3}
EFFECT2 = {"H": 0.0, "F": 0.7, "N": -0.4}
CORE = "[*:1]c1ccc(C(N)=O)cc1[*:2]"


@pytest.fixture
def series(window):
    """Benzamides with additive activity; Cl/F is not made. Plus one compound off-series."""
    from chemsuite.app.document.main_window import Workspace
    from chemsuite.core.table import Table

    smiles, ids, activity = [], [], []
    for a, sa in R1.items():
        for b, sb in R2.items():
            if (a, b) == ("Cl", "F"):
                continue
            smiles.append(f"c1cc({sa})c({sb})cc1C(=O)N".replace("()", ""))
            ids.append(f"{a}/{b}")
            activity.append(f"{5 + EFFECT1[a] + EFFECT2[b]:.2f}")
    smiles.append("CCO")
    ids.append("ethanol")
    activity.append("4.0")
    table = Table()
    table.add_rows({"ID": ids, "SMILES": smiles, "pIC50": activity}, undoable=False)
    table.convert_column("SMILES", "structure")
    table.convert_column("pIC50", "number")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def _cells(table, name):
    return [table.cell(name, int(o)) for o in table.oids]


def _run(qtbot, dialog):
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=30_000)


def test_rgroups_then_matrix(series, qtbot) -> None:
    table = series.workspace.table
    dialog = series.open_tool("rgroups")
    assert not dialog.buttons.button(dialog.buttons.StandardButton.Ok).isEnabled()
    dialog.core.core.setText(CORE)
    _run(qtbot, dialog)
    r1 = _cells(table, "R1")
    assert set(r1[:-1]) == {"H", "*Cl", "*C", "*OC"} and r1[-1] == ""
    assert _cells(table, "Core Match")[-1] == ""

    panel = series.open_tool("sar_matrix")
    assert panel.rows_axis.currentText() == "R1" and panel.columns_axis.currentText() == "R2"
    assert panel.activity.currentText() == "pIC50"
    m = panel.matrix
    assert m.row_labels[0] == "H" and len(m.row_labels) == 4 and len(m.column_labels) == 3
    r, c = m.row_labels.index("*Cl"), m.column_labels.index("*F")
    gap = panel.grid.item(r, c)
    assert gap.font().italic() and math.isclose(float(gap.text()), 6.7, abs_tol=0.05)
    h = m.row_labels.index("H")
    selected = panel.select_cell(h, 0)
    assert [table.cell("ID", o) for o in selected] == ["H/H"]
    assert "*Cl" in panel.copy_text()
    state = panel.state()
    assert state["rows"] == "R1"
    panel.set_state({**state, "aggregate": "max", "predict": False})
    assert panel.grid.item(r, c) is None or panel.grid.item(r, c).text() == ""
    # The matrix follows the table: deleting a row empties its cell.
    table.remove_rows([table.oids[0]])
    panel.rebuild()
    assert panel.grid.item(h, 0) is None or panel.grid.item(h, 0).text() == ""
    panel.close_panel()


def test_suggest_core_from_selection(series) -> None:
    table = series.workspace.table
    series.workspace.selection.set(table.oids[:-1].tolist(), "test")
    dialog = series.open_tool("rgroups")
    smarts = dialog.core.suggest()
    assert smarts and dialog.core.problem() == ""
    dialog.reject()


def test_free_wilson(series, qtbot) -> None:
    table = series.workspace.table
    dialog = series.open_tool("free_wilson")
    dialog.core.core.setText(CORE)
    assert dialog.activity.currentText() == "pIC50"
    _run(qtbot, dialog)
    panel = dialog.panel
    assert panel.model.fit.r2 > 0.99
    dock = next(d for d in series.tool_panels.docks if d.widget() is panel)
    assert dock.title_bar.settings.isHidden()  # its recipe is not an options popup
    predicted = _cells(table, "FW Predicted")
    assert predicted[-1] == "" and math.isclose(float(predicted[0]), 5.0, abs_tol=0.01)
    best = panel.unmade[0]
    assert best[0] == ("*Cl", "*F") and math.isclose(best[1], 6.7, abs_tol=0.01)
    before = len(table)
    new = panel.add_to_table([best])
    assert len(new) == 1 and len(table) == before + 1
    assert table.cell("Source", int(new[0])) == "Free-Wilson (not made)"
    assert table.cell("SMILES", int(new[0])) == "NC(=O)c1ccc(Cl)c(F)c1"
    panel.terms.selectRow(next(i for i, t in enumerate(panel.model.terms) if t.label == "*OC"))
    carriers = panel.select_carriers()
    assert sorted(table.cell("ID", o) for o in carriers) == ["OC/F", "OC/H", "OC/N"]


def test_hansch(series, qtbot, tmp_path) -> None:
    table = series.workspace.table
    dialog = series.open_tool("hansch")
    dialog.core.core.setText(CORE)
    path = tmp_path / "constants.csv"
    dialog.save_template(str(path))
    assert "smiles,pi" in path.read_text()
    assert dialog.problem() == ""  # a header-only file is chosen; loading reports it
    dialog.accept()
    assert "no substituents" in dialog.status.text()
    with path.open("a") as handle:  # made-up π values that track the R1 effects
        handle.write("*Cl,1.0\n*C,0.5\n*OC,-0.3\n*F,0.7\n*N,-0.4\n")
    dialog.electronic.setCurrentIndex(dialog.electronic.findData(""))
    _run(qtbot, dialog)
    model = dialog.panel.model
    assert model.terms == ["pi"] and model.fit.r2 > 0.99
    assert math.isclose(model.fit.coefficients[0], 1.0, abs_tol=1e-6)
    assert _cells(table, "Hansch Predicted")[-1] == ""


def test_mmp(series, qtbot) -> None:
    table = series.workspace.table
    dialog = series.open_tool("mmp")
    assert dialog.activity.currentText() == "pIC50"
    dialog.min_pairs.setValue(1)
    _run(qtbot, dialog)
    panel = dialog.panel
    found = {(t.from_group, t.to_group): t for t in panel.found}
    transform = found[("[*:1][H]", "Cl[*:1]")]  # H → Cl, with R2 = H and N (not F)
    assert transform.count == 2 and math.isclose(transform.mean, 1.0, abs_tol=1e-6)
    row = next(
        r for r in range(panel.transforms.rowCount()) if panel.transforms.row_data(r) is transform
    )
    panel.transforms.selectRow(row)
    assert panel.pairs.rowCount() == 2
    ids = sorted(table.cell("ID", o) for o in panel.select_rows())
    assert ids == ["Cl/H", "Cl/N", "H/H", "H/N"]
    assert "Pairs" in panel.transforms.copy_text()


def _oid(table, name: str) -> int:
    return next(int(o) for o in table.oids if table.cell("ID", int(o)) == name)


def test_mmp_draws_the_change_and_follows_the_current_compound(series, qtbot) -> None:
    from chemsuite.app.widgets.result_table import DRAWING_ROLE, Drawing

    table = series.workspace.table
    dialog = series.open_tool("mmp")
    dialog.min_pairs.setValue(1)
    _run(qtbot, dialog)
    panel = dialog.panel
    drawn = panel.transforms.result_model.index(0, 0).data(DRAWING_ROLE)
    assert isinstance(drawn, Drawing) and drawn.draw(120, 50, 1.0, False).startswith(b"\x89PNG")
    row = next(
        r
        for r in range(panel.transforms.rowCount())
        if panel.transforms.row_data(r).to_group == "Cl[*:1]"
        and panel.transforms.row_data(r).from_group == "[*:1][H]"
    )
    panel.transforms.selectRow(row)
    pair_cell = panel.pairs.result_model.index(0, 0).data(DRAWING_ROLE)
    assert isinstance(pair_cell, Drawing) and pair_cell.caption in ("H/H", "H/N")
    assert pair_cell.draw(200, 110, 1.0, False).startswith(b"\x89PNG")
    # The Δ strip: one dot per pair; a dot chooses its pair.
    assert not panel.strip.isHidden() and len(panel.strip.points()) == 2
    panel.pick_pair(1)
    assert panel.pairs.selected_data() == [panel.shown_pairs[1]]
    # Double-click: the "from" columns go to the from compound, the others to the to compound.
    pair = panel.pairs.row_data(0)
    for column, oid in ((1, panel.oids[pair.b]), (0, panel.oids[pair.a])):
        panel.pairs.doubleClicked.emit(panel.pairs.result_model.index(0, column))
        assert panel.ctx.current_oid() == int(oid)
    # Current Compound: only that compound's transformations, the chosen one kept.
    assert panel.ctx.set_current_oid(_oid(table, "H/H"))
    every = panel.transforms.rowCount()
    panel.current_only.setChecked(True)
    listed = [panel.transforms.row_data(r) for r in range(panel.transforms.rowCount())]
    here = panel.index[_oid(table, "H/H")]
    assert 0 < len(listed) < every and all(here in t.rows() for t in listed)
    assert [t.to_group for t in panel.transforms.selected_data()] == ["Cl[*:1]"]
    assert panel.pairs.rowCount() == 2
    # Going to a pair's compound moves the current row, but leaves the pairs as they were.
    panel.pairs.selectRow(1)
    chosen, drawing = (
        panel.pairs.row_data(1),
        panel.pairs.result_model.index(0, 0).data(DRAWING_ROLE),
    )
    panel.pairs.doubleClicked.emit(panel.pairs.result_model.index(1, 1))
    assert panel.ctx.current_oid() == int(panel.oids[chosen.b])
    assert panel.pairs.selected_data() == [chosen]
    assert panel.pairs.result_model.index(0, 0).data(DRAWING_ROLE) is drawing
    panel.ctx.set_current_oid(_oid(table, "ethanol"))  # no pairs at all
    assert panel.transforms.rowCount() == 0 and panel.pairs.rowCount() == 0
    assert panel.strip.isHidden()
    assert panel.state()["current_only"] is True
    panel.current_only.setChecked(False)
    assert panel.transforms.rowCount() == every


def test_sali(series, qtbot) -> None:
    table = series.workspace.table
    dialog = series.open_tool("sali")
    dialog.min_similarity.setValue(0.3)
    _run(qtbot, dialog)
    sali = _cells(table, "Max SALI")
    partners = _cells(table, "Cliff Partner")
    assert all(s for s in sali[:-1]) and sali[-1] == "" and partners[-1] == ""
    panel = dialog.panel
    assert panel.table.rowCount() > 0
    top = panel.table.row_data(0)
    pair = (int(panel.cliffs.a[top]), int(panel.cliffs.b[top]))
    panel.table.selectRow(0)
    oids = panel.select_pairs()
    assert len(oids) == 2 and sorted(oids) == sorted(table.oids[list(pair)].tolist())
    assert panel.state()["sali_column"] == "Max SALI"
    # the pair is drawn side by side, the second compound laid out on the first
    first = panel.table.model().value(0, 0)
    assert first.caption == panel.names[pair[0]]
    qtbot.waitUntil(lambda: panel.pair_drawing(top) is not None, timeout=10_000)
    assert first.draw(200, 130, 1.0, False) and panel.pair_drawing(top).b.GetNumConformers() == 1


def test_sali_pairs_are_laid_out_beside_the_window(series, qtbot, monkeypatch) -> None:
    """Finding a pair's common part can take a second: it never holds up the window."""
    import time

    import chemsuite.tools.sar.sali_panel as module

    slow_calls = []
    real = module.cliff_depiction

    def slow(a, b):
        slow_calls.append(1)
        time.sleep(0.5)
        return real(a, b)

    monkeypatch.setattr(module, "cliff_depiction", slow)
    dialog = series.open_tool("sali")
    dialog.min_similarity.setValue(0.3)
    _run(qtbot, dialog)
    panel = dialog.panel
    panel.pair_drawing(0)  # perhaps already asked for by painting
    start = time.perf_counter()
    assert panel.pair_drawing(0) is None or 0 in panel._drawn
    for i in range(1, 4):
        panel.pair_drawing(i)
    assert time.perf_counter() - start < 0.2
    qtbot.waitUntil(lambda: all(i in panel._drawn for i in range(4)), timeout=10_000)
    assert len(slow_calls) == len(panel._drawn) + len(panel._pending)  # each pair once


def test_sali_map_picks_pairs_both_ways(series, qtbot) -> None:
    dialog = series.open_tool("sali")
    dialog.min_similarity.setValue(0.3)
    _run(qtbot, dialog)
    panel = dialog.panel
    cliffs = panel.cliffs
    assert len(panel.map.x) == len(cliffs)
    assert np.allclose(panel.map.y, np.abs(cliffs.delta))
    assert len(panel.map._labels) == 4  # the quadrants
    panel.pick(2)  # a point clicked on the map
    assert not panel.picked.isHidden() and panel.picked.row_data(0) == 2
    assert panel.chosen() == [2]  # and chosen in the List
    panel.table.selectRow(0)  # chosen in the List: ringed on the map
    assert panel.map.rings.data["x"].tolist() == [panel.map.x[panel.table.row_data(0)]]
    panel.similar_at.setValue(0.8)
    panel.cliff_delta.setValue(1.5)
    state = panel.state()
    assert (state["similar_at"], state["cliff_delta"]) == (0.8, 1.5)
    assert panel.map._guides[0].value() == pytest.approx(0.8)


def test_sali_separate_by_compares_within_groups(series, qtbot) -> None:
    table = series.workspace.table
    groups = ["x" if i % 2 else "y" for i in range(len(table))]
    table.add_column("Assay", groups)
    dialog = series.open_tool("sali")
    dialog.min_similarity.setValue(0.3)
    dialog.groups.setCurrentText("Assay")
    _run(qtbot, dialog)
    panel = dialog.panel
    assert panel.recipe["groups"] == "Assay" and len(panel.cliffs)
    group = np.array(groups)
    assert (group[panel.cliffs.a] == group[panel.cliffs.b]).all()
    panel.similar_at.setValue(0.85)
    panel.cliff_delta.setValue(0.4)
    saved = series.panel_states()
    for dock in list(series.tool_panels.docks):
        dock.close()
    qtbot.waitUntil(lambda: not series.tool_panels.docks)
    series.restore_panels(saved)
    (holder,) = series.panels
    qtbot.waitUntil(lambda: holder.panel is not None, timeout=30_000)
    again = holder.panel
    assert again.recipe["groups"] == "Assay" and len(again.cliffs) == len(panel.cliffs)
    assert (group[again.cliffs.a] == group[again.cliffs.b]).all()
    assert (again.similar_at.value(), again.cliff_delta.value()) == (0.85, 0.4)
    for dock in list(series.tool_panels.docks):
        dock.close()
    qtbot.waitUntil(lambda: not series.tool_panels.docks)
    table.remove_columns(["Assay"])  # its groups are gone: the panel is not reopened
    series.restore_panels(saved)
    assert series.panels == []


def test_sali_network(series, qtbot) -> None:
    table = series.workspace.table
    table.add_column("Assay", ["x"] * len(table))
    dialog = series.open_tool("sali")
    dialog.min_similarity.setValue(0.3)
    dialog.groups.setCurrentText("Assay")
    dialog.features.kind.setCurrentIndex(dialog.features.kind.findData("morgan3"))
    _run(qtbot, dialog)
    plot = dialog.panel.show_network()
    qtbot.waitUntil(lambda: plot.renderer.data is not None, timeout=60_000)
    spec = plot.renderer.spec
    assert (spec.kind, spec.edges, spec.edge_color, spec.size) == (
        "network",
        "nearest",
        "sali",
        "Max SALI",
    )
    assert (spec.network_fingerprint, spec.edge_groups) == ("morgan3", "Assay")
    assert spec.color == dialog.panel.name and spec.threshold == pytest.approx(0.3)
    assert not spec.singletons and len(plot.renderer._edges) >= 1


def test_sar_panels_restore(series, qtbot) -> None:
    dialog = series.open_tool("rgroups")
    dialog.core.core.setText(CORE)
    _run(qtbot, dialog)
    series.open_tool("sar_matrix").aggregate.setCurrentIndex(2)
    saved = series.panel_states()
    assert [s["tool"] for s in saved] == ["sar_matrix"]
    series.restore_panels(saved)
    restored = [d.widget() for d in series.tool_panels.docks if d.widget().tool_id == "sar_matrix"]
    assert len(restored) == 2 and restored[-1].aggregate.currentIndex() == 2


def test_analysis_panels_reopen_with_the_document(series, qtbot, tmp_path) -> None:
    """Free-Wilson, Hansch, Matched Pairs and Activity Cliffs panels rerun on reopening."""
    from chemsuite.tools.shared.panels import RerunPanel

    path = tmp_path / "constants.csv"
    path.write_text("smiles,pi\n*Cl,1.0\n*C,0.5\n*OC,-0.3\n*F,0.7\n*N,-0.4\n")
    fw = series.open_tool("free_wilson")
    fw.core.core.setText(CORE)
    _run(qtbot, fw)
    hansch = series.open_tool("hansch")
    hansch.core.core.setText(CORE)
    hansch.constants.setText(str(path))
    hansch.electronic.setCurrentIndex(hansch.electronic.findData(""))
    _run(qtbot, hansch)
    mmp = series.open_tool("mmp")
    mmp.min_pairs.setValue(1)
    _run(qtbot, mmp)
    mmp.panel.current_only.setChecked(True)
    sali = series.open_tool("sali")
    sali.min_similarity.setValue(0.3)
    _run(qtbot, sali)
    saved = series.panel_states()
    assert [s["tool"] for s in saved] == ["free_wilson", "hansch", "mmp", "sali"]
    path.unlink()  # the constants are saved with the panel
    expected = (fw.panel.model.fit.r2, len(mmp.panel.found), sali.panel.table.rowCount())
    for dock in list(series.tool_panels.docks):
        dock.close()
    qtbot.waitUntil(lambda: not series.tool_panels.docks)
    series.restore_panels(saved)
    holders = series.panels
    assert all(isinstance(h, RerunPanel) for h in holders) and len(holders) == 4
    qtbot.waitUntil(lambda: all(h.panel is not None for h in holders), timeout=30_000)
    fw_panel, hansch_panel, mmp_panel, sali_panel = (h.panel for h in holders)
    assert hansch_panel.model.fit.coefficients[0] == pytest.approx(1.0, abs=1e-6)
    r2, transforms, cliffs = expected
    assert fw_panel.model.fit.r2 == pytest.approx(r2)
    assert (len(mmp_panel.found), sali_panel.table.rowCount()) == (transforms, cliffs)
    assert mmp_panel.current_only.isChecked()
    assert [h.state() for h in holders] == [s["state"] for s in saved]
