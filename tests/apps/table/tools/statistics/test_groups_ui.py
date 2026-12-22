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
"""The Statistics panel's Group by: per-group summaries, outliers and group tests."""

from __future__ import annotations

import numpy as np
import pytest

from tests.gui import gui

pytestmark = gui

#: Series 10 is last: groups sort naturally, not by frequency or as plain text.
SERIES = ["Series 2"] * 12 + ["Series 10"] * 10 + ["Series 1"] * 15 + [""] * 8


@pytest.fixture
def data(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    rng = np.random.default_rng(5)
    means = {"Series 1": 6.0, "Series 2": 7.0, "Series 10": 7.5, "": 0.0}
    pic50 = [rng.normal(means[s], 0.5) for s in SERIES]
    pic50[0] = 12.0  # far out for Series 2
    pic50[12] = 6.0  # Series 10 (mean 7.5): out for its group, ordinary among all rows
    table = Table()
    table.add_rows(
        {
            "ID": [f"C{i}" for i in range(len(SERIES))],
            "Series": SERIES,
            "pIC50": [f"{v:.2f}" for v in pic50],
            "Run": [f"R{i}" for i in range(len(SERIES))],  # 45 values
        },
        undoable=False,
    )
    table.convert_column("pIC50", "number")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def _panel(data, group: str = "Series"):
    panel = data.open_tool("statistics")
    panel.scope.setCurrentIndex(panel.scope.findData("all"))
    panel.group.setCurrentText(group)
    panel.invalidate(now=True)
    return panel


def test_summary_has_a_row_per_group(data) -> None:
    panel = _panel(data)
    grid = panel.summary.grid
    assert grid.horizontalHeaderItem(0).text() == "Group"
    groups = [grid.item(r, 0).text() for r in range(grid.rowCount())]
    assert groups == ["Series 1", "Series 2", "Series 10"], "natural order, blanks left out"
    assert [grid.item(r, 1).text() for r in range(3)] == ["15", "12", "10"]
    assert grid.verticalHeaderItem(0).text() == "pIC50"
    panel.group.setCurrentIndex(0)
    panel.invalidate(now=True)
    assert grid.horizontalHeaderItem(0).text() == "N" and grid.rowCount() == 1


def test_group_tests_fill_the_pairs_table(data) -> None:
    panel = _panel(data)
    panel.tabs.setCurrentWidget(panel.tests)
    tests = panel.tests
    assert tests.test.currentData() == "welch_anova", "grouping turns on the group tests"
    tests.a.setCurrentText("pIC50")
    tests.refresh()
    assert "Welch's ANOVA of pIC50 across 3 groups" in tests.report.toPlainText()
    assert tests.pairs.rowCount() == 3 and not tests.pairs.isHidden()
    assert tests.pairs.item(0, 0).text() == "Series 1"
    assert tests.pairs.horizontalHeaderItem(2).text() == "Mean difference"
    assert not tests.form.isRowVisible(2), "all-group tests need no group choice"

    tests.test.setCurrentIndex(tests.test.findData("welch_t_groups"))
    assert tests.form.isRowVisible(2) and tests.form.isRowVisible(3)
    assert (tests.group_a.currentText(), tests.group_b.currentText()) == ("Series 1", "Series 2")
    assert "Hedges' g" in tests.report.toPlainText() and tests.pairs.isHidden()

    panel.group.setCurrentIndex(0)  # no groups: back to a column test
    assert tests.test.findData("welch_anova") < 0
    assert tests.test.currentData() == "welch_t"


def test_outliers_within_groups(data) -> None:
    panel = _panel(data, group="")
    panel.tabs.setCurrentWidget(panel.outliers)
    outliers = panel.outliers
    outliers.column.setCurrentText("pIC50")
    outliers.refresh()
    pooled = {outliers.grid.item(r, 0).text() for r in range(outliers.grid.rowCount())}
    assert "C12" not in pooled
    panel.group.setCurrentText("Series")
    panel.invalidate(now=True)
    assert outliers.grid.horizontalHeaderItem(2).text() == "Group"
    found = {outliers.grid.item(r, 0).text() for r in range(outliers.grid.rowCount())}
    assert {"C0", "C12"} <= found
    assert outliers.grid.item(0, 2).text() == "Series 2", "most extreme from its group's median"
    assert "within each of 3 groups" in outliers.description.text()


def test_too_many_groups_is_a_problem(data) -> None:
    panel = _panel(data, group="Run")
    assert panel.summary.note.text() == "Run has more than 40 groups."
    assert panel.summary.grid.rowCount() == 0
    panel.tabs.setCurrentWidget(panel.tests)
    panel.tests.refresh()
    assert "more than 40 groups" in panel.tests.report.toPlainText()


def test_group_by_is_off_where_it_does_not_apply(data) -> None:
    panel = _panel(data)
    assert panel.group.isEnabled()
    panel.tabs.setCurrentWidget(panel.correlation)
    assert not panel.group.isEnabled()
    panel.tabs.setCurrentWidget(panel.fit)
    assert not panel.group.isEnabled()
    panel.tabs.setCurrentWidget(panel.outliers)
    assert panel.group.isEnabled()


def test_grouped_state_round_trips(data) -> None:
    panel = _panel(data)
    panel.tabs.setCurrentWidget(panel.tests)
    tests = panel.tests
    tests.test.setCurrentIndex(tests.test.findData("mann_whitney_groups"))
    tests.group_a.setCurrentText("Series 10")
    tests.group_b.setCurrentText("Series 1")
    state = panel.state()
    assert state["group"] == "Series"
    assert state["tests"]["group_a"] == "Series 10"

    again = data.open_tool("statistics")
    again.set_state(state)
    again.tests.refresh()
    assert again.state() == state
    assert "Cliff's δ" in again.tests.report.toPlainText()


def _numbers(table, name):
    return np.array([float(table.cell(name, int(o)) or "nan") for o in table.oids])


def test_curve_fit_per_group_with_its_plot_and_columns(data) -> None:
    from chemsuite.apps.table.analysis.statistics import fit_curve

    table = data.workspace.table
    table.add_column("cLogP", [f"{(i * 37 % 50) / 10:.1f}" for i in range(len(SERIES))])
    table.convert_column("cLogP", "number")
    panel = _panel(data)
    panel.tabs.setCurrentWidget(panel.fit)
    fit = panel.fit
    fit.x.setCurrentText("cLogP")
    fit.y.setCurrentText("pIC50")
    fit.model.setCurrentIndex(fit.model.findData("polynomial"))
    fit.degree.setValue(2)
    grid = fit.grid
    assert [grid.item(r, 0).text() for r in range(3)] == ["Series 1", "Series 2", "Series 10"]
    assert grid.horizontalHeaderItem(1).text() == "Equation"
    spec = fit.plot.spec()
    assert (spec.kind, spec.x, spec.y, spec.color) == ("scatter", "cLogP", "pIC50", "Series")
    assert spec.fit and (spec.fit_model, spec.fit_degree) == ("polynomial", 2)
    assert len(fit.plot.renderer._fit_lines) == 3, "one curve per group"

    names = fit.add_columns()
    assert set(names.values()) == {"pIC50 Fitted", "pIC50 Residual"}
    assert table.history.undo_label == "Fit pIC50 on cLogP"
    x, y = _numbers(table, "cLogP"), _numbers(table, "pIC50")
    member = np.array(SERIES) == "Series 2"
    own = fit_curve(x[member], y[member], "polynomial", degree=2)
    fitted = _numbers(table, "pIC50 Fitted")
    assert fitted[member] == pytest.approx(own.predict(x[member]), abs=1e-4)
    residual = _numbers(table, "pIC50 Residual")
    assert residual[member] == pytest.approx(y[member] - fitted[member], abs=2e-4)
    blank = np.array(SERIES) == ""
    assert np.isnan(fitted[blank]).all(), "rows in no group get no fitted value"
    table.undo()
    assert "pIC50 Fitted" not in table and "pIC50 Residual" not in table


def test_box_plots_follow_the_tests_and_outliers(data) -> None:
    panel = _panel(data)
    panel.tabs.setCurrentWidget(panel.tests)
    tests = panel.tests
    tests.a.setCurrentText("pIC50")
    tests.refresh()
    assert not tests.plot.isHidden()
    spec = tests.plot.spec()
    assert (spec.kind, spec.x, spec.y) == ("box", "Series", "pIC50")
    tests.test.setCurrentIndex(tests.test.findData("shapiro"))
    assert tests.plot.isHidden(), "a column test has no groups to draw"

    panel.tabs.setCurrentWidget(panel.outliers)
    outliers = panel.outliers
    outliers.column.setCurrentText("pIC50")
    outliers.refresh()
    spec = outliers.plot.spec()
    assert (spec.kind, spec.x, spec.y) == ("box", "Series", "pIC50")
    names = outliers.add_column()
    assert names == {"pIC50 Outlier": "pIC50 Outlier"}
    table = data.workspace.table
    flags = [table.cell("pIC50 Outlier", int(o)) for o in table.oids]
    assert flags[0] == "yes" and flags[12] == "yes"
    assert set(flags[:37]) == {"yes", "no"}
    assert set(flags[37:]) == {""}, "rows in no group are not judged"
    assert table.history.undo_label == "Flag outliers in pIC50"


def test_plots_draw_the_panels_rows_and_close_with_it(data) -> None:
    panel = _panel(data, group="")
    table = data.workspace.table
    panel.scope.setCurrentIndex(panel.scope.findData("selected"))
    data.workspace.selection.set(table.oids[:5].tolist(), "test")
    panel.tabs.setCurrentWidget(panel.outliers)
    panel.outliers.column.setCurrentText("pIC50")
    panel.invalidate(now=True)
    assert sorted(panel.outliers.plot.renderer.oids.tolist()) == table.oids[:5].tolist()
    closed = []
    for tab in (panel.fit, panel.outliers, panel.tests):
        tab.plot.close_panel = lambda tab=tab: closed.append(tab)
    panel.close_panel()
    assert len(closed) == 3
