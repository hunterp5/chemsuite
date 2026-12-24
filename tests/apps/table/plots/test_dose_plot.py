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
"""Plot ▸ Dose-Response: the compounds' points and curves read from a fitted set, on a log
concentration axis, chosen by the selection and selecting in turn."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import Qt

from chemsuite.apps.table.doseresponse.batch import Settings, fit_set
from chemsuite.apps.table.doseresponse.model import predict
from chemsuite.apps.table.doseresponse.points import Points
from chemsuite.apps.table.doseresponse.report import Naming
from tests.gui import gui

pytestmark = gui

NONE = Qt.KeyboardModifier.NoModifier
CONCS = np.repeat([0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0], 2)  # µM
#: log10 IC50 (µM) of each compound; C is inactive (points only)
TRUTH = {"A": -1.5, "B": 0.0, "C": None, **{f"X{i}": 0.1 * i - 1 for i in range(12)}}


def compound(log_ic50: float | None, seed: int) -> Points:
    rng = np.random.default_rng(seed)
    x = np.log10(CONCS)
    clean = np.zeros(len(x)) if log_ic50 is None else predict(x, 0.0, 100.0, log_ic50, 1.0)
    return Points.of(CONCS, clean + rng.normal(0, 2.0, len(x)))


@pytest.fixture
def results(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.tools.doseresponse.results import result_table

    points = [compound(v, i) for i, v in enumerate(TRUTH.values())]
    points[0] = points[0].toggled(0)  # A's first point left out
    table = result_table(list(TRUTH), points, fit_set(points, Settings()), {}, Naming())
    window._install(Workspace(table))
    return window


def oid_of(window, name: str) -> int:
    table = window.workspace.table
    return next(int(o) for o in table.oids if table.cell("ID", int(o)) == name)


def test_with_nothing_selected_the_first_compounds_are_drawn(results) -> None:
    panel = results.open_tool("dose")
    assert panel.renderer.__class__.__name__ == "DoseRenderer"
    assert panel.plot.getAxis("bottom").logMode  # concentrations on a log axis
    drawn = set(panel.renderer._poids.tolist())
    assert len(drawn) == 12 and oid_of(results, "A") in drawn
    assert "15 compounds" in panel.summary.text()


def test_the_selected_compounds_are_drawn_with_curves_where_fitted(results) -> None:
    panel = results.open_tool("dose")
    a, c = oid_of(results, "A"), oid_of(results, "C")
    results.workspace.selection.set([a, c], "test")
    renderer = panel.renderer
    assert set(renderer._poids.tolist()) == {a, c}
    curves = [i for i in renderer._items if i.__class__.__name__ == "PlotDataItem"]
    assert len(curves) == 1  # C is inactive: its points only
    x, _y = curves[0].getData()
    assert x.min() == pytest.approx(np.log10(0.01) - 0.3)
    hover = renderer.hover(results.workspace.table, np.log10(0.01), renderer._py[0], 1, 1)
    assert hover.title == "A" and "left out of the fit" in hover.lines[0]
    assert hover.lines[1].startswith("IC50 (µM): ")


def test_with_nothing_selected_the_current_row_is_drawn(results) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext

    panel = results.open_tool("dose")
    a, b = oid_of(results, "A"), oid_of(results, "B")
    assert ToolContext(results).set_current_oid(b)
    assert set(panel.renderer._poids.tolist()) == {b}
    results.workspace.selection.set([a], "test")  # a selection wins over the current row
    assert set(panel.renderer._poids.tolist()) == {a}
    results.workspace.selection.set([], "test")
    assert set(panel.renderer._poids.tolist()) == {b}
    panel.rebuild()  # a redraw keeps following it
    assert set(panel.renderer._poids.tolist()) == {b}


def test_a_box_selects_the_compounds_under_it(results) -> None:
    panel = results.open_tool("dose")
    a, b = oid_of(results, "A"), oid_of(results, "B")
    results.workspace.selection.set([a, b], "test")
    # the top of the curves: B (IC50 1 µM) is still rising at 0.3 µM, A (0.03 µM) is at 90
    panel.view_box.boxSelected.emit(np.log10(0.25), 80, np.log10(0.35), 110, NONE)
    assert results.workspace.selection.oids == {a}


def test_a_table_without_points_says_so(window) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.plot.tool import TOOLS

    dose = next(t for t in TOOLS if t.id == "dose")
    assert "Points" in dose.unavailable(ToolContext(window).table)
    assert not window._tool_actions["dose"].isEnabled()


def test_the_plot_reopens_with_its_document(results, qtbot, tmp_path) -> None:
    from tests.apps.table.document.test_session import reopen

    results.open_tool("dose")
    reopen(results, qtbot, tmp_path / "curves.csd")
    panel = next(p for p in results.panels if p.__class__.__name__ == "PlotPanel")
    assert panel.renderer.__class__.__name__ == "DoseRenderer"
    b = oid_of(results, "B")
    results.workspace.selection.set([b], "test")
    assert set(panel.renderer._poids.tolist()) == {b}


def test_split_by_compound_each_curve_has_a_pane(results) -> None:
    panel = results.open_tool("dose")
    panel.set_spec(split="ID", split_panes=6)
    trellis = panel.trellis
    assert len(trellis.panes) == 6  # the other compounds are left out, not piled in one pane
    assert "9 rows left out" in panel.summary.text()
    for pane in trellis.panes:
        assert set(pane.renderer._poids.tolist()) == set(pane.facet.oids.tolist())
        assert pane.renderer._legend is None  # its header names it
        assert pane.plot.getAxis("bottom").logMode
    first = trellis.panes[0].box.viewRange()
    assert first[0][0] < -2 and first[0][1] > np.log10(30)  # fitted to the curves
    assert all(p.box.viewRange() == first for p in trellis.panes)


def test_a_selection_stands_out_among_the_panes_of_a_split(results) -> None:
    panel = results.open_tool("dose")
    panel.set_spec(split="ID", split_panes=6)
    chosen, other = panel.trellis.panes[:2]
    items = list(other.renderer._items)
    results.workspace.selection.set([int(chosen.facet.oids[0])], "test")
    assert all(i.opacity() == 1 for i in chosen.renderer._items)
    assert other.renderer._items == items and all(i.opacity() < 1 for i in items)
    results.workspace.selection.set([], "test")
    assert all(i.opacity() == 1 for i in items)
