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
"""Plot ▸ Heatmap: rows × number columns as cells, clustered on request, selecting rows."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import Qt

from tests.gui import gui

pytestmark = gui

NONE = Qt.KeyboardModifier.NoModifier


@pytest.fixture
def data(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {  # A and C are alike, so are B and D; F has no value at all
            "ID": ["A", "B", "C", "D", "E", "F"],
            "Kinase 1": ["9", "5", "8.8", "5.2", "7", ""],
            "Kinase 2": ["8", "4", "8.1", "4.2", "", ""],
            "Kinase 3": ["7", "6", "7.2", "6.1", "6.5", ""],
            "Series": ["x", "y", "x", "y", "z", "z"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    return window


def names(window, oids) -> list[str]:
    table = window.workspace.table
    return [table.cell("ID", int(o)) for o in oids]


def test_it_draws_the_number_columns_named_by_id(data) -> None:
    panel = data.open_tool("heatmap")
    renderer = panel.renderer
    assert renderer.__class__.__name__ == "HeatmapRenderer"
    assert renderer.matrix.columns == ("Kinase 1", "Kinase 2", "Kinase 3")
    assert names(data, renderer.oids) == ["A", "B", "C", "D", "E"]  # table order; F left out
    assert renderer.labels == ["A", "B", "C", "D", "E"]
    assert "5 rows × 3 columns" in panel.summary.text()
    assert "1 row without a value left out" in panel.summary.text()
    ticks = panel.plot.getAxis("bottom")._tickLevels[0]
    assert [t for _x, t in ticks] == ["Kinase 1", "Kinase 2", "Kinase 3"]
    assert tuple(renderer._items[0].levels) == (0, 255)  # cells colored as the bar shows
    bar = renderer._bar
    assert bar is not None and bar.scene() is not None  # beside the plot, not over the cells
    panel.set_spec(kind="scatter", x="Kinase 1", y="Kinase 2")  # another kind leaves nothing
    assert bar.scene() is None and panel.plot.getAxis("bottom")._tickLevels is None


def test_clustering_puts_alike_rows_together_and_draws_the_trees(data) -> None:
    panel = data.open_tool("heatmap")
    form = panel.options.form
    assert not form.isRowVisible(panel.controls.heat_linkage)
    panel.view_box.disableAutoRange()  # as after a pan: turning Cluster on fits the view again
    panel.set_spec(heat_cluster="both")
    assert form.isRowVisible(panel.controls.heat_linkage)
    renderer = panel.renderer
    order = names(data, renderer.oids)
    assert abs(order.index("A") - order.index("C")) == 1
    assert abs(order.index("B") - order.index("D")) == 1
    assert renderer.matrix.row_tree is not None and renderer.matrix.column_tree is not None
    assert "1 blank cell given the column mean" in panel.summary.text()  # E's Kinase 2
    assert all(panel.view_box.state["autoRange"])
    panel.view_box.updateAutoRange()  # what the next paint does
    x_range, y_range = panel.view_box.viewRange()
    assert x_range[0] < -1 and y_range[1] > 6  # the view grew to show both trees
    trees = [i for i in renderer._items if i.__class__.__name__ == "PlotDataItem"]
    assert len(trees) == 2


def test_click_and_box_select_rows(data) -> None:
    panel = data.open_tool("heatmap")
    selection = data.workspace.selection
    panel._on_click(1.5, 4.5, NONE)  # the top row's middle cell
    assert names(data, selection.oids) == ["A"]
    panel.view_box.boxSelected.emit(0.2, 2.6, 0.8, 3.9, NONE)  # the second and third rows
    assert sorted(names(data, selection.oids)) == ["B", "C"]
    marks = panel.renderer._marks
    assert marks is not None and len(marks.opts["y0"]) == 2
    triangle = np.array([[-1.0, 0.0], [5.0, 0.0], [-1.0, 2.4]])  # the bottom-left cell centers
    assert sorted(names(data, panel.renderer.hit_lasso(triangle))) == ["D", "E"]


def test_hover_shows_the_cell_value_and_its_scaled_value(data) -> None:
    panel = data.open_tool("heatmap")
    panel.set_spec(heat_scaling="zscore")
    renderer = panel.renderer
    hover = renderer.hover(data.workspace.table, 0.5, 4.5, 1, 1)
    assert hover.title == "A" and hover.lines[0] == "Kinase 1: 9"
    assert hover.lines[1].startswith("Z-score: 1.")
    blank = renderer.hover(data.workspace.table, 1.5, 0.5, 1, 1)  # E's Kinase 2
    assert blank.lines == ("Kinase 2: (blank)",)
    assert renderer.hover(data.workspace.table, -0.5, 0.5, 1, 1) is None


def test_the_settings_reopen_with_the_document(data, qtbot, tmp_path) -> None:
    from tests.apps.table.document.test_session import reopen

    panel = data.open_tool("heatmap")
    panel.set_spec(columns=["Kinase 3", "Kinase 1"], heat_cluster="rows", heat_linkage="ward")
    panel.set_spec(heat_scaling="minmax", row_labels="Series")
    reopen(data, qtbot, tmp_path / "panel.csd")
    panel = next(p for p in data.panels if p.__class__.__name__ == "PlotPanel")
    spec = panel.spec()
    assert spec.kind == "heatmap" and spec.columns == ("Kinase 3", "Kinase 1")
    assert (spec.heat_cluster, spec.heat_linkage) == ("rows", "ward")
    assert (spec.heat_scaling, spec.row_labels) == ("minmax", "Series")


def test_it_needs_two_number_columns(window) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows({"ID": ["A"], "pIC50": ["5"]}, undoable=False)
    window._install(Workspace(table))
    assert not window._tool_actions["heatmap"].isEnabled()
