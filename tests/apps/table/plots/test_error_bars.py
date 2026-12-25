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
"""Error bars on Scatter and Line."""

from __future__ import annotations

import numpy as np
import pytest

from tests.gui import gui

pytestmark = gui

TIME = [1, 1, 1, 10, 10, 10, 100]
Y = [5.0, 6.0, 7.0, 10.0, 20.0, 30.0, 50.0]


@pytest.fixture
def panel(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": ["A", "A", "B", "B", "B", "", ""],
            "Group": ["g", "g", "h", "g", "g", "h", "h"],
            "Time": [str(t) for t in TIME],
            "Y": [str(y) for y in Y],
            "Error": ["1", "0.5", "", "-2", "10", "40", "5"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    panel = window.open_tool("scatter")
    panel.set_spec(x="Time", y="Y")
    return panel


def rows(panel) -> list[int]:
    return list(panel.table.oids)


def curves(panel):
    import pyqtgraph as pg

    return [i for i in panel.renderer.errors._bars if isinstance(i, pg.PlotCurveItem)]


def test_the_mean_stands_over_its_faded_replicates(panel) -> None:
    panel.set_spec(error_bars="sd")
    means = panel.renderer.errors.means
    assert means.x.tolist() == [1, 10, 100] and means.y.tolist() == [6, 20, 50]
    (bars,) = curves(panel)
    assert bars.xData.tolist() == [1, 1, 10, 10] and bars.yData.tolist() == [5, 7, 10, 30]
    assert all(layer.opacity() == pytest.approx(0.4) for layer in panel.renderer._layers)
    assert "3 means ± SD (1 of one row, without a bar)" in panel.summary.text()
    panel.set_spec(error_bars=None)
    assert panel.renderer.errors.means is None and not curves(panel)
    assert all(layer.opacity() == 1 for layer in panel.renderer._layers)


def test_clicking_a_mean_selects_its_rows_and_a_replicate_only_itself(panel) -> None:
    panel.set_spec(error_bars="sd")
    renderer, oids = panel.renderer, rows(panel)
    # a tenth of a unit to a pixel, up and across
    assert renderer.hit_point(10, 20.1, 0.1, 0.1).tolist() == oids[3:6]
    assert renderer.hit_point(10, 29.9, 0.1, 0.1).tolist() == [oids[5]]
    assert renderer.hit_point(100, 50, 0.1, 0.1).tolist() == [oids[6]]
    hover = renderer.hover(panel.table, 10, 20, 0.1, 0.1)
    assert hover.oid is None and hover.lines == ("Time: 10", "Y: 20 ± 10", "SD, n = 3")
    assert renderer.hover(panel.table, 100, 50, 0.1, 0.1).oid == oids[6]
    assert renderer.hit_point(50, 5, 0.1, 0.1).tolist() == []


def test_a_mean_is_marked_when_all_its_rows_are_selected(panel) -> None:
    panel.set_spec(error_bars="sem")
    oids, errors = rows(panel), panel.renderer.errors
    panel._select(np.array(oids[3:6]), panel_modifiers())
    assert errors._chosen.data["x"].tolist() == [10]
    panel._select(np.array(oids[3:5]), panel_modifiers())
    assert len(errors._chosen.data) == 0 and len(panel.renderer._overlay.data) == 2


def panel_modifiers():
    from PySide6.QtCore import Qt

    return Qt.KeyboardModifier.NoModifier


def test_categories_are_never_averaged_together(panel) -> None:
    panel.set_spec(error_bars="sd", color="Group")
    means = panel.renderer.errors.means
    assert sorted(zip(means.x.tolist(), means.y.tolist(), strict=True)) == [
        (1, 5.5), (1, 7), (10, 15), (10, 30), (100, 50),
    ]  # fmt: skip
    panel.set_spec(color=None, shape="Group")
    assert len(panel.renderer.errors.means.n) == 5
    panel.set_spec(color="Y")  # number colors do not split the replicates; shapes still do
    assert len(panel.renderer.errors.means.n) == 5
    panel.set_spec(shape=None)
    assert len(panel.renderer.errors.means.n) == 3


def test_replicates_by_a_column_have_a_bar_in_x_too(panel) -> None:
    panel.set_spec(error_bars="sd", replicates="ID")
    means = panel.renderer.errors.means
    assert sorted(means.n.tolist()) == [1, 1, 2, 3], "blank IDs are replicates of nothing"
    b = means.n.tolist().index(3)
    assert means.x[b] == pytest.approx(7) and np.isfinite(means.dx[b])
    assert len(curves(panel)) == 2
    hover = panel.renderer._hover_mean(panel.table, b)
    assert hover.title == "B" and hover.lines[0].startswith("Time: 7 ± ")


def test_error_bars_from_a_column(panel) -> None:
    panel.set_spec(error_bars="column")
    assert "choose a column for the error bars" in panel.summary.text() and not curves(panel)
    panel.set_spec(error_column="Error")
    (bars,) = curves(panel)
    # no bar for a blank or a negative value
    assert bars.yData.tolist() == [4, 6, 5.5, 6.5, 10, 30, -10, 70, 45, 55]
    assert panel.renderer.errors.means is None
    assert all(layer.opacity() == 1 for layer in panel.renderer._layers)
    panel.set_spec(log_y=True)
    (bars,) = curves(panel)
    assert (10 ** bars.yData[6:8]).tolist() == pytest.approx([30, 70]), "no end below zero"


def test_a_log_axis_averages_the_logs(panel) -> None:
    panel.set_spec(error_bars="sd", log_y=True)
    means = panel.renderer.errors.means
    assert 10 ** means.y[1] == pytest.approx((10 * 20 * 30) ** (1 / 3))
    line = panel.renderer._hover_mean(panel.table, 1).lines[1]
    assert line.startswith("Y: 18.17 (") and " to " in line


def test_a_line_goes_through_the_means(panel) -> None:
    panel.set_spec(kind="line", error_bars="ci", shape="Group")
    renderer = panel.renderer
    (line,) = renderer._lines
    assert line.yData.tolist() == renderer.errors.means.y.tolist() == [6, 20, 50]


def test_the_rows_shown_and_what_is_saved(panel) -> None:
    form, series = panel.controls.form, panel.controls.series

    def shown() -> list[bool]:
        return [form.isRowVisible(w) for w in series.combos[1:]]

    assert shown() == [True, False, False]
    panel.set_spec(error_bars="sd", replicates="ID")
    assert shown() == [True, False, True]
    panel.set_spec(kind="line")
    assert shown() == [True, False, False] and panel.spec().replicates is None
    panel.set_spec(error_bars="column", error_column="Error")
    assert shown() == [True, True, False]
    panel.set_spec(kind="histogram")
    assert shown() == [False] * 3 and panel.spec().error_bars is None
    saved = panel.state()
    assert (saved["error_bars"], saved["error_column"], saved["replicates"]) == (
        "column", "Error", "ID",
    )  # fmt: skip
    panel.set_spec(kind="scatter", error_bars=None, error_column=None, replicates=None)
    panel.set_state(saved | {"kind": "scatter", "replicates": "gone"})
    spec = panel.spec()
    assert (spec.error_bars, spec.error_column, spec.replicates) == ("column", "Error", None)


def test_each_pane_averages_its_own_rows(panel) -> None:
    panel.set_spec(error_bars="sd", split="Group", color="Y")
    g, h = (p.renderer.errors.means for p in panel.trellis.panes)
    assert g.y.tolist() == [5.5, 15] and h.y.tolist() == [7, 30, 50]
