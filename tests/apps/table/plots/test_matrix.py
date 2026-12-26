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
"""The Scatter Matrix: its cells, their shared ranges, and the selection across them."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import QPointF, Qt

from tests.gui import gui

pytestmark = gui
NONE = Qt.KeyboardModifier.NoModifier
NAMES = ["A", "B", "C", "D"]


@pytest.fixture
def panel(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    rng = np.random.default_rng(5)
    a = rng.normal(5, 1, 80)
    values = {"A": a, "B": 2 * a + rng.normal(0, 0.5, 80), "C": -a, "D": rng.normal(0, 1, 80)}
    columns = {name: [f"{v:.4f}" for v in column] for name, column in values.items()}
    columns["D"][:10] = [""] * 10
    columns["Series"] = ["x", "y"] * 40
    table = Table()
    table.add_rows(columns, undoable=False)
    window._install(Workspace(table))
    window.resize(1300, 900)
    window.show()
    return window.open_tool("matrix")


def cell(panel, row: int, column: int):
    return panel.matrix.panes[panel.matrix._at.index((row, column))]


def test_every_pair_has_its_cell(panel) -> None:
    from chemsuite.apps.table.plots.renderers import HistogramRenderer
    from chemsuite.apps.table.plots.scatter import ScatterRenderer

    matrix = panel.matrix
    assert panel.grid() is matrix and panel.renderer is None and not panel.is_split()
    assert matrix.names == tuple(NAMES)
    assert len(matrix.panes) == 10
    for pane, (row, column) in zip(matrix.panes, matrix._at, strict=True):
        assert type(pane.renderer) is (HistogramRenderer if row == column else ScatterRenderer)
    pane = cell(panel, 3, 1)
    assert (pane.renderer.spec.x, pane.renderer.spec.y) == ("B", "D")
    assert len(pane.renderer.oids) == 70  # those with both values
    assert "80 rows, 4 columns" in panel.summary.text()


@pytest.mark.parametrize("method", ["pearson", "spearman"])
def test_r_is_that_of_the_statistics_panel(panel, method) -> None:
    from chemsuite.apps.table.plotdata.data import numbers
    from chemsuite.apps.table.statistics.columns import correlation_matrix

    panel.set_spec(correlation=method)
    values = [numbers(panel.table, name, panel.oids()) for name in NAMES]
    expected = correlation_matrix(NAMES, values, method)
    cells = panel.matrix._cells
    assert cells[0, 2].text == "-1.00"
    for (row, column), drawn in cells.items():
        assert drawn.isVisible()
        assert drawn.r == pytest.approx(expected.r[row, column])
    at = cells[0, 3].sceneBoundingRect().center()
    hover = panel.matrix.hover_at(at)
    assert hover.title == "A and D" and hover.lines[1] == "70 rows with both"
    assert f"{expected.r[0, 3]:.3f}" in hover.lines[0]


def test_a_selection_made_in_one_cell_shows_in_all(panel) -> None:
    pane = cell(panel, 1, 0)
    drawn = pane.renderer
    pane.box.boxSelected.emit(0, 0, 5, 100, NONE)
    expected = set(drawn.oids[drawn.x <= 5].tolist())
    assert set(panel.selection.oids) == expected and 10 < len(expected) < 70
    other = cell(panel, 2, 1).renderer
    assert len(other._overlay.data) == len(expected)
    # a point, a lasso, and a bar of the histogram
    pane.box.clicked.emit(float(drawn.x[3]), float(drawn.y[3]), NONE)
    assert set(panel.selection.oids) == {int(drawn.oids[3])}
    corners = [(5, -100), (100, -100), (100, 100), (5, 100)]
    pane.box.lassoSelected.emit(np.array(corners, dtype=float), NONE)
    assert set(panel.selection.oids) == set(drawn.oids[drawn.x > 5].tolist())
    bars = cell(panel, 0, 0)
    tallest = int(np.argmax(bars.renderer.counts))
    middle = (bars.renderer.left[tallest] + bars.renderer.right[tallest]) / 2
    bars.box.clicked.emit(float(middle), 0.5, NONE)
    assert len(panel.selection.oids) == bars.renderer.counts[tallest]


def test_panning_a_cell_moves_its_row_and_column(panel) -> None:
    matrix = panel.matrix
    before = list(matrix._ranges)
    moved = cell(panel, 2, 1)
    moved.box.sigRangeChangedManually.emit([True, True])
    moved.box.setRange(xRange=(0, 5), yRange=(-3, -1), padding=0)
    for pane, (row, column) in zip(matrix.panes, matrix._at, strict=True):
        x, y = pane.box.viewRange()
        wanted = {0: before[0], 1: (0, 5), 2: (-3, -1), 3: before[3]}
        assert x == pytest.approx(wanted[column], abs=1e-6)
        if row != column:
            assert y == pytest.approx(wanted[row], abs=1e-6)
    panel.rebuild()  # the view the user chose stays
    assert matrix._ranges[1] == pytest.approx((0, 5))
    panel.reset_view()
    assert matrix._ranges == before


def test_the_cells_line_up(panel) -> None:
    matrix = panel.matrix
    boxes = {at: p.box.sceneBoundingRect() for p, at in zip(matrix.panes, matrix._at, strict=True)}
    for (row, column), box in boxes.items():
        assert box.left() == pytest.approx(boxes[column, column].left(), abs=1.5)
        assert box.top() == pytest.approx(boxes[row, row].top(), abs=1.5)
        assert box.width() == pytest.approx(boxes[0, 0].width(), abs=2)


def test_color_gives_one_legend(panel) -> None:
    panel.set_spec(color="Series")
    assert len(panel.matrix.legend.sections) == 1
    panel.set_spec(legend=False)
    assert panel.matrix.legend is None


def test_too_many_points_are_shaded_and_still_selected(panel, monkeypatch) -> None:
    from chemsuite.apps.table.plots import matrix as module
    from chemsuite.apps.table.plots.renderers import DensityRenderer

    monkeypatch.setattr(module, "MAX_POINTS", 100)
    panel.set_spec(color="Series")
    pane = cell(panel, 1, 0)
    assert isinstance(pane.renderer, DensityRenderer)
    assert "shaded by count" in panel.summary.text()
    pane.box.boxSelected.emit(0, 0, 5, 100, NONE)
    expected = set(pane.renderer.oids[pane.renderer.x <= 5].tolist())
    assert set(panel.selection.oids) == expected


def test_columns_and_other_kinds(panel) -> None:
    panel.set_spec(columns=["D", "A"])
    assert panel.matrix.names == ("D", "A") and len(panel.matrix.panes) == 3
    assert sum(c.isVisible() for c in panel.matrix._cells.values()) == 1
    panel.set_spec(columns=["A"])
    assert panel.summary.text() == "Choose at least two number columns."
    assert not panel.matrix.panes
    panel.set_spec(kind="scatter", x="A", y="B")
    assert panel.grid() is None and len(panel.renderer.oids) == 80
    panel.set_spec(kind="matrix", columns=NAMES)
    assert len(panel.matrix.panes) == 10
    panel.set_spec(kind="scatter", split="Series")
    assert panel.is_split() and not panel.matrix.panes


def test_more_columns_than_it_draws_are_said(window) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    names = [f"n{i}" for i in range(10)]
    rows = {n: [str(i * j % 7) for j in range(9)] for i, n in enumerate(names, 1)}
    table.add_rows(rows, undoable=False)
    window._install(Workspace(table))
    panel = window.open_tool("matrix")
    assert len(panel.matrix.names) == 5  # what a new one starts with
    panel.set_spec(columns=names)
    assert len(panel.matrix.names) == 8
    assert "the first 8 of 10 columns" in panel.summary.text()


def test_cards_stand_at_the_points(panel) -> None:
    drawn = cell(panel, 1, 0)
    oid = int(drawn.renderer.oids[4])
    first = panel.matrix.points_of(np.array([oid]))[0]
    i = list(drawn.renderer.oids).index(oid)
    at = drawn.box.mapViewToScene(QPointF(drawn.renderer.x[i], drawn.renderer.y[i]))
    pixel = panel.matrix.mapFromScene(at)
    assert first == (oid, pixel.x(), pixel.y())


def test_saved_and_reopened(panel, window, tmp_path, qtbot) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    panel.set_spec(columns=["C", "A", "B"], correlation="spearman", color="Series")
    path = tmp_path / "m.csd"
    assert window._save_to(path)
    window._install(Workspace(Table()))  # an empty window is reused
    window.open_path(path)
    qtbot.waitUntil(lambda: len(window.panels) == 1, timeout=10_000)
    (again,) = window.panels
    assert again.matrix.names == ("C", "A", "B")
    assert again.spec().correlation == "spearman" and again.spec().color == "Series"


@pytest.mark.parametrize("kind", ["png", "svg", "pdf"])
def test_exported(panel, tmp_path, kind) -> None:
    path = tmp_path / f"m.{kind}"
    assert panel.export(path) and path.stat().st_size > 3000
