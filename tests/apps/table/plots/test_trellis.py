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
"""Small multiples: a plot split into a pane per value of a column."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import QPointF, Qt

from tests.gui import gui

pytestmark = gui

NONE = Qt.KeyboardModifier.NoModifier
SHIFT = Qt.KeyboardModifier.ShiftModifier
ASSAYS = ["Assay 10"] * 6 + ["Assay 2"] * 5 + [""] * 2


@pytest.fixture
def data(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    n = len(ASSAYS)
    table.add_rows(
        {
            "ID": [f"C{i}" for i in range(n)],
            "Assay": ASSAYS,
            # Beta is the commonest in Assay 2 only
            "Series": ["Alpha"] * 6 + ["Beta"] * 3 + ["Alpha"] * 2 + ["Beta", "Gamma"],
            "MW": [str(200 + 10 * i) for i in range(n)],
            "pIC50": [str(4 + i / 4) for i in range(n)],
            "LogP": [str((i * 7) % 5) for i in range(n)],
            "LogP Predicted": [str((i * 7) % 5 + 0.5) for i in range(n)],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    window.resize(1400, 800)
    return window


@pytest.fixture
def panel(data):
    panel = data.open_tool("scatter")
    panel.set_spec(x="MW", y="pIC50", split="Assay")
    return panel


def ids(data, oids) -> list[str]:
    table = data.workspace.table
    return [table.cell("ID", int(o)) for o in sorted(oids)]


def selected(data) -> list[str]:
    return ids(data, data.workspace.selection.oids)


KINDS = {
    "scatter": {"x": "MW", "y": "pIC50"},
    "line": {"x": "MW", "y": "pIC50", "color": "Series"},
    "histogram": {"x": "pIC50"},
    "bar": {"x": "Series", "y": "pIC50"},
    "box": {"x": "Series", "y": "pIC50"},
    "density": {"x": "MW", "y": "pIC50"},
    "radar": {"columns": ["MW", "pIC50", "LogP"]},
    "obspred": {"x": "LogP", "y": "LogP Predicted"},
}


@pytest.mark.parametrize("kind", KINDS)
def test_each_pane_draws_its_own_rows_on_the_same_axes(data, kind) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(kind=kind, split="Assay", **KINDS[kind])
    panes = panel.trellis.panes
    assert panel.is_split() and panel.renderer is None
    assert [p.facet.label for p in panes] == ["Assay 2", "Assay 10", "(blank)"]
    assert [p.header.text for p in panes] == ["Assay 2 (5)", "Assay 10 (6)", "(blank) (2)"]
    for pane in panes:
        assert sorted(pane.renderer.oids) == sorted(pane.facet.oids)
    assert sorted(panel.trellis.oids) == sorted(data.workspace.table.oids)
    first = panes[0].box.viewRange()
    assert all(p.box.viewRange() == first for p in panes)
    if kind != "radar":
        for pane in panes:
            for item in pane.box.addedItems:
                assert item.scene() is panel.trellis.scene()


def test_colors_sizes_and_groups_mean_the_same_in_every_pane(panel) -> None:
    panel.set_spec(color="Series", size="LogP")
    colors: dict[str, set] = {}
    for pane in panel.trellis.panes:
        for layer in pane.renderer._layers:
            name = layer.opts["name"].rsplit(" (", 1)[0]
            colors.setdefault(name, set()).add(layer.opts["brush"].color().name())
    assert set(colors) == {"Alpha", "Beta", "Gamma"}
    assert all(len(found) == 1 for found in colors.values())
    assert len({c for found in colors.values() for c in found}) == 3
    sizes = {}  # one LogP value, one size
    table = panel.table
    for pane in panel.trellis.panes:
        for oid, size in zip(pane.renderer.oids, pane.renderer.sizes, strict=True):
            sizes.setdefault(table.cell("LogP", int(oid)), set()).add(float(size))
    assert all(len(found) == 1 for found in sizes.values())
    legend = panel.trellis.legend
    assert [s.title for s in legend.sections] == ["Series", "LogP"]
    assert [label for _rgb, label in legend.sections[0].items] == [
        "Alpha (8)", "Beta (4)", "Gamma (1)"
    ]  # fmt: skip
    panel.set_spec(kind="box", x="Series", y="pIC50")
    assert {tuple(p.renderer.labels) for p in panel.trellis.panes} == {("Alpha", "Beta", "Gamma")}
    panel.set_spec(kind="histogram", x="pIC50")
    assert len({tuple(p.renderer.left) for p in panel.trellis.panes}) == 1
    assert panel.trellis.legend is None


def test_a_value_has_one_color_and_the_scale_covers_every_pane(panel) -> None:
    panel.set_spec(color="LogP")
    table, found = panel.table, {}
    for pane in panel.trellis.panes:
        (layer,) = pane.renderer._layers
        for oid, brush in zip(pane.renderer.oids, layer.data["brush"], strict=True):
            found.setdefault(table.cell("LogP", int(oid)), set()).add(brush.color().name())
    assert len(found) == 5 and all(len(colors) == 1 for colors in found.values())
    assert len({c for colors in found.values() for c in colors}) == 5
    (scale,) = panel.trellis.legend.sections
    assert (scale.lo, scale.hi) == (0.0, 4.0)


def test_resizing_places_the_panes_again(data, panel, qtbot) -> None:
    data.show()
    trellis = panel.trellis
    qtbot.waitUntil(lambda: trellis.isVisible() and not trellis.resizing)
    before = trellis.panes[0].box.width()
    data.resize(1000, 700)
    qtbot.waitUntil(lambda: not trellis.resizing and trellis.panes[0].box.width() != before)
    sizes = {(round(p.box.width()), round(p.box.height())) for p in trellis.panes}
    assert len(sizes) == 1  # all one size
    width = trellis.canvas.size().width()
    assert all(p.plot.geometry().right() <= width for p in trellis.panes)


def test_density_shades_follow_the_densest_pane(panel) -> None:
    panel.set_spec(kind="density", bins=2)
    panes = panel.trellis.panes
    assert len({tuple(p.renderer.grid.x_edges) for p in panes}) == 1
    densest = max(p.renderer.grid.counts.max() for p in panes)
    for pane in panes:
        assert pane.renderer._image.levels[1] == pytest.approx(np.log1p(densest))


def test_panning_one_pane_moves_all_until_the_view_is_reset(panel) -> None:
    panes = panel.trellis.panes
    fitted = panes[0].box.viewRange()
    panes[1].box.sigRangeChangedManually.emit([True, True])
    panes[1].box.setRange(xRange=(210, 260), yRange=(5, 6), padding=0)
    assert all(p.box.viewRange() == [[210, 260], [5, 6]] for p in panes)
    panel.rebuild()  # an edit in the table keeps the view
    assert all(p.box.viewRange() == [[210, 260], [5, 6]] for p in panel.trellis.panes)
    panel.reset_view()
    assert all(p.box.viewRange() == fitted for p in panes)


def test_a_free_y_axis_is_each_panes_own(panel) -> None:
    shared = [p.plot.getAxis("left").style["showValues"] for p in panel.trellis.panes]
    assert not all(shared)
    panel.set_spec(free_y=True)
    panes = panel.trellis.panes
    ranges = [p.box.viewRange() for p in panes]
    assert ranges[0][0] == ranges[1][0] and ranges[0][1] != ranges[1][1]
    assert all(p.plot.getAxis("left").style["showValues"] for p in panes)
    panes[0].box.setRange(xRange=(210, 260), yRange=(5, 6), padding=0)
    assert panes[1].box.viewRange() == [[210, 260], ranges[1][1]]
    panel.set_spec(kind="obspred", x="LogP", y="LogP Predicted")  # one y = x line
    assert not panel.spec().free_y and panel.state()["free_y"]


def test_selecting_in_a_pane(data, panel) -> None:
    panes = panel.trellis.panes  # Assay 2 is C6 to C10: MW 260 to 300
    panes[0].box.boxSelected.emit(0, 0, 275, 10, NONE)
    assert selected(data) == ["C6", "C7"]  # C0 to C5 are in the box too, but in another pane
    polygon = np.array([(195, 3), (215, 3), (215, 6), (195, 6)])
    panes[1].box.lassoSelected.emit(polygon, SHIFT)
    assert selected(data) == ["C0", "C1", "C6", "C7"]
    panes[1].box.clicked.emit(220, 4.5, NONE)
    assert selected(data) == ["C2"]
    panes[2].header.clicked.emit(NONE)
    assert selected(data) == ["C11", "C12"]


def test_the_tables_selection_shows_in_its_pane_and_dims_all(data, panel) -> None:
    oid = int(data.workspace.table.oids[0])
    data.workspace.selection.set([oid], "elsewhere")
    marked = [len(p.renderer._overlay.data) for p in panel.trellis.panes]
    assert marked == [0, 1, 0]
    for kind in ("scatter", "histogram", "bar"):
        panel.set_spec(kind=kind, x="Series" if kind == "bar" else "pIC50", y="pIC50")
        for pane in panel.trellis.panes:
            drawn = pane.renderer
            for item in drawn._layers if kind == "scatter" else [drawn._bars]:
                assert item.opacity() < 1


def test_hover_and_pinned_cards_find_the_point_in_its_pane(data, panel, qtbot) -> None:
    from chemsuite.apps.table.plots.cards import CardOptions

    window = data
    window.show()
    qtbot.waitUntil(lambda: panel.trellis.isVisible() and not panel.trellis.resizing)
    pane = panel.trellis.panes[0]
    at = pane.box.mapViewToScene(QPointF(260, 5.5))  # C6
    hover = panel.trellis.hover_at(at)
    assert ids(data, [hover.oid]) == ["C6"]
    assert panel.trellis.hover_at(QPointF(1, 1)) is None
    panel.set_card_options(CardOptions(when="both"))
    data.workspace.selection.set([hover.oid], "elsewhere")
    ((card, x, y),) = panel.pinned.cards.values()
    pixel = panel.trellis.mapFromScene(at)
    assert abs(x - pixel.x()) <= 1 and abs(y - pixel.y()) <= 1 and not card.isHidden()
    pane.box.setRange(xRange=(290, 400), padding=0)  # out of view: no card over a neighbor
    assert not panel.pinned.cards


def test_the_rest_share_a_pane(panel) -> None:
    panel.set_spec(split="ID", split_panes=3)
    labels = [p.facet.label for p in panel.trellis.panes]
    assert len(labels) == 4 and labels[-1] == "Other"
    assert len(panel.trellis.panes[-1].facet.oids) == len(ASSAYS) - 3


def test_a_split_plot_is_saved_and_goes_back_to_one(data, panel) -> None:
    panel.set_spec(split_panes=5, free_y=True)
    state = panel.state()
    assert (state["split"], state["split_panes"], state["free_y"]) == ("Assay", 5, True)
    again = data.open_tool("scatter")
    again.set_state(state)
    assert again.is_split() and len(again.trellis.panes) == 3
    again.set_spec(split=None)
    assert not again.is_split() and len(again.renderer.oids) == len(ASSAYS)
    assert again.stack.currentWidget() is again.plot_widget and not again.trellis.panes


def test_a_kind_without_panes_keeps_the_choice(data, panel) -> None:
    panel.set_spec(kind="heatmap")
    assert not panel.is_split() and panel.state()["split"] == "Assay"
    assert not panel.controls.form.isRowVisible(panel.controls.split.column)
    panel.set_spec(kind="scatter")
    assert panel.is_split()


def test_the_settings_show_what_applies(panel) -> None:
    form, split = panel.controls.form, panel.controls.split
    assert form.isRowVisible(split.panes) and form.isRowVisible(split.free_y)
    panel.set_spec(kind="radar")
    assert form.isRowVisible(split.panes) and not form.isRowVisible(split.free_y)
    panel.set_spec(split=None)
    assert form.isRowVisible(split.column) and not form.isRowVisible(split.panes)


def test_a_removed_split_column_leaves_one_plot(data, panel, qtbot) -> None:
    data.workspace.table.remove_columns(["Assay"])
    qtbot.waitUntil(lambda: not panel.is_split())
    assert len(panel.renderer.oids) == len(ASSAYS)


def test_filtering_every_row_away_leaves_no_panes(panel) -> None:
    empty = np.empty(0, dtype=np.int64)
    panel._rows = lambda: empty
    panel.rebuild()
    panel.reset_view()
    assert panel.is_split() and not panel.trellis.panes and not len(panel.trellis.oids)


@pytest.mark.parametrize("suffix", [".png", ".svg"])
def test_the_whole_grid_is_exported_on_its_background(panel, tmp_path, suffix) -> None:
    from PySide6.QtGui import QImage

    panel.set_spec(color="Series", plot_title="Potency", background=[10, 20, 80])
    path = tmp_path / f"grid{suffix}"
    panel.export(path)
    image = QImage(str(path))
    assert image.pixelColor(2, 2).getRgb()[:3] == (10, 20, 80)
    size = panel.trellis.canvas.size()
    assert image.width() / image.height() == pytest.approx(size.width() / size.height(), rel=0.02)


def test_a_dark_theme_is_saved_on_white(panel, tmp_path) -> None:
    from PySide6.QtGui import QImage

    from tests.apps.table.plots.test_plots import _darken

    _darken(panel)
    panel.rebuild()
    assert panel.trellis.backgroundBrush().color().lightness() < 60
    panel.export(tmp_path / "grid.png")
    assert QImage(str(tmp_path / "grid.png")).pixelColor(2, 2).lightness() == 255
    assert panel.trellis.backgroundBrush().color().lightness() < 60


def test_a_waterfall_splits_into_a_pane_per_value(data) -> None:
    panel = data.open_tool("waterfall")
    panel.set_spec(y="pIC50", split="Series")
    grid = panel.grid()
    assert [pane.facet.label for pane in grid.panes] == ["Alpha", "Beta", "Gamma"]
    first = grid.panes[0].renderer
    assert first.y.tolist() == sorted(first.y.tolist(), reverse=True)  # ranked within its pane
    assert len(first.y) == 8 and first.whole is not None  # the colors agree across the panes
