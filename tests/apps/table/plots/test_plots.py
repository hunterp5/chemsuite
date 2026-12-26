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
import warnings

import numpy as np
import pyqtgraph as pg
import pytest
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QImage, QPainter

from chemsuite.apps.table.plotdata.pie import MAX_SLICES
from tests.gui import destroy_now, gui

pytestmark = gui


@pytest.fixture(autouse=True)
def gpu(monkeypatch):
    """The offscreen platform has no GPU drawing, so a 3D view would report it and the plot
    fall back to 2D; the tests act as if drawing works (the 3D scene is built all the same)
    and call the real handler when testing the fallback."""
    from chemsuite.apps.table.plots.panel import PlotPanel

    real = PlotPanel._3d_failed
    monkeypatch.setattr(PlotPanel, "_3d_failed", lambda self: None)
    return real


NONE = Qt.KeyboardModifier.NoModifier
SHIFT = Qt.KeyboardModifier.ShiftModifier
CTRL = Qt.KeyboardModifier.ControlModifier


@pytest.fixture
def data(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": ["A", "B", "C", "D", "E"],
            "MW": ["100", "200", "300", "400", ""],
            "pIC50": ["5", "6", "7", "8", "9"],
            "Series": ["x", "y", "x", "z", "x"],
            "Letter": ["early", "late", "early", "late", "late"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    return window


def ids(window, oids) -> list[str]:
    table = window.workspace.table
    return sorted(table.cell("ID", int(o)) for o in oids)


def test_scatter_opens_in_a_dock_with_defaults(data) -> None:
    panel = data.open_tool("scatter")
    assert panel in data.panels
    assert panel.spec().x == "MW" and panel.spec().y == "pIC50"
    assert panel.summary.text().startswith("4 points · 1 rows without both values")
    assert data.findChild(type(data.tool_panels.docks[0])).windowTitle() == "pIC50 vs MW"


def _darken(widget) -> None:
    from PySide6.QtGui import QColor, QPalette

    dark = QPalette(widget.palette())
    for role in (QPalette.ColorRole.Base, QPalette.ColorRole.Window):
        dark.setColor(role, QColor(30, 30, 30))
    dark.setColor(QPalette.ColorRole.Text, QColor(230, 230, 230))
    widget.setPalette(dark)


@pytest.mark.parametrize("suffix", [".png", ".svg"])
def test_a_plot_is_dark_in_a_dark_theme_and_saved_on_white(data, qtbot, tmp_path, suffix) -> None:
    from PySide6.QtGui import QImage

    panel = data.open_tool("scatter")
    panel.set_spec(color="pIC50")
    assert panel.plot_widget.backgroundBrush().color().lightness() == 255
    _darken(panel)
    qtbot.waitUntil(lambda: panel.plot_widget.backgroundBrush().color().lightness() < 60)
    axis = panel.plot.getAxis("left")
    assert axis.pen().color().lightness() > 180
    panel.view_box.setRange(xRange=(0, 1000), yRange=(0, 20), padding=0)  # zoomed by the user
    before = panel.view_box.viewRange()
    path = tmp_path / f"plot{suffix}"
    panel.export(path)
    image = QImage(str(path))
    assert image.pixelColor(2, 2).lightness() == 255 or image.pixelColor(2, 2).alpha() == 0
    if suffix == ".svg":
        assert "#d6d9dd" not in path.read_text(encoding="utf-8")  # the dark theme's ink
    assert panel.plot_widget.backgroundBrush().color().lightness() < 60  # dark again on screen
    assert axis.pen().color().lightness() > 180
    assert panel.view_box.viewRange() == before


def test_box_lasso_and_modifiers_select_rows(data) -> None:
    panel = data.open_tool("scatter")
    selection = data.workspace.selection
    panel.view_box.boxSelected.emit(150, 0, 350, 10, NONE)
    assert ids(data, selection.oids) == ["B", "C"]
    panel.view_box.boxSelected.emit(350, 0, 450, 10, SHIFT)
    assert ids(data, selection.oids) == ["B", "C", "D"]
    panel.view_box.boxSelected.emit(250, 0, 450, 10, CTRL)  # toggles C and D
    assert ids(data, selection.oids) == ["B"]
    square = np.array([[50, 4], [250, 4], [250, 6.5], [50, 6.5]])
    panel.view_box.lassoSelected.emit(square, NONE)
    assert ids(data, selection.oids) == ["A", "B"]


def test_selection_elsewhere_highlights_points(data) -> None:
    panel = data.open_tool("scatter")
    table = data.workspace.table
    data.workspace.selection.set(table.oids[[0, 3]].tolist(), "table")
    overlay = panel.renderer._overlay
    assert sorted(overlay.data["x"].tolist()) == [100, 400]
    assert panel.renderer._layers[0].opacity() < 1


def test_click_selects_nearest_point_and_empty_click_clears(data) -> None:
    panel = data.open_tool("scatter")
    selection = data.workspace.selection
    oids = panel.renderer.hit_point(300, 7, 1.0, 0.01)
    assert ids(data, oids) == ["C"]
    panel._select(oids, NONE)
    assert ids(data, selection.oids) == ["C"]
    panel._select(panel.renderer.hit_point(1000, 100, 1.0, 0.01), NONE)
    assert not selection.oids


def test_plot_follows_filters_and_edits(data, qtbot) -> None:
    from chemsuite.apps.table.model.table.filters import RangeFilter

    panel = data.open_tool("scatter")
    table = data.workspace.table
    table.set_filter("t", RangeFilter("pIC50", 6, 8))
    qtbot.waitUntil(lambda: len(panel.renderer.oids) == 3)
    table.set_cells("MW", [int(table.oids[4])], ["500"])
    table.set_filter("t", None)
    qtbot.waitUntil(lambda: len(panel.renderer.oids) == 5)


def test_color_by_category_and_number(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(color="Series")
    names = [layer.name() for layer in panel.renderer._layers]
    assert names == ["x (2)", "y (1)", "z (1)"]  # E has no MW, so x counts 2 plotted points
    panel.set_spec(color="pIC50", size="pIC50", fit=True)
    assert len(panel.renderer._layers) == 4  # four distinct color steps
    assert "R² = 1.000" in panel.summary.text()


def test_the_legend_names_its_columns_and_draws_a_spectrum(data) -> None:
    from chemsuite.apps.table.plots.legend import Categories, ColorScale, SizeScale

    panel = data.open_tool("scatter")
    assert panel.renderer._legend is None  # nothing to explain
    panel.set_spec(color="Series")
    legend = panel.renderer._legend
    (cats,) = legend.sections
    assert isinstance(cats, Categories) and cats.title == "Series"
    assert [label for _rgb, label in cats.items] == ["x (2)", "y (1)", "z (1)"]
    panel.set_spec(color="pIC50", size="MW", color_range=[None, 7])
    color, size = panel.renderer._legend.sections
    assert isinstance(color, ColorScale) and color.title == "pIC50"
    assert (color.lo, color.hi, color.blank) == (5.0, 7.0, False)
    assert len(color.colors) == 24  # the whole spectrum, not three steps
    assert isinstance(size, SizeScale) and size.title == "MW"
    assert size.items == ((100.0, 4.0), (250.0, 11.0), (400.0, 18.0))
    assert panel.renderer._legend.parentItem() is panel.plot.getViewBox()
    panel.set_spec(color=None, size="MW")  # a size legend on its own
    assert [type(s) for s in panel.renderer._legend.sections] == [SizeScale]
    old = panel.renderer._legend
    panel.set_spec(size=None)
    assert panel.renderer._legend is None and old.scene() is None


def test_the_legend_can_be_hidden(data) -> None:
    panel = data.open_tool("scatter")
    form = panel.controls.form
    assert not form.isRowVisible(panel.controls.legend)  # nothing to explain
    panel.set_spec(color="Series", size="MW")
    assert form.isRowVisible(panel.controls.legend) and panel.renderer._legend is not None
    old = panel.renderer._legend
    panel.controls.legend.setChecked(False)  # redraws, as any setting does
    assert panel.renderer._legend is None and old.scene() is None
    assert panel.state()["legend"] is False
    panel.set_spec(legend=True)
    assert panel.renderer._legend is not None
    panel.set_spec(kind="line")
    assert form.isRowVisible(panel.controls.legend) and panel.renderer._legend is not None
    panel.set_spec(color=None)
    assert not form.isRowVisible(panel.controls.legend) and panel.renderer._legend is None


def test_size_scale_ends() -> None:
    import numpy as np

    from chemsuite.apps.table.plots.legend import size_scale

    assert size_scale("v", np.array([np.nan]), 4, 18) is None
    assert size_scale("v", np.array([3.0, 3.0]), 4, 18).items == ((3.0, 4.0),)
    assert size_scale("v", np.array([0.0, 10.0]), 2, 6, 5, None).items == (
        (5.0, 2.0),
        (7.5, 4.0),
        (10.0, 6.0),
    )


def test_a_title_in_the_plot_is_saved_and_exported(data, tmp_path) -> None:
    panel = data.open_tool("scatter")
    assert not panel.plot.titleLabel.isVisible()
    panel.controls.plot_title.setText("  Potency  ")
    panel.controls.plot_title.editingFinished.emit()
    assert panel.spec().plot_title == "Potency"
    assert panel.plot.titleLabel.text == "Potency" and panel.plot.titleLabel.isVisible()
    titled = tmp_path / "titled.png"
    panel.export(titled)
    panel.set_spec(plot_title="")
    plain = tmp_path / "plain.png"
    panel.export(plain)
    assert titled.read_bytes() != plain.read_bytes()
    panel.set_spec(plot_title="Potency")
    again = data.open_tool("scatter")
    again.set_state(panel.state())
    assert again.controls.plot_title.text() == "Potency"
    assert again.plot.titleLabel.text == "Potency"
    again.set_spec(plot_title="")
    assert not again.plot.titleLabel.isVisible()


def test_axis_titles_replace_the_column_names(data) -> None:
    panel = data.open_tool("scatter")
    form, controls = panel.options.form, panel.controls
    assert form.isRowVisible(controls.x_label) and not form.isRowVisible(controls.z_label)
    controls.x_label.setText("Mass")
    controls.x_label.editingFinished.emit()
    assert panel.plot.getAxis("bottom").labelText == "Mass"
    assert panel.plot.getAxis("left").labelText == "pIC50"
    panel.set_spec(x_label="", y_label="Potency")
    assert panel.plot.getAxis("bottom").labelText == "MW"
    assert panel.plot.getAxis("left").labelText == "Potency"
    assert panel.state()["y_label"] == "Potency"
    panel.set_spec(kind="radar")
    assert not form.isRowVisible(controls.x_label)
    panel.set_spec(kind="scatter3d", z="MW", z_label="Height")
    assert form.isRowVisible(controls.z_label)
    assert "Height" in [text for _pos, text in panel.view3d.overlay.labels]


def test_color_maps_ranges_and_point_sizes(data) -> None:
    from chemsuite.apps.table.plotdata.style import scale_colors

    panel = data.open_tool("scatter")
    form, controls = panel.options.form, panel.controls
    panel.set_spec(color="Series")
    assert not form.isRowVisible(controls.colors) and not form.isRowVisible(controls.size_range)
    panel.set_spec(
        color="pIC50",
        cmap="turbo",
        reverse=True,
        color_range=[6, 8],
        size="pIC50",
        size_range=[None, 7],
        point_sizes=[2, 30],
    )
    assert form.isRowVisible(controls.colors) and form.isRowVisible(controls.color_range)
    assert form.isRowVisible(controls.size_range) and form.isRowVisible(controls.point_sizes)
    spec = panel.spec()
    assert (spec.cmap, spec.reverse, spec.color_range) == ("turbo", True, (6.0, 8.0))
    assert spec.size_range == (None, 7.0) and spec.point_sizes == (2.0, 30.0)
    # A (pIC50 5) lies below the range: with B (6) it takes the first color of reversed Turbo
    first = scale_colors(24, "turbo", reverse=True)[0]
    layer = next(layer for layer in panel.renderer._layers if len(layer.data) == 2)
    assert layer.opts["brush"].color().getRgb()[:3] == first
    assert sorted(panel.renderer.sizes) == [2.0, 16.0, 30.0, 30.0]
    assert controls.labels[controls.color_range].isVisibleTo(panel.options)

    again = data.open_tool("scatter")
    again.set_state(panel.state())
    assert again.spec() == panel.spec()
    again.set_state({"kind": "scatter"})  # an older document: what it lacks stays
    assert again.spec().cmap == "turbo"


def test_typed_ranges_that_are_not_numbers_go_back_to_auto(data, qtbot) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(color="pIC50")
    edit = panel.controls.color_range
    with qtbot.waitSignal(panel.controls.changed):
        edit.low.setText("6")
        edit.low.editingFinished.emit()
    assert panel.spec().color_range == (6.0, None)
    edit.high.setText("lots")
    edit.high.editingFinished.emit()
    assert edit.high.text() == "" and panel.spec().color_range == (6.0, None)


def test_density_and_landscape_take_a_color_map(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(kind="density", cmap="greys")
    assert panel.options.form.isRowVisible(panel.controls.colors)
    assert not panel.options.form.isRowVisible(panel.controls.color_range)


def test_histogram_numbers_and_text(data) -> None:
    panel = data.open_tool("histogram")
    panel.set_spec(x="pIC50", bins=5)
    assert panel.renderer.counts.tolist() == [1, 1, 1, 1, 1]
    rows = panel.renderer.hit_box(4.9, 0, 6.1, 1)
    assert ids(data, rows) == ["A", "B"]
    panel.set_spec(x="Series")
    assert panel.renderer.labels == ["x", "y", "z"]
    hover = panel.renderer.hover(data.workspace.table, 0, 1, 1, 1)
    assert hover.title == "x" and hover.lines == ("3 rows",)
    assert ids(data, panel.renderer.hit_point(0, 1, 1, 1)) == ["A", "C", "E"]


def test_hover_card_shows_values(data) -> None:
    panel = data.open_tool("scatter")
    hover = panel.renderer.hover(data.workspace.table, 200, 6, 1.0, 0.01)
    assert hover.lines == ("MW: 200", "pIC50: 6")
    panel.show_hover(hover)
    assert panel.card.text.text().splitlines()[0] == "B"
    assert not panel.card.image.isVisible()  # no structure column


def test_removed_column_and_closing(data, qtbot) -> None:
    panel = data.open_tool("scatter")
    table = data.workspace.table
    table.remove_column("MW")
    panel.rebuild()
    assert panel.spec().x == "pIC50"  # the next number column
    data.tool_panels.docks[0].close()
    qtbot.waitUntil(lambda: not data.tool_panels.docks)
    table.set_cells("pIC50", [int(table.oids[0])], ["1"])  # a closed panel no longer listens


def test_export_png(data, tmp_path) -> None:
    panel = data.open_tool("scatter")
    target = tmp_path / "plot.png"
    panel.export(target)
    assert target.stat().st_size > 1000


def test_export_svg_with_title_legend_and_axis_titles(data, tmp_path) -> None:
    import xml.dom.minidom

    panel = data.open_tool("scatter")
    panel.set_spec(color="Series", size="MW", plot_title="Potency", x_label="Mass")
    target = tmp_path / "plot.svg"
    panel.export(target)
    text = target.read_text(encoding="utf-8")
    xml.dom.minidom.parseString(text)  # well formed
    for words in ("Potency", "Mass", "Series", "x (2)"):
        assert words in text
    points = text[text.index('id="ScatterItem') :]
    assert points.count("<path") >= 4  # the points are drawn, not culled as out of view


def test_svg_paths_keep_their_closes() -> None:
    import xml.dom.minidom

    from chemsuite.apps.table.plots.export import _with_closes, _without_closes

    doc = xml.dom.minidom.parseString('<g><path d="M0,0 L2,0 L2,2 Z M5,5 L6,6 Z "/></g>')
    path = doc.getElementsByTagName("path")[0]
    taken = _without_closes(doc.documentElement)
    assert path.getAttribute("d") == "M0,0 L2,0 L2,2 M5,5 L6,6"
    path.setAttribute("d", "M1,1 L3,1 L3,3 M6,6 L7,7 ")  # as the exporter moves them
    _with_closes(taken)
    assert path.getAttribute("d") == "M1,1 L3,1 L3,3 Z M6,6 L7,7 Z"


def test_plot_menu(data) -> None:
    menus = {a.text(): a.menu() for a in data.menuBar().actions()}
    assert "Scatter" in [a.text() for a in menus["&Plot"].actions()]  # a menu of its own
    assert data.tool_action("scatter").isEnabled()


def test_hover_card_draws_the_structure(window, qtbot) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {"SMILES": ["CCO", "c1ccccc1"], "MW": ["46", "78"], "LogP": ["0", "2"]}, undoable=False
    )
    table.convert_column("SMILES", "structure")
    window._install(Workspace(table))
    window.show()
    qtbot.waitExposed(window)
    panel = window.open_tool("scatter")
    hover = panel.renderer.hover(table, 78, 2, 1.0, 0.01)
    panel.show_hover(hover)
    assert panel.card.image.isVisible()
    assert not panel.card.image.pixmap().isNull()
    panel.card.hide()


def test_box_plot_groups_and_selection(data) -> None:
    panel = data.open_tool("box")
    panel.set_spec(x="Series", y="pIC50")
    renderer = panel.renderer
    assert renderer.labels == ["x", "y", "z"]
    assert [b.n for b in renderer.stats] == [3, 1, 1]
    assert renderer.stats[0].median == 7.0
    assert panel.title() == "pIC50 by Series"
    assert panel.controls.labels[panel.x].text() == "Group by:"
    # A box drawn around group "x" selects its three rows.
    panel.view_box.boxSelected.emit(-0.5, 0, 0.5, 10, NONE)
    assert ids(data, data.workspace.selection.oids) == ["A", "C", "E"]
    hover = renderer.hover(data.workspace.table, 0.3, 7.0, 0.001, 0.001)
    assert hover is not None and hover.title == "x" and "median 7" in hover.lines[0]


def test_box_plot_without_groups(data) -> None:
    panel = data.open_tool("box")
    panel.set_spec(x=None, y="MW")
    assert panel.renderer.labels == ["MW"]
    assert "4 values in 1 group · 1 blank" in panel.summary.text()


def test_plots_are_saved_and_reopened_with_the_document(data, qtbot, tmp_path) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.plotdata.axis_range import AxisLook
    from chemsuite.apps.table.plots.cards import CardOptions

    first = data.open_tool("scatter")
    first.set_spec(x="MW", y="pIC50", color="Series", fit=True)
    cards = CardOptions(when="both", values=False, columns=("ID",), size="large")
    first.set_card_options(cards)
    data.open_tool("histogram").set_spec(x="Series")
    target = tmp_path / "plots.csd"
    assert data._save_to(target)
    data._install(Workspace(Table()))
    assert not data.panels
    data.open_path(target)
    qtbot.waitUntil(lambda: len(data.panels) == 2, timeout=10_000)
    scatter, histogram = data.panels
    assert scatter.state() == {
        "kind": "scatter",
        "plot_title": "",
        "x_label": "",
        "y_label": "",
        "z_label": "",
        "x": "MW",
        "y": "pIC50",
        "log_x": False,
        "log_y": False,
        "axes": dict.fromkeys(("x", "y", "right"), AxisLook().state()),
        "references": [],
        "color": "Series",
        "size": None,
        "hole": 0,
        "density_style": "cells",
        "bins": None,
        "fit": True,
        "fit_model": "polynomial",
        "fit_degree": 1,
        "fit_band": False,
        "curve": None,
        "aggregate": "mean",
        "errors": False,
        "stack": "grouped",
        "ranking": "roc",
        "actives": None,
        "active_value": "",
        "active_test": "at_least",
        "active_cutoff": 0.0,
        "best_scores": "high",
        "view": "cumulative",
        "reference": "normal",
        "order": "high",
        "baseline": 0.0,
        "columns": ["MW", "pIC50"],
        "z": None,
        "drop": False,
        "cmap": "viridis",
        "reverse": False,
        "color_range": [None, None],
        "size_range": [None, None],
        "point_sizes": [4, 18],
        "background": None,
        "legend": True,
        "structure": None,
        "summary": "mean",
        "layout": "tsne",
        "min_compounds": 2,
        "core_percent": 67,
        "labels": True,
        "neighbours": 10,
        "fingerprint": "ecfp4",
        "edges": "similarity",
        "threshold": 0.65,
        "edge_color": "plain",
        "singletons": True,
        "network_neighbors": 3,
        "network_fingerprint": "morgan2",
        "edge_groups": None,
        "gtm_map": None,
        "gtm_value": None,
        "heat_cluster": "none",
        "heat_scaling": "none",
        "heat_linkage": "average",
        "row_labels": "ID",
        "agreement": "predicted",
        "bands": True,
        "box_shape": "box",
        "box_points": "strip",
        "correlation": "pearson",
        "brushes": [],
        "more_y": [],
        "right_y": [],
        "right_label": "",
        "shape": None,
        "label_column": None,
        "labels_selected": False,
        "error_bars": None,
        "error_column": None,
        "replicates": None,
        "split": None,
        "split_panes": 12,
        "free_y": False,
        "camera": None,
        "title": None,
        "cards": cards.state(),
    }
    assert histogram.spec().x == "Series" and histogram.spec().kind == "histogram"


def test_damaged_saved_panels_are_skipped(data) -> None:
    data.restore_panels([{"tool": "nope"}, "junk", {"tool": "scatter", "state": {"kind": 3}}])
    assert len(data.panels) == 1  # the scatter entry, with its bad kind ignored
    assert data.panels[0].spec().kind == "scatter"


def test_histogram_curve_and_series_fits(data) -> None:
    panel = data.open_tool("histogram")
    panel.set_spec(x="pIC50", curve="normal")
    assert not panel.curve.isHidden() and panel.controls.fit_row.isHidden()
    assert "Normal fit: μ = 7, σ = 1.581" in panel.summary.text()
    assert panel.renderer._curve is not None
    panel.set_spec(curve="lognormal")
    assert "Log-normal fit" in panel.summary.text()
    assert panel.state()["curve"] == "lognormal"
    panel.set_spec(x="Series")  # a bar chart: no curve
    assert panel.renderer._curve is None
    scatter = data.open_tool("scatter")
    scatter.set_spec(x="MW", y="pIC50", fit=True)
    assert len(scatter.renderer._fit_lines) == 1 and "R² = 1.000" in scatter.summary.text()
    table = data.workspace.table
    table.add_rows(
        {"MW": ["150", "250", "350"], "pIC50": ["9", "8", "7"], "Series": ["y", "y", "y"]}
    )
    scatter.set_spec(color="Series")
    # x has two plotted points (no fit); y has four, so it gets its own line.
    assert len(scatter.renderer._fit_lines) == 1
    assert "y: R² =" in scatter.summary.text()


def test_scatter_fits_a_chosen_curve_model(data) -> None:
    import numpy as np

    from chemsuite.apps.table.statistics.columns import fit_curve

    scatter = data.open_tool("scatter")
    controls = scatter.controls
    assert not controls.fit_model.isEnabled(), "the model waits for Fit"
    scatter.set_spec(x="MW", y="pIC50", fit=True, fit_model="power")
    assert controls.fit_model.isEnabled() and not controls.fit_degree.isEnabled()
    (curve,) = scatter.renderer._fit_lines
    xs, ys = curve.getData()
    assert len(xs) == 200 and xs[0] == 100 and xs[-1] == 400
    expected = fit_curve(np.array([100.0, 200, 300, 400]), np.array([5.0, 6, 7, 8]), "power")
    assert ys == pytest.approx(expected.predict(xs))
    assert "R² = " in scatter.summary.text() and "x^" in scatter.summary.text()
    scatter.set_spec(fit_model="polynomial", fit_degree=2)
    assert controls.fit_degree.isEnabled()
    assert scatter.state()["fit_degree"] == 2
    # A document saved before the models came keeps its straight line.
    old = data.open_tool("scatter")
    old.set_state({"kind": "scatter", "x": "MW", "y": "pIC50", "fit": True})
    assert old.spec().fit_model == "polynomial" and old.spec().fit_degree == 1
    assert "r = 1.000" in old.summary.text()


def test_a_plot_can_draw_rows_of_its_own(data) -> None:
    from chemsuite.apps.table.plots.panel import PlotPanel

    table = data.workspace.table
    chosen = table.oids[:2]
    plot = PlotPanel(table, data.workspace.selection, rows=lambda: chosen)
    plot.set_spec(kind="scatter", x="MW", y="pIC50")
    assert sorted(plot.renderer.oids.tolist()) == sorted(chosen.tolist())
    assert plot.summary.text().startswith("2 points")
    plot.close_panel()
    # deleted here, as its dock would delete it: a panel left for the end of the run is
    # deleted after its wrapper is half collected, and that crashes the worker
    destroy_now(plot)


def test_options_open_from_the_dock_settings_button(data, qtbot) -> None:
    from PySide6.QtCore import Qt

    data.show()
    panel = data.open_tool("scatter")
    dock = data.tool_panels.docks[-1]
    # Beside the table, not under it.
    assert data.dockWidgetArea(dock) == Qt.DockWidgetArea.RightDockWidgetArea
    bar = dock.title_bar
    assert bar.title.text() == "pIC50 vs MW"
    assert panel.kind.window() is panel.options  # the options are not in the panel itself
    assert not panel.options.isVisible()
    bar.settings.click()
    qtbot.waitUntil(panel.options.isVisible)
    assert not panel.summary.isVisibleTo(panel.options)  # no explanatory text in the options
    panel.options.hide()
    # Histogram options replace the scatter ones.
    panel.set_spec(kind="histogram")
    assert not panel.options.form.isRowVisible(panel.color)
    assert panel.options.form.isRowVisible(panel.bins)
    bar.float_button.click()
    assert dock.isFloating()
    bar.float_button.click()
    assert not dock.isFloating()
    # A second plot joins the first as a tab.
    data.open_tool("histogram")
    assert data.tabifiedDockWidgets(dock) == [data.tool_panels.docks[-1]]
    bar.close_button.click()
    qtbot.waitUntil(lambda: panel not in data.panels)


def test_panels_without_options_have_no_settings_button(data) -> None:
    from PySide6.QtWidgets import QLabel

    dock = data.add_panel(QLabel("plain"), "Plain")
    assert not dock.title_bar.settings.isVisibleTo(dock.title_bar)


def test_rename_a_plot_from_its_header(data, qtbot, tmp_path) -> None:
    from PySide6.QtCore import Qt

    data.show()
    panel = data.open_tool("scatter")
    dock = data.tool_panels.docks[-1]
    title = dock.title_bar.title
    assert panel.toolbar.parent() is not None and dock.isAncestorOf(panel.toolbar)  # in header
    assert title.isReadOnly()
    title.start_editing()
    assert title.editing
    qtbot.keyClicks(title, "Potency map")
    qtbot.keyClick(title, Qt.Key.Key_Return)
    assert not title.editing
    assert panel.title() == "Potency map" and dock.windowTitle() == "Potency map"
    panel.set_spec(x="pIC50", y="MW")  # a named plot keeps its name
    assert title.text() == "Potency map"
    # Escape puts the old title back.
    title.start_editing()
    qtbot.keyClicks(title, "Oops")
    qtbot.keyClick(title, Qt.Key.Key_Escape)
    assert title.text() == "Potency map" and panel.title() == "Potency map"
    # Saved with the document.
    assert panel.state()["title"] == "Potency map"
    target = tmp_path / "named.csd"
    assert data._save_to(target)
    # An empty title goes back to the automatic one.
    title.start_editing()
    title.clear()
    qtbot.keyClick(title, Qt.Key.Key_Return)
    assert panel.title() == "MW vs pIC50" and panel.custom_title is None


def test_hover_card_options(data) -> None:
    from chemsuite.apps.table.plots.cards import CardOptions

    panel = data.open_tool("scatter")
    hover = panel.renderer.hover(data.workspace.table, 200, 6, 1.0, 0.01)
    panel.set_card_options(CardOptions(label=False, columns=("Series",)))
    panel.show_hover(hover)
    assert panel.card.text.text().splitlines() == ["MW: 200", "pIC50: 6", "Series: y"]
    panel.set_card_options(CardOptions(values=False))
    panel.show_hover(hover)
    assert panel.card.text.text() == "B"
    panel.card.hide()
    panel.card_controls.card_when.setCurrentIndex(panel.card_controls.card_when.findData("off"))
    assert panel.card_options.when == "off" and not panel.card_options.hovering
    state = panel.state()["cards"]
    assert state["when"] == "off" and CardOptions.from_state(state) == panel.card_options
    assert CardOptions.from_state({"when": "nonsense", "size": 3}) == CardOptions()


def test_selected_points_keep_their_cards(data, qtbot) -> None:
    data.show()
    qtbot.waitExposed(data)
    panel = data.open_tool("scatter")
    table = data.workspace.table
    first, second = (int(o) for o in table.oids[:2])
    data.workspace.selection.set([first, second], "test")
    assert not panel.pinned.cards  # "On Hover" does not pin
    panel.card_controls.card_when.setCurrentIndex(panel.card_controls.card_when.findData("both"))
    assert set(panel.pinned.cards) == {first, second}
    card = panel.pinned.cards[first][0]
    assert card.text.text().splitlines()[0] == "A"
    qtbot.waitUntil(card.isVisible)
    before = card.pos()
    panel.plot.setXRange(0, 1000, padding=0)  # zooming out moves the card with its point
    qtbot.waitUntil(lambda: card.pos() != before)
    data.workspace.selection.set([first], "test")
    assert set(panel.pinned.cards) == {first}
    data.workspace.selection.set([], "test")
    assert not panel.pinned.cards


def test_export_draws_the_cards_on_the_plot(data, qtbot, tmp_path) -> None:
    from PySide6.QtCore import QPoint
    from PySide6.QtGui import QImage, QPainter

    data.show()
    qtbot.waitExposed(data)
    panel = data.open_tool("scatter")
    first = int(data.workspace.table.oids[0])
    data.workspace.selection.set([first], "test")
    panel.card_controls.card_when.setCurrentIndex(panel.card_controls.card_when.findData("both"))
    card = panel.pinned.cards[first][0]
    qtbot.waitUntil(card.isVisible)
    qtbot.wait(100)  # the plot settles its layout, and the card with it
    at = card.pos()
    assert panel.shown_cards() == [(card, at)]
    panel.export(tmp_path / "cards.png")
    exported = QImage(str(tmp_path / "cards.png"))
    # the card is in the picture where it sat over the plot on screen
    source = panel.plot.sceneBoundingRect()
    scale = exported.width() / source.width()
    corner = (panel.plot_widget.mapToScene(at) - source.topLeft()) * scale
    size = card.size() * scale
    alone = QImage(size, exported.format())  # the card drawn by itself, the same way
    alone.fill(Qt.GlobalColor.white)
    painter = QPainter(alone)
    painter.scale(scale, scale)
    card.render(painter, QPoint())
    painter.end()

    def ink(image):  # the dark pixels: the card's text and border
        bits = np.frombuffer(image.constBits(), np.uint8).reshape(image.height(), -1)
        rgb = bits[:, : image.width() * 4].reshape(image.height(), image.width(), 4)[..., :3]
        return rgb.astype(int).sum(axis=2) < 300

    def match(dx: int, dy: int) -> float:
        x, y = round(corner.x()) + dx, round(corner.y()) + dy
        drawn = ink(exported.copy(x, y, size.width(), size.height()))
        return (drawn & ink(alone)).sum() / ink(alone).sum()

    assert match(0, 0) > 0.9 and max(match(-3, 0), match(0, 3)) < 0.6
    data.workspace.selection.set([], "test")
    assert panel.shown_cards() == []


def test_svg_export_embeds_the_cards(window) -> None:
    from PySide6.QtCore import QPoint, QRectF
    from PySide6.QtWidgets import QGraphicsView, QLabel

    from chemsuite.apps.table.plots.export import _with_pictures

    view, card = QGraphicsView(), QLabel("C1")
    card.resize(40, 20)
    svg = '<svg viewBox ="0 0 200 100">\n</svg>\n'
    source = QRectF(view.mapToScene(QPoint(0, 0)), view.size())
    out = _with_pictures(svg, view, source, 2.0, [(card, QPoint(10, 5))])
    assert out.count("<image ") == 1 and out.rstrip().endswith("</svg>")
    assert 'x="20.00" y="10.00" width="80.00" height="40.00"' in out
    assert _with_pictures(svg, view, QRectF(0, 0, 1, 1), 1.0, []) == svg


def test_pinned_cards_never_overlap() -> None:
    from PySide6.QtCore import QPoint, QRect, QSize

    from chemsuite.apps.table.plots.cards import _free_spot

    bounds, size, taken = QRect(0, 0, 800, 600), QSize(150, 120), []
    for x in (300, 310, 320, 330, 340):  # five points almost on top of each other
        rect = _free_spot(QPoint(x, 300), size, bounds, taken)
        assert bounds.contains(rect) and not any(rect.intersects(t) for t in taken)
        taken.append(rect)


def test_pinned_cards_keep_clear_of_the_other_points() -> None:
    from PySide6.QtCore import QPoint, QRect, QSize

    from chemsuite.apps.table.plots.cards import POINT_CLEARANCE, _free_spot

    bounds, size, taken = QRect(0, 0, 800, 600), QSize(110, 80), []
    points = [QPoint(400 + dx, 300 + dy) for dx in (-30, 0, 30) for dy in (-30, 0, 30)]
    for point in points:  # a tight cluster of nine selected points
        others = [p for p in points if p != point]
        rect = _free_spot(point, size, bounds, taken, others)
        assert bounds.contains(rect) and not any(rect.intersects(t) for t in taken)
        c = POINT_CLEARANCE
        assert not any(rect.intersects(QRect(p.x() - c, p.y() - c, 2 * c, 2 * c)) for p in points)
        taken.append(rect)


def test_card_drawings_fit_the_molecule() -> None:
    from rdkit import Chem

    from chemsuite.apps.table.plots.cards import SIZES
    from chemsuite.chem.depict import fitted_size

    largest = SIZES["medium"][1]
    small = fitted_size(Chem.MolFromSmiles("CCO"), largest.width(), largest.height())
    assert small[0] < 0.6 * largest.width() and small[1] < 0.6 * largest.height()
    big = Chem.MolFromSmiles("CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O")
    assert fitted_size(big, largest.width(), largest.height()) == (
        largest.width(),
        largest.height(),
    )


def test_many_pinned_cards_get_smaller_drawings() -> None:
    from PySide6.QtCore import QSize

    from chemsuite.apps.table.plots.cards import SIZES, TINY, pinned_size

    large, plot = SIZES["large"][1], QSize(900, 700)
    assert pinned_size(large, 2, plot) == large
    shrunk = pinned_size(large, 8, plot)
    assert shrunk is not None and shrunk.width() < large.width()
    assert pinned_size(large, 12, QSize(300, 300)) is None  # text only
    assert pinned_size(SIZES["small"][1], 12, QSize(700, 500)) in (SIZES["small"][1], TINY)


def test_bar_chart_sums_up_groups(data) -> None:
    panel = data.open_tool("bar")
    panel.set_spec(x="Series", y="pIC50", aggregate="mean", errors=True)
    renderer = panel.renderer
    assert renderer.labels == ["x", "y", "z"]
    assert renderer.counts.tolist() == [7.0, 6.0, 8.0]  # x: mean of 5, 7, 9
    assert renderer.spread[0] == pytest.approx(2.0) and renderer._errors is not None
    assert panel.title() == "Mean pIC50 by Series"
    assert ids(data, renderer.hit_point(0, 3, 1, 1)) == ["A", "C", "E"]
    hover = renderer.hover(data.workspace.table, 0, 3, 1, 1)
    assert hover.title == "x" and hover.lines[0] == "Mean: 7 ± 2 (SD)"
    panel.set_spec(y=None)  # (none): a row count
    assert renderer.counts.tolist() == [3.0, 1.0, 1.0] and panel.title() == "Rows by Series"
    data.workspace.selection.set([int(data.workspace.table.oids[1])], "test")
    assert renderer._overlay is not None


def test_line_plot_joins_points_in_x_order(data) -> None:
    panel = data.open_tool("line")
    panel.set_spec(x="MW", y="pIC50", color="Series")
    lines = panel.renderer._lines
    assert len(lines) == 1  # only series x has two or more points
    xs, ys = lines[0].getData()
    assert xs.tolist() == [100.0, 300.0] and ys.tolist() == [5.0, 7.0]
    assert ids(data, panel.renderer.hit_box(0, 0, 250, 10)) == ["A", "B"]


def test_density_selects_the_rows_beneath(data) -> None:
    panel = data.open_tool("density")
    panel.set_spec(x="MW", y="pIC50", bins=2)
    renderer = panel.renderer
    assert renderer.grid.counts.sum() == 4  # E has no MW
    assert ids(data, renderer.hit_point(120, 5.2, 1, 1)) == ["A", "B"]
    assert renderer.hover(data.workspace.table, 120, 5.2, 1, 1).title == "2 rows"
    assert ids(data, renderer.hit_box(250, 0, 450, 10)) == ["C", "D"]
    assert panel.title() == "Density: pIC50 vs MW"


def test_radar_draws_selected_rows(data) -> None:
    table = data.workspace.table
    table.add_column("LogP", ["1", "2", "3", "4", "5"])
    panel = data.open_tool("radar")
    panel.set_spec(columns=["MW", "pIC50"])
    assert "at least three" in panel.summary.text()
    panel.set_spec(columns=["MW", "pIC50", "LogP"])
    renderer = panel.renderer
    assert renderer.columns == ["MW", "pIC50", "LogP"]
    first = int(table.oids[3])
    data.workspace.selection.set([first], "test")
    assert set(renderer._voids.tolist()) == {-1, first}
    # D is the highest on every axis: its first corner is at the top of the first spoke
    corner = (renderer._voids == first) & (renderer._vaxis == 0)
    assert renderer._vy[corner][0] == pytest.approx(1.0)
    assert renderer.hit_point(0, 1, 0.01, 0.01).tolist() == [first]
    assert panel.state()["columns"] == ["MW", "pIC50", "LogP"]
    panel.set_spec(kind="scatter")  # leaving the radar brings the axes back
    assert panel.plot.getAxis("left").isVisible()


@pytest.fixture
def cube(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": ["A", "B", "C", "D"],
            "MW": ["100", "200", "300", ""],
            "LogP": ["1", "2", "3", "4"],
            "pIC50": ["5", "6", "7", "8"],
            "Series": ["x", "y", "x", "y"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    window.resize(900, 600)
    window.show()
    return window


def test_3d_scatter_selects_what_you_see(cube, qtbot) -> None:
    from PySide6.QtCore import QPoint, QRect

    panel = cube.open_tool("scatter3d")
    spec = panel.spec()
    assert (spec.kind, spec.x, spec.y, spec.z) == ("scatter3d", "MW", "LogP", "pIC50")
    assert spec.color is None
    assert panel.title() == "3D: MW, LogP, pIC50"
    assert "1 rows without" in panel.summary.text()
    scene = panel.scene3d
    assert panel.stack.currentWidget() is panel.view3d
    assert scene.pos.min() == -1 and scene.pos.max() == 1  # each axis fills the cube
    qtbot.waitUntil(lambda: panel.view3d.width() > 50)
    xy, front = scene.screen_points()
    assert front.all() and len(xy) == 3
    first = QPoint(round(xy[0, 0]), round(xy[0, 1]))
    assert scene.hit_index(first) == 0
    panel.view3d.clicked.emit(first, NONE)
    assert ids(cube, cube.workspace.selection.oids) == ["A"]
    everything = QRect(0, 0, panel.view3d.width(), panel.view3d.height())
    panel.view3d.boxed.emit(everything, NONE)
    assert ids(cube, cube.workspace.selection.oids) == ["A", "B", "C"]
    around_first = xy[0] + np.array([[-5, -5], [5, -5], [5, 5], [-5, 5]])
    panel.view3d.lassoed.emit(around_first, NONE)
    assert ids(cube, cube.workspace.selection.oids) == ["A"]
    card = panel.card_content(int(cube.workspace.table.oids[1]))
    assert card.title == "B" and card.lines == ["MW: 200", "LogP: 2", "pIC50: 6"]


def test_3d_scatter_is_saved_with_its_camera(cube) -> None:
    panel = cube.open_tool("scatter3d")
    panel.set_spec(color="Series", size="pIC50", drop=True)
    scene = panel.scene3d
    assert scene.colors.shape == (3, 4)
    assert not np.allclose(scene.colors[0], scene.colors[1])  # x and y differ
    assert len(set(np.round(scene.sizes, 3))) == 3  # sized by pIC50
    panel.set_camera({"distance": 6.0, "azimuth": 30.0, "elevation": 10.0})
    state = panel.state()
    assert state["color"] == "Series" and state["camera"]["azimuth"] == 30.0 and state["drop"]
    cube.restore_panels([{"tool": "scatter", "state": state}])
    reopened = cube.panels[-1]
    assert reopened.state() == state
    reopened.set_state({"x": "gone", "camera": "junk"})  # damaged values are skipped
    assert reopened.spec().x == "MW"
    # a document saved while 3D Scatter was a panel of its own
    cube.restore_panels([{"tool": "scatter3d", "state": {"x": "LogP", "y": "MW", "z": "pIC50"}}])
    old = cube.panels[-1]
    assert old.spec().kind == "scatter3d" and old.spec().x == "LogP"


def test_switching_between_2d_and_3d_keeps_the_pane(cube) -> None:
    panel = cube.open_tool("scatter")
    docks = len(cube.panels)
    selection = cube.workspace.selection
    selection.set([int(cube.workspace.table.oids[1])], "test")
    move = panel.mode_buttons["zoom"]
    assert move.text() == "Pan and Zoom"
    panel.set_mode("box")
    panel.set_spec(kind="scatter3d")
    assert len(cube.panels) == docks and panel.stack.currentWidget() is panel.view3d
    assert move.text() == "Turn"  # the same toolbar, its first button now turns the cube
    assert panel.view3d.mode == "box"  # the chosen mode carries over
    assert panel.spec().x == "MW" and panel.spec().y == "LogP" and panel.spec().z == "pIC50"
    assert panel.scene3d.selected_mask(selection.oids).sum() == 1
    assert panel.renderer is None and not panel.plot.listDataItems()  # nothing 2D left behind
    panel.set_spec(kind="landscape")
    assert panel.title() == "Landscape: pIC50 over MW, LogP"
    assert panel.options.form.isRowVisible(panel.bins) and not panel.options.form.isRowVisible(
        panel.color
    )
    panel.set_spec(kind="histogram")
    assert panel.stack.currentWidget() is panel.plot_widget and move.text() == "Pan and Zoom"
    assert panel.spec().z is None and panel.state()["z"] is None


def test_landscape_draws_a_surface(cube) -> None:
    from chemsuite.apps.table.model.table import Table

    rng = np.random.default_rng(0)
    table = cube.workspace.table
    n = 60
    table.add_rows(
        {
            "ID": [f"N{i}" for i in range(n)],
            "MW": [f"{v:.2f}" for v in rng.uniform(100, 300, n)],
            "LogP": [f"{v:.2f}" for v in rng.uniform(1, 3, n)],
            "pIC50": [f"{v:.2f}" for v in rng.uniform(5, 8, n)],
        },
        undoable=False,
    )
    assert isinstance(table, Table)
    panel = cube.open_tool("landscape")
    panel.set_spec(bins=12)
    assert "surface on a 12×12 grid" in panel.summary.text()
    assert panel.scene3d.has_surface and panel.view3d.surface_triangles > 0
    assert panel.state()["bins"] == 12 and panel.state()["kind"] == "landscape"


def test_radar_fits_its_pane_once_laid_out(data, qtbot) -> None:
    """A radar drawn while its pane is still tiny used to keep that tiny view."""
    table = data.workspace.table
    table.add_column("LogP", ["1", "2", "3", "4", "5"])
    panel = data.open_tool("radar")
    panel.set_spec(columns=["MW", "pIC50", "LogP"])
    panel.plot_widget.resize(60, 40)
    panel.reset_view()
    qtbot.wait(20)
    panel.plot_widget.resize(800, 600)
    qtbot.wait(20)
    (x0, x1), (y0, y1) = panel.view_box.viewRange()
    assert x1 - x0 < 6 and y1 - y0 < 6  # the radar (±1.6 × ±1.25) fills the pane


def test_scatter_item_places_points_like_pyqtgraph(qtbot) -> None:
    """The quick path for points of one style gives each point the atlas entry pyqtgraph
    would; points with their own sizes take pyqtgraph's own path."""
    import numpy as np

    from chemsuite.apps.table.plots.scatter_item import ScatterItem

    x, y = np.arange(500.0), np.arange(500.0)
    sizes = np.where(np.arange(500) % 2, 5.0, 9.0)
    for kwargs in ({"size": 7.0}, {"size": sizes}):
        ours = ScatterItem(x=x, y=y, pen=None, brush=pg.mkBrush(10, 20, 200), **kwargs)
        stock = pg.ScatterPlotItem(x=x, y=y, pen=None, brush=pg.mkBrush(10, 20, 200), **kwargs)
        rects = ours.data["sourceRect"]
        assert (rects["w"] > 0).all()
        assert len({tuple(r) for r in rects.tolist()}) == len(
            {tuple(r) for r in stock.data["sourceRect"].tolist()}
        )
        ours.setData(x=x[:10], y=y[:10], size=11.0)  # the selection overlay's redraw
        assert (ours.data["sourceRect"]["w"] > 0).all()


def test_3d_kinds_say_why_when_the_graphics_cannot_draw(cube, monkeypatch) -> None:
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", graphics.NO_GPU)
    panel = cube.open_tool("scatter3d")
    item = panel.kind.model().item(panel.kind.findData("scatter3d"))
    assert not item.isEnabled() and item.toolTip() == f"⚠ {graphics.NO_GPU}"
    assert panel.view3d is None  # drawn flat instead of failing


def test_3d_that_fails_when_drawn_falls_back_to_2d(cube, gpu, monkeypatch) -> None:
    """Graphics that pass the start-up check but cannot draw (found only when drawing, as on
    Windows): the plot goes flat and the 3D kinds say why, here and in later plots."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    panel = cube.open_tool("scatter3d")
    gpu(panel)
    assert panel.spec().kind == "scatter" and not panel.is_3d()
    item = panel.kind.model().item(panel.kind.findData("landscape"))
    assert not item.isEnabled() and item.toolTip() == f"⚠ {graphics.NO_GPU}"
    assert graphics.problem() == graphics.NO_GPU


def test_a_bar_chart_splits_its_bars_by_a_text_column(data) -> None:
    panel = data.open_tool("bar")
    panel.set_spec(x="Series", y=None, color="Letter", aggregate="count", stack="grouped")
    renderer = panel.renderer
    assert renderer.labels == ["x", "y", "z"]
    assert renderer.series_labels == ["late", "early"]  # the commonest value first
    segments = renderer.segments
    assert segments.count.tolist() == [[1, 2], [1, 0], [1, 0]]  # x: E late, A and C early
    assert segments.bottom.tolist() == [[0.0, 0.0]] * 3  # grouped: all from zero
    # a click selects one segment, not the whole bar
    x, y = float(segments.x0[0, 1] + 0.01), 1.0
    assert ids(data, renderer.hit_point(x, y, 1, 1)) == ["A", "C"]
    hover = renderer.hover(data.workspace.table, x, y, 1, 1)
    assert hover.title == "x · early" and hover.lines == ("2 rows",)
    assert [s.title for s in renderer.sections] == ["Letter"]
    assert renderer.legend is not None


def test_stacked_bars_sit_on_each_other_and_can_be_shown_as_shares(data) -> None:
    panel = data.open_tool("bar")
    panel.set_spec(x="Series", y=None, color="Letter", aggregate="count", stack="stacked")
    segments = panel.renderer.segments
    assert segments.top[0].tolist() == [1.0, 3.0] and segments.bottom[0].tolist() == [0.0, 1.0]
    panel.set_spec(stack="percent")
    segments = panel.renderer.segments
    assert segments.top[0, -1] == 100.0
    hover = panel.renderer.hover(data.workspace.table, 0.0, 50.0, 1, 1)
    assert hover.lines[-1] == "66.7% of x"
    assert panel.plot.getAxis("left").labelText == "Share of rows (%)"


def test_stacking_is_offered_for_count_and_sum_alone(data) -> None:
    panel = data.open_tool("bar")
    panel.set_spec(x="Series", y="pIC50", color="Letter", aggregate="mean", stack="stacked")
    # a stacked mean means nothing: the bars are grouped whatever the setting says
    assert panel.renderer.segments.bottom.tolist() == [[0.0, 0.0]] * 3
    form = panel.controls.form
    assert not form.isRowVisible(panel.controls.stack)
    assert form.isRowVisible(panel.controls.errors)  # error bars still stand on the means
    panel.set_spec(aggregate="sum")
    assert form.isRowVisible(panel.controls.stack)


def test_a_split_bar_chart_keeps_its_settings_and_marks_the_selection(data) -> None:
    panel = data.open_tool("bar")
    panel.set_spec(x="Series", y=None, color="Letter", stack="percent", aggregate="count")
    state = panel.state()
    assert state["stack"] == "percent" and state["color"] == "Letter"
    data.workspace.selection.set([int(data.workspace.table.oids[0])], "test")
    assert panel.renderer.colored._overlay is not None
    panel.set_spec(**{k: v for k, v in state.items() if k != "camera"})
    assert panel.renderer.segments.share is not None


def test_a_waterfall_ranks_every_compound_as_a_bar(data) -> None:
    panel = data.open_tool("waterfall")
    panel.set_spec(y="pIC50", color=None, order="high", baseline=0.0)
    renderer = panel.renderer
    assert renderer.y.tolist() == [9.0, 8.0, 7.0, 6.0, 5.0]
    assert ids(data, renderer.oids) == ["A", "B", "C", "D", "E"]
    assert panel.title() == "Waterfall: pIC50"
    assert ids(data, renderer.hit_point(0.0, 4.0, 1, 1)) == ["E"]  # the tallest bar, rank 1
    hover = renderer.hover(data.workspace.table, 0.0, 4.0, 1, 1)
    assert hover.lines[0] == "pIC50: 9" and hover.lines[1] == "Rank 1"
    panel.set_spec(order="low")
    assert panel.renderer.y.tolist() == [5.0, 6.0, 7.0, 8.0, 9.0]
    assert panel.plot.getAxis("bottom").labelText == "Compounds, lowest first"


def test_a_waterfall_leaves_blank_rows_out_and_counts_them(data) -> None:
    panel = data.open_tool("waterfall")
    panel.set_spec(y="MW")
    assert len(panel.renderer.ranking) == 4  # E has no MW
    assert "1 blank or not a number" in panel.summary.text()


def test_a_waterfall_stands_on_its_baseline_and_selects_by_box(data) -> None:
    panel = data.open_tool("waterfall")
    panel.set_spec(y="pIC50", baseline=7.0)
    renderer = panel.renderer
    assert renderer.ranking.bottom.tolist() == [7.0] * 5
    assert ids(data, renderer.hit_point(4.0, 6.0, 1, 1)) == ["A"]  # its bar hangs below 7
    assert ids(data, renderer.hit_box(-0.5, 7.5, 1.5, 10.0)) == ["D", "E"]
    data.workspace.selection.set([int(data.workspace.table.oids[4])], "test")
    assert len(renderer._overlay.getData()[0]) == 1


def test_a_waterfall_colors_its_bars_by_a_text_column(data) -> None:
    panel = data.open_tool("waterfall")
    panel.set_spec(y="pIC50", color="Series")
    renderer = panel.renderer
    assert len(renderer._items) == 3  # one path per series
    assert [s.title for s in renderer.sections] == ["Series"]
    assert renderer.hover(data.workspace.table, 0.0, 4.0, 1, 1).lines[-1] == "Series: x"


def test_a_cumulative_curve_places_every_row_by_its_share(data) -> None:
    panel = data.open_tool("distribution")
    panel.set_spec(y="pIC50", view="cumulative", color=None)
    renderer = panel.renderer
    assert renderer.x.tolist() == [5.0, 6.0, 7.0, 8.0, 9.0]
    assert renderer.y.tolist() == [20.0, 40.0, 60.0, 80.0, 100.0]
    assert panel.title() == "Cumulative: pIC50"
    assert panel.plot.getAxis("left").labelText == "Rows at or below (%)"
    assert ids(data, renderer.hit_point(7.0, 60.0, 0.1, 1.0)) == ["C"]
    hover = renderer.hover(data.workspace.table, 7.0, 60.0, 0.1, 1.0)
    assert hover.lines[1] == "60% at or below 7"
    assert ids(data, renderer.hit_box(4.5, 0.0, 6.5, 50.0)) == ["A", "B"]


def test_a_q_q_plot_puts_the_values_against_a_distribution(data) -> None:
    panel = data.open_tool("distribution")
    panel.set_spec(y="pIC50", view="qq", reference="normal")
    renderer = panel.renderer
    assert renderer.y.tolist() == [5.0, 6.0, 7.0, 8.0, 9.0]  # sorted up the Y axis
    assert renderer.x[0] < renderer.x[-1]  # against the Normal quantile of its place
    assert renderer.x.mean() == pytest.approx(7.0, abs=1e-9)  # centered on the sample's mean
    assert panel.plot.getAxis("bottom").labelText == "Normal quantile"
    assert panel.title() == "Q-Q: pIC50"
    form = panel.controls.form
    assert form.isRowVisible(panel.controls.reference)
    panel.set_spec(view="cumulative")
    assert not form.isRowVisible(panel.controls.reference)


def test_a_distribution_draws_a_curve_for_each_category(data) -> None:
    panel = data.open_tool("distribution")
    panel.set_spec(y="pIC50", color="Series")
    renderer = panel.renderer
    assert [s.title for s in renderer.sections] == ["Series"]
    assert len(renderer.oids) == 5 and renderer.colored
    # the three x rows make a curve of their own, each a third of the way up
    inside = [
        i for i, o in enumerate(renderer.oids) if data.workspace.table.cell("ID", int(o)) in "ACE"
    ]
    assert sorted(renderer.y[inside].tolist()) == pytest.approx([100 / 3, 200 / 3, 100.0])


def test_a_distribution_leaves_blanks_out_and_keeps_its_settings(data) -> None:
    panel = data.open_tool("distribution")
    panel.set_spec(y="MW", view="qq", reference="lognormal")
    assert "1 blank or not a number" in panel.summary.text()
    state = panel.state()
    assert state["view"] == "qq" and state["reference"] == "lognormal"
    panel.set_spec(**{k: v for k, v in state.items() if k != "camera"})
    assert panel.renderer.spec.reference == "lognormal"


def test_ranking_curves_rank_the_compounds_by_each_score(data) -> None:
    panel = data.open_tool("ranking")
    panel.set_spec(
        ranking="roc", actives="Letter", active_value="early", columns=["pIC50"],
        best_scores="high",
    )  # fmt: skip
    renderer = panel.renderer
    assert len(renderer.curves) == 1
    drawn = renderer.curves[0]
    assert drawn.actives == 2 and len(drawn.oids) == 5
    assert ids(data, drawn.oids[:2]) == ["D", "E"]  # the two highest pIC50s, E active or not
    assert panel.title() == "ROC: pIC50"
    assert "ROC-AUC" in panel.summary.text()
    assert [s.title for s in renderer.sections] == ["ROC"]


def test_a_ranking_curve_needs_actives_and_inactives(data) -> None:
    panel = data.open_tool("ranking")
    assert panel.summary.text().startswith("Choose the column")
    panel.set_spec(actives="Letter", active_value="early", columns=[])
    assert panel.summary.text() == "Choose at least one score column."
    panel.set_spec(columns=["pIC50"], active_value="nothing matches this")
    assert "a ranking curve needs both" in panel.summary.text()


def test_a_cutoff_on_a_number_column_says_which_compounds_are_active(data) -> None:
    panel = data.open_tool("ranking")
    panel.set_spec(actives="pIC50", active_cutoff=7.0, active_test="at_least", columns=["MW"])
    renderer = panel.renderer
    assert renderer.curves[0].actives == 2  # C and D have pIC50 >= 7 and an MW; E has no MW
    assert len(renderer.oids) == 4
    assert "1 without an activity or a score" in panel.summary.text()
    form = panel.controls.form
    assert form.isRowVisible(panel.controls.ranks.cutoff_row)
    assert not form.isRowVisible(panel.controls.ranks.active_value)


def test_a_stretch_of_a_ranking_curve_selects_the_compounds_ranked_there(data) -> None:
    panel = data.open_tool("ranking")
    panel.set_spec(
        ranking="enrichment", actives="Letter", active_value="early", columns=["pIC50"]
    )  # fmt: skip
    renderer = panel.renderer
    picked = renderer.hit_box(0.0, 0.0, 45.0, 100.0)  # the first two steps, of five
    assert ids(data, picked) == ["D", "E"]
    hover = renderer.hover(data.workspace.table, 20.0, 0.0, 1.0, 1.0)
    assert hover.title == "pIC50" and "1 compounds taken" in hover.lines[2]
    data.workspace.selection.set([int(o) for o in renderer.curves[0].oids[:1]], "test")
    assert len(renderer._overlay.getData()[0]) == 1


def test_several_score_columns_are_compared_on_one_set(data) -> None:
    panel = data.open_tool("ranking")
    panel.set_spec(actives="Letter", active_value="early", columns=["pIC50", "MW"])
    renderer = panel.renderer
    assert [c.name for c in renderer.curves] == ["pIC50", "MW"]
    # MW is blank for E, so every curve is drawn over the four compounds that have both
    assert all(len(c.oids) == 4 for c in renderer.curves)
    assert len(renderer.sections[0].items) == 2


def test_a_density_plot_draws_contours_over_a_smooth_surface(data) -> None:
    panel = data.open_tool("density")
    panel.set_spec(x="MW", y="pIC50", bins=4, density_style="smooth_contours")
    renderer = panel.renderer
    assert renderer.density is not None and renderer._image is not None
    assert renderer.levels and len(renderer._contours) == len(renderer.levels)
    assert "contours at" in panel.summary.text()
    hover = renderer.hover(data.workspace.table, 120, 5.2, 1, 1)
    assert hover.lines[-1].endswith("contour") or "outside" in hover.lines[-1]


def test_density_contours_can_be_drawn_without_any_shading(data) -> None:
    panel = data.open_tool("density")
    panel.set_spec(x="MW", y="pIC50", bins=4, density_style="contours")
    renderer = panel.renderer
    assert renderer._image is None and renderer._contours  # lines alone
    assert ids(data, renderer.hit_box(250, 0, 450, 10)) == ["C", "D"]  # still selects the rows
    panel.set_spec(density_style="cells")
    assert panel.renderer._image is not None and not panel.renderer._contours


def test_a_pie_divides_the_rows_into_slices(data) -> None:
    panel = data.open_tool("pie")
    panel.set_spec(x="Series", y=None, hole=0)
    renderer = panel.renderer
    drawn = renderer.slices
    assert drawn.labels == ["x", "y", "z"]
    assert drawn.shares.tolist() == pytest.approx([0.6, 0.2, 0.2])  # 3, 1 and 1 of 5 rows
    assert panel.title() == "Rows by Series"
    assert not panel.plot.getAxis("left").isVisible()  # a pie draws no axes
    assert panel.plot.getViewBox().state["aspectLocked"]
    # the first slice starts at the top and runs clockwise, so just right of 12 o'clock is "x"
    assert ids(data, renderer.hit_point(0.2, 0.6, 1, 1)) == ["A", "C", "E"]
    hover = renderer.hover(data.workspace.table, 0.2, 0.6, 1, 1)
    assert hover.title == "x" and hover.lines[0] == "60.0% of the whole"


def test_a_pie_can_be_sized_by_a_column_and_hollowed_into_a_donut(data) -> None:
    panel = data.open_tool("pie")
    panel.set_spec(x="Series", y="pIC50", hole=50)
    renderer = panel.renderer
    assert renderer.slices.values.tolist() == [21.0, 6.0, 8.0]  # x: 5 + 7 + 9
    assert renderer.hit_point(0.1, 0.3, 1, 1).size == 0  # inside the hole: no slice
    assert ids(data, renderer.hit_point(0.2, 0.8, 1, 1)) == ["A", "C", "E"]
    assert panel.title() == "pIC50 by Series"
    assert "sum of pIC50" in panel.summary.text()


def test_a_pie_refuses_a_column_that_sums_to_a_negative_value(data) -> None:
    table = data.workspace.table
    table.add_column("Delta", ["1", "2", "3", "-4", "5"])  # series z sums to -4
    panel = data.open_tool("pie")
    panel.set_spec(x="Series", y="Delta")
    assert "parts of a whole" in panel.summary.text()
    assert not panel.renderer._items  # nothing is drawn rather than something that adds up wrong


def test_a_pie_marks_the_slices_holding_the_selection(data) -> None:
    panel = data.open_tool("pie")
    panel.set_spec(x="Series", y=None)
    data.workspace.selection.set([int(data.workspace.table.oids[1])], "test")  # B, series y
    wedges = [i for i in panel.renderer._items if i.__class__.__name__ == "QGraphicsPathItem"]
    assert [round(w.opacity(), 2) for w in wedges] == [0.5, 1.0, 0.5]


def _paint(panel) -> list[warnings.WarningMessage]:
    """Paint the plot for real and hand back what pyqtgraph complained about.

    pyqtgraph catches whatever ``paint()`` raises and turns it into a ``RuntimeWarning``, so a
    renderer can go quietly missing while every other test passes. Painting is how that is caught.
    """
    picture = QImage(240, 180, QImage.Format.Format_ARGB32)
    picture.fill(0)
    painter = QPainter(picture)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        panel.plot.scene().render(painter)
    painter.end()
    return [w for w in caught if issubclass(w.category, RuntimeWarning)]


@pytest.mark.parametrize(
    ("kind", "spec"),
    [
        ("distribution", {"y": "pIC50", "view": "cumulative"}),
        ("distribution", {"y": "pIC50", "view": "qq"}),
        ("waterfall", {"y": "pIC50"}),
        ("pie", {"x": "Series"}),
        ("density", {"x": "MW", "y": "pIC50", "density_style": "smooth_contours", "bins": 4}),
        ("obspred", {"x": "MW", "y": "pIC50", "agreement": "bland"}),
    ],
)
def test_the_new_kinds_paint_without_a_complaint(data, kind, spec) -> None:
    panel = data.open_tool(kind)
    panel.set_spec(**spec)
    assert _paint(panel) == []


def test_a_pie_draws_each_slice_where_its_label_is(data, qtbot) -> None:
    """Qt's arcs count counterclockwise in a box whose y grows downward and the view flips it, so
    the wedges came out mirrored: the pixels at each slice's own angle are read here."""
    panel = data.open_tool("pie")
    qtbot.addWidget(panel)
    panel.resize(500, 500)
    panel.set_spec(x="Series", y=None, legend=False, plot_title="")
    renderer = panel.renderer
    shot = panel.grab().toImage()
    view = panel.plot.getViewBox()
    wedges = zip(renderer.slices.starts, renderer.slices.spans, strict=True)
    for code, (start, span) in enumerate(wedges):
        middle = start + span / 2
        point = view.mapViewToScene(QPointF(0.6 * math.cos(middle), 0.6 * math.sin(middle)))
        pixel = shot.pixelColor(int(point.x()), int(point.y()))
        wanted = renderer.colors[code]
        over_white = [round(c * 220 / 255 + 35) for c in wanted]  # the wedges are 220 alpha
        assert max(abs(a - b) for a, b in zip(pixel.getRgb()[:3], over_white, strict=True)) < 12, (
            f"slice {renderer.slices.labels[code]} is not drawn at its own angle"
        )


def test_a_pie_draws_at_most_twelve_slices_and_puts_the_rest_in_other(data) -> None:
    table = data.workspace.table
    many = [f"S{i}" for i in range(20)]
    table.add_rows({"ID": [f"X{i}" for i in range(20)], "Series": many}, undoable=False)
    panel = data.open_tool("pie")
    panel.set_spec(x="Series", y=None)
    labels = panel.renderer.slices.labels
    assert len(labels) <= MAX_SLICES + 1 and "Other" in labels


def test_a_long_waterfall_draws_one_line_per_pixel_column_and_unpacks_when_zoomed(data) -> None:
    """Filling a path of 50,000 bars took Qt 45 s a frame, so thin bars become lines gathered
    into the plot's pixel columns — and come apart again as the view narrows."""
    table = data.workspace.table
    rows = 6_000
    table.add_rows(
        {
            "ID": [f"W{i}" for i in range(rows)],
            "pIC50": [f"{5 + (i % 100) / 50:.2f}" for i in range(rows)],
        },
        undoable=False,
    )
    panel = data.open_tool("waterfall")
    panel.resize(600, 400)
    panel.set_spec(y="pIC50")
    assert panel.renderer._thin, "6,000 bars are drawn as lines, not as a filled path"
    item = panel.renderer._thin[0][1]
    gathered = len(item.getData()[0]) // 2
    assert gathered <= panel.renderer._columns() < rows
    panel.plot.getViewBox().setXRange(10, 40, padding=0)
    drawn = set(item.getData()[0].astype(int))
    assert set(range(10, 41)) <= drawn  # zoomed in: every single bar has its own line again
    assert max(drawn) < 60  # and the rest of the ranking is left out of the picture
