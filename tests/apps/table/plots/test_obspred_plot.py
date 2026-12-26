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
"""Plot ▸ Observed vs Predicted: a model's columns found, y = x and its bands, the agreement
in the corner, and the applicability domain's colors."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import Qt

from tests.gui import gui

pytestmark = gui

NONE = Qt.KeyboardModifier.NoModifier
OBSERVED = [5.0, 6.0, 7.0, 8.0, 6.5, 7.5]
PREDICTED = [5.2, 5.7, 7.6, 7.1, 6.5, 9.0]
DOMAIN = ["Yes", "Yes", "Yes", "No", "Yes", "No"]


@pytest.fixture
def data(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": list("ABCDEF"),
            "MW": ["300", "310", "320", "330", "340", "350"],
            "pIC50": [str(v) for v in OBSERVED],
            "pIC50 Predicted": [str(v) for v in PREDICTED],
            "pIC50 In Domain": DOMAIN,
        },
        undoable=False,
    )
    window._install(Workspace(table))
    return window


def names(window, oids) -> list[str]:
    table = window.workspace.table
    return sorted(table.cell("ID", int(o)) for o in oids)


def test_it_finds_the_models_columns_and_draws_y_equals_x_with_bands(data) -> None:
    panel = data.open_tool("obspred")
    spec = panel.spec()
    assert (spec.x, spec.y, spec.color) == ("pIC50", "pIC50 Predicted", "pIC50 In Domain")
    renderer = panel.renderer
    assert renderer.__class__.__name__ == "ObsPredRenderer"
    bands = [i for i in renderer._reference if i.__class__.__name__ == "QGraphicsPolygonItem"]
    lines = [i for i in renderer._reference if i.__class__.__name__ == "PlotDataItem"]
    assert len(bands) == 2 and len(lines) == 1
    x, y = lines[0].getData()
    assert np.array_equal(x, y) and x[0] < 5 and x[-1] > 9  # one range for both axes
    panel.set_spec(bands=False)
    assert not [i for i in panel.renderer._reference if isinstance(i, type(bands[0]))]


def test_the_agreement_is_in_the_corner_and_the_summary(data) -> None:
    from chemsuite.apps.table.statistics.regression import regression_scores

    panel = data.open_tool("obspred")
    expected = regression_scores(np.array(OBSERVED), np.array(PREDICTED))
    scores = panel.renderer.scores
    assert scores["r2"] == pytest.approx(expected["r2"])
    assert scores["rmse"] == pytest.approx(expected["rmse"])
    assert scores["within_0.5"] == pytest.approx(3 / 6)  # A, B and E
    assert scores["within_1.0"] == pytest.approx(5 / 6)  # all but F
    text = panel.renderer._stats.text
    assert "n = 6" in text and f"RMSE = {expected['rmse']:.2f}" in text
    assert "50% within ±0.5" in panel.summary.text()


def test_the_domain_has_fixed_colors_and_plain_names(data) -> None:
    from chemsuite.apps.table.plots.obspred import INSIDE_RGB, OUTSIDE_RGB

    panel = data.open_tool("obspred")
    legend = panel.renderer._legend_sections[-1]
    assert legend.title == "Applicability domain"
    assert set(legend.items) == {(INSIDE_RGB, "In domain (4)"), (OUTSIDE_RGB, "Outside (2)")}


def test_click_and_box_select_rows(data) -> None:
    panel = data.open_tool("obspred")
    selection = data.workspace.selection
    panel.view_box.boxSelected.emit(4.5, 4.5, 6.2, 6.2, NONE)
    assert names(data, selection.oids) == ["A", "B"]
    sx, sy = 0.01, 0.01
    panel._select(panel.renderer.hit_point(7.5, 9.0, sx, sy), NONE)
    assert names(data, selection.oids) == ["F"]


def test_it_reopens_with_its_document(data, qtbot, tmp_path) -> None:
    from tests.apps.table.document.test_session import reopen

    panel = data.open_tool("obspred")
    panel.set_spec(bands=False, color="MW")
    reopen(data, qtbot, tmp_path / "model.csd")
    panel = next(p for p in data.panels if p.__class__.__name__ == "PlotPanel")
    spec = panel.spec()
    assert spec.kind == "obspred" and not spec.bands and spec.color == "MW"
    assert spec.y == "pIC50 Predicted"


def test_it_needs_two_number_columns(window) -> None:
    """A Bland-Altman plot compares any two columns, so the kind no longer asks for a
    “… Predicted” one; it still picks that pair first when there is one."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows({"ID": ["A"], "pIC50": ["5"]}, undoable=False)
    window._install(Workspace(table))
    assert not window._tool_actions["obspred"].isEnabled()
    table.add_column("MW", ["300"])
    assert window._tool_actions["obspred"].isEnabled()


def test_residuals_put_the_error_against_the_prediction(data) -> None:
    panel = data.open_tool("obspred")
    panel.set_spec(agreement="residuals")
    renderer = panel.renderer
    assert renderer.x.tolist() == PREDICTED  # the prediction, across
    expected = [round(p - o, 6) for o, p in zip(OBSERVED, PREDICTED, strict=True)]
    assert [round(v, 6) for v in renderer.y.tolist()] == expected
    assert panel.plot.getAxis("left").labelText == "pIC50 Predicted − observed pIC50"
    assert "bias" in panel.summary.text()
    # the zero line and the two bands stand behind the points, not a y = x line
    assert len(renderer._reference) == 3
    assert names(data, renderer.hit_box(5.0, -1.0, 6.0, 0.0)) == ["B"]


def test_bland_altman_draws_the_bias_and_the_limits_of_agreement(data) -> None:
    panel = data.open_tool("obspred")
    panel.set_spec(agreement="bland")
    renderer = panel.renderer
    middles = [(o + p) / 2 for o, p in zip(OBSERVED, PREDICTED, strict=True)]
    assert [round(v, 6) for v in renderer.x.tolist()] == [round(v, 6) for v in middles]
    gap = renderer.difference
    differences = np.array(PREDICTED) - np.array(OBSERVED)
    assert gap.bias == pytest.approx(differences.mean())
    assert gap.spread == pytest.approx(differences.std(ddof=1))
    assert gap.low == pytest.approx(gap.bias - 1.96 * gap.spread)
    assert gap.high == pytest.approx(gap.bias + 1.96 * gap.spread)
    assert "95% of differences within" in panel.summary.text()
    assert panel.plot.getAxis("bottom").labelText == "Mean of pIC50 and pIC50 Predicted"
    panel.set_spec(bands=False)
    assert len(panel.renderer._reference) == 3  # the bias and its two limits, without the band


def test_bland_altman_compares_two_assays_and_keeps_its_view(data, qtbot, tmp_path) -> None:
    from tests.apps.table.document.test_session import reopen

    panel = data.open_tool("obspred")
    panel.set_spec(agreement="bland", x="MW", y="pIC50")
    assert panel.renderer.difference.n == 6  # nothing of a model is needed
    reopen(data, qtbot, tmp_path / "assays.csd")
    panel = next(p for p in data.panels if p.__class__.__name__ == "PlotPanel")
    assert panel.spec().agreement == "bland" and panel.spec().x == "MW"
