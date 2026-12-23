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
"""Analyze ▸ Dose-Response ▸ Review Curves: the current row's curve, points left out and
parameters fixed as undoable refits, stepping through flagged curves, and the pane reopening
with its document."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.table.doseresponse.batch import Settings, fit_set
from chemsuite.apps.table.doseresponse.model import predict
from chemsuite.apps.table.doseresponse.points import Points, decode
from chemsuite.apps.table.doseresponse.report import Naming, settings_json
from tests.gui import gui

pytestmark = gui

CONCS = np.repeat([0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0], 2)  # µM, duplicates
#: log10 IC50 (µM) of each compound; C is inactive, so flagged
TRUTH = {"A": -0.5, "B": 0.3, "C": None, "D": 0.0}
SAVED = settings_json(Settings(), Naming("IC50", "µM"))


def compound(log_ic50: float | None, seed: int) -> Points:
    rng = np.random.default_rng(seed)
    x = np.log10(CONCS)
    clean = np.zeros(len(x)) if log_ic50 is None else predict(x, 0.0, 100.0, log_ic50, 1.0)
    return Points.of(CONCS, clean + rng.normal(0, 2.0, len(x)))


@pytest.fixture
def results(window):
    """The window holding a fitted set, as Fit Curves leaves it, with row A current."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.tools.doseresponse.results import PART_KEY, result_table

    points = [compound(v, i) for i, v in enumerate(TRUTH.values())]
    curves = fit_set(points, Settings())
    table = result_table(list(TRUTH), points, curves, {}, Naming())
    window._install(Workspace(table, extras={PART_KEY: dict(SAVED)}))
    window.resize(1000, 700)
    window.show()
    from chemsuite.apps.table.document.tool_api import ToolContext

    ToolContext(window).set_current_oid(int(table.oids[0]))
    return window


def a_pane(window):
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.doseresponse.review import open_review

    pane = open_review(ToolContext(window))
    assert pane is not None
    return pane


def cells(window, oid: int) -> dict[str, str]:
    table = window.workspace.table
    slot = int(table.slots_of([oid])[0])
    return {name: table.column(name).display(slot) for name in table.column_names}


def undo_depth(window) -> int:
    history = window.workspace.table.history
    return len(history._undo)


def test_the_pane_shows_the_current_rows_curve(results) -> None:
    pane = a_pane(results)
    assert pane.name.text() == "A"
    assert pane.curve is not None and pane.curve.drawn
    assert pane.values["potency"].text().endswith("µM")
    low, high = pane.values["ci"].text().removesuffix(" µM").split(" – ")
    assert float(low) < 10**-0.5 < float(high)  # the profile CI holds the truth
    assert pane.view.line.isVisible() and pane.view.band.isVisible()
    assert results.workspace.extras()["dose_response"] == SAVED  # the part saves as seeded


def test_leaving_a_point_out_refits_the_row_and_undo_puts_it_back(results) -> None:
    pane = a_pane(results)
    oid = pane.oid
    before = cells(results, oid)
    pane.toggle(3)
    after = cells(results, oid)
    assert decode(after["Points (µM)"]).excluded.tolist() == [i == 3 for i in range(16)]
    assert after["n"] == "15" and after["IC50 (µM)"] != before["IC50 (µM)"]
    assert results.workspace.table.undo() is not None  # one step
    assert cells(results, oid) == before
    pane.toggle(3)
    pane.toggle(3)
    assert cells(results, oid) == before  # back in twice
    assert decode(cells(results, oid)["Points (µM)"]).excluded.sum() == 0


def test_fixing_the_top_writes_the_fixed_cell(results) -> None:
    pane = a_pane(results)
    box, spin = pane.boxes["top"]
    spin.setValue(100.0)
    box.setChecked(True)
    row = cells(results, pane.oid)
    assert row["Fixed"] == "top=100" and row["Top"] == "100.0"
    box.setChecked(False)
    assert cells(results, pane.oid)["Fixed"] == ""


def test_moving_between_rows_never_writes(results, qtbot) -> None:
    pane = a_pane(results)
    depth = undo_depth(results)
    for _ in range(3):
        pane.step(1)
    assert pane.name.text() == "D" and undo_depth(results) == depth


def test_flagged_only_skips_the_clean_curves(results) -> None:
    pane = a_pane(results)
    pane.flagged.setChecked(True)
    pane.step(1)
    assert pane.name.text() == "C"  # inactive: the only flagged one
    pane.step(1)
    assert pane.name.text() == "C"  # nothing flagged after it


def test_a_hand_edit_that_does_not_read_is_shown_not_raised(results) -> None:
    pane = a_pane(results)
    table = results.workspace.table
    table.set_cells("Points (µM)", [pane.oid], ["0.1: 5; nonsense"])
    pane.show_row(pane.oid)
    assert "Not a point" in pane.problem.text() and pane.problem.isVisibleTo(pane)
    assert pane.curve is None


def test_the_pane_reopens_with_the_document(results, qtbot, tmp_path) -> None:
    from tests.apps.table.document.test_session import reopen

    a_pane(results).flagged.setChecked(True)
    reopen(results, qtbot, tmp_path / "curves.csd")
    found = results.tool_panels.find("doseresponse_review", front=False)
    assert found is not None and found.flagged.isChecked()
    assert results.workspace.extras()["dose_response"] == SAVED


def test_a_table_without_points_says_so(window) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.doseresponse.review import open_review

    assert open_review(ToolContext(window)) is None
    assert "Points" in window.statusBar().currentMessage()


def test_fit_curves_opens_the_pane_on_the_first_curve(window, qtbot) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.doseresponse.results import PART_KEY, result_table

    points = [compound(v, i) for i, v in enumerate(TRUTH.values())]
    table = result_table(list(TRUTH), points, fit_set(points, Settings()), {}, Naming())
    opened = ToolContext(window).open_table(
        table, "", parts={PART_KEY: dict(SAVED)}, tools=("doseresponse_review",)
    )
    pane = opened.tool_panels.find("doseresponse_review", front=False)
    assert pane is not None and pane.name.text() == "A" and pane.curve is not None
    assert opened.workspace.extras()[PART_KEY] == SAVED
    workspace = opened.workspace
    workspace.mark_saved(workspace.table.history.checkpoint(), workspace.lists.revision)
    opened.close()


def test_a_refit_keeps_the_pane_on_its_compound_in_a_sorted_table(results, qtbot) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext

    ctx = ToolContext(results)
    results.workspace.table.set_sort([("IC50 (µM)", True)])  # D (0.91 µM) before B (1.97 µM)
    d = int(results.workspace.table.oids[3])
    ctx.set_current_oid(d)
    pane = a_pane(results)
    assert pane.name.text() == "D"
    box, spin = pane.boxes["top"]
    spin.setValue(200.0)
    box.setChecked(True)  # D's IC50 moves past B's
    qtbot.wait(100)  # the redraw after the edit
    order = [int(o) for o in results.workspace.table.visible_oids()]
    b = int(results.workspace.table.oids[1])
    assert order.index(d) > order.index(b)
    assert pane.oid == d and ctx.current_oid() == d and pane.name.text() == "D"


def test_the_profile_ci_holds_a_fixed_parameter(results) -> None:
    from chemsuite.apps.table.doseresponse.model import fit_4pl

    pane = a_pane(results)
    box, spin = pane.boxes["top"]
    spin.setValue(100.0)
    box.setChecked(True)
    x, y = pane.points.used()
    expected = fit_4pl(x, y, {"top": 100.0}, profile=True).ci
    low, high = pane.values["ci"].text().removesuffix(" µM").split(" – ")
    assert float(low) == pytest.approx(10 ** expected[0], rel=2e-3)
    assert float(high) == pytest.approx(10 ** expected[1], rel=2e-3)


def test_review_curves_is_grayed_out_without_points(window, qtbot) -> None:
    action = window._tool_actions["doseresponse_review"]
    assert not action.isEnabled() and "Points" in action.toolTip()
    fit = window._tool_actions["doseresponse"]
    assert fit.isEnabled()  # Fit Curves needs only number columns


def test_review_curves_is_offered_in_a_results_document(results) -> None:
    action = results._tool_actions["doseresponse_review"]
    assert action.isEnabled() and "curve" in action.toolTip()
