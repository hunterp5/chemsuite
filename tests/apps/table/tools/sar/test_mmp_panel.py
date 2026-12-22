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
"""The Matched Pairs pane: the columns that rank a transformation, and its title-bar chrome."""

from __future__ import annotations

import math

import pytest
from PySide6.QtCore import Qt

from tests.gui import gui

pytestmark = gui

SUBSTITUENTS = {"H": "", "Cl": "Cl", "C": "C", "OC": "OC"}
EFFECT = {"H": 0.0, "Cl": 1.0, "C": 0.5, "OC": -0.3}


@pytest.fixture
def benzamides(window):
    """Para-substituted benzamides in two series: the substituent sets the activity, but it
    tells a little more in the fluorinated series, so a transformation's pairs do not all
    shift by exactly the same amount (which would leave t with no spread to measure)."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    smiles, ids, activity = [], [], []
    for name, group in SUBSTITUENTS.items():
        for extra, shift, weight in (("", 0.0, 1.0), ("F", 0.2, 1.3)):
            smiles.append(f"c1cc({group})c({extra})cc1C(=O)N".replace("()", ""))
            ids.append(f"{name}/{extra or 'H'}")
            activity.append(f"{5 + EFFECT[name] * weight + shift:.2f}")
    table = Table()
    table.add_rows({"ID": ids, "SMILES": smiles, "pIC50": activity}, undoable=False)
    table.convert_column("SMILES", "structure")
    table.convert_column("pIC50", "number")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def _run(qtbot, dialog):
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=30_000)


def _panel(benzamides, qtbot, activity: str | None = None):
    dialog = benzamides.open_tool("mmp")
    dialog.min_pairs.setValue(1)
    if activity is not None:
        dialog.activity.setCurrentText(activity)
    _run(qtbot, dialog)
    return dialog.panel


def _column(panel, head: str) -> int:
    return panel.transforms.result_model.headers.index(head)


def test_transformations_are_ranked_by_largest_shift_and_by_t(benzamides, qtbot) -> None:
    from chemsuite.apps.table.tools.sar.mmp_panel import TRANSFORM_HEADS

    panel = _panel(benzamides, qtbot)
    assert panel.transforms.result_model.headers == TRANSFORM_HEADS
    assert "Max |Δ|" in TRANSFORM_HEADS and "t" in TRANSFORM_HEADS

    transform = next(
        t for t in panel.found if (t.from_group, t.to_group) == ("[*:1][H]", "Cl[*:1]")
    )
    row = next(
        r for r in range(panel.transforms.rowCount()) if panel.transforms.row_data(r) is transform
    )
    model = panel.transforms.result_model
    assert model.value(row, _column(panel, "Max |Δ|")) == pytest.approx(transform.max_abs)
    assert model.value(row, _column(panel, "t")) == pytest.approx(transform.reliability)
    # H → Cl raises activity in both series (by 1.0 and by 1.3): the largest shift of any
    # transformation here, and consistent enough in direction for a strong positive t
    assert transform.max_abs == pytest.approx(1.3)
    assert transform.reliability > 0 and math.isfinite(transform.reliability)

    # sorting by Max |Δ| puts the biggest single change on top
    panel.transforms.sortByColumn(_column(panel, "Max |Δ|"), Qt.SortOrder.DescendingOrder)
    top = panel.transforms.row_data(0)
    assert top.max_abs == pytest.approx(max(t.max_abs for t in panel.found))


def test_each_pair_shows_the_size_of_its_shift(benzamides, qtbot) -> None:
    panel = _panel(benzamides, qtbot)
    transform = next(
        t for t in panel.found if (t.from_group, t.to_group) == ("[*:1][H]", "Cl[*:1]")
    )
    row = next(
        r for r in range(panel.transforms.rowCount()) if panel.transforms.row_data(r) is transform
    )
    panel.transforms.selectRow(row)
    heads = panel.pairs.result_model.headers
    assert heads[-1] == "|Δ|"
    model = panel.pairs.result_model
    for r in range(panel.pairs.rowCount()):
        delta = model.value(r, heads.index("Δ"))
        assert model.value(r, heads.index("|Δ|")) == pytest.approx(abs(delta))


def test_without_an_activity_column_the_shift_columns_are_hidden(benzamides, qtbot) -> None:
    from chemsuite.apps.table.tools.sar.mmp_panel import NO_ACTIVITY, TRANSFORM_DELTAS

    panel = _panel(benzamides, qtbot, activity=NO_ACTIVITY)
    assert all(panel.transforms.isColumnHidden(c) for c in TRANSFORM_DELTAS)
    assert not panel.transforms.isColumnHidden(2)  # Pairs still counts
    assert math.isnan(panel.found[0].max_abs)

    # choosing a transformation refills both tables: the columns stay hidden
    panel.transforms.selectRow(0)
    assert all(panel.transforms.isColumnHidden(c) for c in TRANSFORM_DELTAS)
    assert all(panel.pairs.isColumnHidden(c) for c in (2, 3, 4, 5))
    assert not panel.strip.isVisible()


def test_the_panes_buttons_and_options_are_on_its_title_bar(benzamides, qtbot) -> None:
    panel = _panel(benzamides, qtbot)
    assert panel.toolbar is not None and panel.toolbar.isEnabled()
    titles = [a.text() for a in panel.toolbar.actions() if a.text()]
    assert titles == ["Select Compounds", "Copy Transformations"]
    assert all(not a.icon().isNull() for a in panel.toolbar.actions() if a.text())
    # Current Compound is a view setting now: it lives in the gear popup
    assert panel.options is not None and panel.current_only.parent() is panel.options
    assert "Pairs" in panel.transforms.copy_text()

    # the toggle still filters to the current compound
    panel.current_only.setChecked(True)
    assert panel.transforms.rowCount() <= len(panel.found)
    panel.current_only.setChecked(False)
    assert panel.transforms.rowCount() == len(panel.found)


def test_the_pane_can_be_renamed_and_keeps_the_name(benzamides, qtbot) -> None:
    from chemsuite.apps.table.tools.sar.mmp_panel import MmpPanel

    panel = _panel(benzamides, qtbot)
    assert MmpPanel.renamable and panel.title() == "Matched Pairs: pIC50"
    panel.set_custom_title("  Chlorine walk  ")
    assert panel.title() == "Chlorine walk" and panel.state()["title"] == "Chlorine walk"
    panel.set_custom_title("")  # back to the automatic title
    assert panel.title() == "Matched Pairs: pIC50" and panel.state()["title"] is None
