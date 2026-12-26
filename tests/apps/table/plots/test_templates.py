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
"""The Template menu of a plot's settings."""

from __future__ import annotations

import pytest

from chemsuite.apps.table.plotdata.templates import Template
from tests.gui import gui

pytestmark = gui


@pytest.fixture
def panel(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "Group": ["g", "h", "g", "h", "g", "h"],
            "X": ["1", "1", "2", "2", "4", "4"],
            "P": ["5", "6", "6", "7", "8", "9"],
            "Sol": ["10", "20", "100", "200", "1000", "1010"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    window.resize(1200, 800)
    window.show()
    panel = window.open_tool("scatter")
    panel.set_spec(x="X", y="P")
    return panel


LINES = [
    {"axis": "x", "low": 2.0, "high": None, "note": "", "color": "red"},
    {"axis": "y", "low": 7.0, "high": None, "note": "Potent", "color": "green"},
]
LOOK = {
    "kind": "scatter",
    "x": "X",
    "y": "P",
    "color": "Group",
    "x_label": "Dose",
    "y_label": "Effect",
    "log_x": True,
    "legend": False,
    "background": [250, 240, 230],
    "axes": {
        "x": {"low": 1.0, "high": 10.0, "reverse": False, "numbers": "auto"},
        "y": {"low": 4.0, "high": 10.0, "reverse": True, "numbers": "2"},
    },
    "references": LINES,
}


def typed(monkeypatch, *answers) -> None:
    """Answer the next questions with *answers*."""
    from chemsuite.apps.table.plots import template_button

    waiting = list(answers)
    for question in ("text", "choose"):
        monkeypatch.setattr(template_button.ask, question, lambda *_a, **_k: waiting.pop(0))


def titles(panel) -> list[str]:
    button = panel.controls.template
    button.fill()
    return [a.text() for a in button.menu().actions() if not a.isSeparator()]


def pick(panel, title: str) -> None:
    button = panel.controls.template
    button.fill()
    next(a for a in button.menu().actions() if a.text() == title).trigger()


def apply(panel, **settings) -> dict:
    from chemsuite.apps.table.plots.template_button import apply_settings

    apply_settings(panel.controls, settings)
    return panel.controls.state()


def test_a_plot_is_made_again_from_its_template(panel, window, monkeypatch) -> None:
    panel.set_spec(**LOOK)
    before = panel.controls.state()
    typed(monkeypatch, "R&D")
    panel.controls.template.save()
    other = window.open_tool("histogram")
    other.custom_title = "Mine"
    assert titles(other)[0] == "R&&D"
    pick(other, "R&&D")
    assert other.controls.state() == before
    assert other.custom_title == "Mine"
    assert other.references.items and other.plot.getViewBox().yInverted()


def test_the_menu_saves_replaces_renames_and_deletes(panel, monkeypatch) -> None:
    from chemsuite.apps.table.plots.template_button import template_folder

    fixed = ["Save as Template…", "Rename…", "Delete…"]
    assert titles(panel) == fixed
    assert not panel.controls.template.menu().actions()[-1].isEnabled()
    typed(monkeypatch, "One", "ONE", None, "ONE", "Two", "Two")
    button = panel.controls.template
    button.save()
    panel.set_spec(legend=False)
    button.save()  # the same name in another case: replaced
    (only,) = template_folder().templates().values()
    assert only.name == "ONE" and only.settings["legend"] is False
    assert "gtm_map" not in only.settings and "camera" not in only.settings
    button.save()  # canceled
    button.rename()
    assert titles(panel) == ["Two", *fixed]
    button.delete()
    assert titles(panel) == fixed


def test_without_its_x_column_the_plot_keeps_its_own(panel) -> None:
    own = {"low": 0.0, "high": 2000.0, "reverse": False, "numbers": "0"}
    line = {"axis": "x", "low": 100.0, "high": None, "note": "Mine", "color": "blue"}
    panel.set_spec(x="Sol", x_label="Solubility", axes={"x": own}, references=[line])
    x_before = panel.controls.state()["axes"]["x"]
    state = apply(panel, **{**LOOK, "x": "Gone"})
    assert (state["x"], state["x_label"], state["log_x"]) == ("Sol", "Solubility", False)
    assert state["axes"]["x"] == x_before == own
    assert (state["y"], state["y_label"], state["color"]) == ("P", "Effect", "Group")
    assert state["axes"]["y"] == LOOK["axes"]["y"]
    assert [(r["axis"], r["low"]) for r in state["references"]] == [("x", 100), ("y", 7)]
    assert state["legend"] is False and state["background"] == [250, 240, 230]


def test_a_text_column_of_the_name_does_not_count(panel) -> None:
    state = apply(panel, **{**LOOK, "x": "Group"})
    assert state["x"] == "X" and state["x_label"] == ""


def test_several_columns(panel) -> None:
    line = {"kind": "line", "x": "X", "y": "P"}
    state = apply(panel, **line, more_y=["Gone", "Sol"], right_y=[], right_label="")
    assert state["more_y"] == ["Sol"]  # those the table has
    state = apply(panel, **line, more_y=["Gone"], right_y=["Lost"], right_label="Other")
    assert state["more_y"] == ["Sol"] and state["right_y"] == []  # none: the plot's own
    assert state["right_label"] == ""
    state = apply(panel, **line, more_y=["Gone"], right_y=["Sol"], right_label="mg/L")
    assert state["more_y"] == [] and state["right_y"] == ["Sol"]  # never on both axes
    assert state["right_label"] == "mg/L"
    assert apply(panel, **line, right_y=[])["right_y"] == []


def test_replicates_and_error_columns(panel) -> None:
    panel.set_spec(error_bars="sd", replicates="Group", error_column="Sol")
    state = apply(panel, error_bars="sem", replicates="Gone", error_column="Lost")
    assert (state["error_bars"], state["replicates"]) == ("sem", "Group")
    assert state["error_column"] == "Sol"
    assert apply(panel, replicates=None)["replicates"] is None


def test_an_unknown_kind_and_setting_are_ignored(panel) -> None:
    state = apply(panel, kind="from the future", wings=2, legend=False)
    assert state["kind"] == "scatter" and state["legend"] is False


def test_a_folder_that_cannot_be_written_is_said(panel, monkeypatch, tmp_path) -> None:
    from chemsuite.apps.table.plots import template_button

    (tmp_path / "config").mkdir(exist_ok=True)
    (tmp_path / "config" / "plot_templates").write_text("in the way")
    said = []
    monkeypatch.setattr(template_button.ask, "tell", lambda _p, _t, text, **_k: said.append(text))
    typed(monkeypatch, "One")
    panel.controls.template.save()
    assert said == ["The template could not be saved."]


def test_a_name_with_no_settings_changes_nothing(panel) -> None:
    before = panel.controls.state()
    assert apply(panel, **Template("Empty", {}).settings) == before
