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

"""Chemistry ▸ Calculate ▸ ADMET: the dialog and the columns it writes."""

from __future__ import annotations

import pytest

from chemsuite.admet import ENDPOINTS
from chemsuite.admet import models as shipped
from tests.gui import gui

pytestmark = gui

#: terfenadine (the textbook hERG blocker, withdrawn for it), metformin (small, polar, no
#: block and not cleared by microsomes), verapamil (a blocker and rapidly cleared), and a blank
SMILES = [
    "CC(C)(C)c1ccc(cc1)C(O)CCCN1CCC(CC1)C(O)(c1ccccc1)c1ccccc1",
    "CN(C)C(=N)NC(N)=N",
    "COc1ccc(CCN(C)CCCC(C#N)(C(C)C)c2ccc(OC)c(OC)c2)cc1OC",
    "",
]

installed = pytest.mark.skipif(
    not all(shipped.installed(e) for e in ENDPOINTS),
    reason="the ADMET models are not built in this checkout",
)


@pytest.fixture
def chem(window):
    from chemsuite.app.document.main_window import Workspace
    from chemsuite.core.table import Table

    table = Table()
    table.add_rows({"ID": [f"C{i}" for i in range(len(SMILES))], "SMILES": SMILES}, undoable=False)
    table.convert_column("SMILES", "structure")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


@installed
def test_the_dialog_offers_every_endpoint_and_checks_them(chem) -> None:
    dialog = chem.open_tool("predict_admet")
    assert dialog.primary.text() == "Predict for 4 Rows"
    assert set(dialog.endpoints) == {"herg", "hlm_clint"}
    assert [e.id for e in dialog.chosen_endpoints()] == ["herg", "hlm_clint"]
    assert dialog.chosen() == ["prediction", "interval"]


@installed
def test_a_run_needs_an_endpoint(chem) -> None:
    dialog = chem.open_tool("predict_admet")
    for box in dialog.endpoints.values():
        box.setChecked(False)
    assert "at least one endpoint" in dialog.status.text()
    assert not dialog.primary.isEnabled()


def test_the_dialog_says_so_when_no_model_is_installed(chem, monkeypatch) -> None:
    monkeypatch.setattr(shipped, "installed", lambda _endpoint: False)
    dialog = chem.open_tool("predict_admet")
    assert "No ADMET model is installed" in dialog.status.text()
    assert not dialog.primary.isEnabled()
    # nothing to choose from, and nothing offered as checked
    assert not dialog.chosen_endpoints()


@installed
def test_the_dialog_shows_no_helper_text(chem) -> None:
    """The kit's rule: the only text a dialog shows is a problem that blocks running."""
    dialog = chem.open_tool("predict_admet")
    assert not dialog.status.text().strip()


@installed
def test_it_writes_a_pic50_with_an_interval_for_herg(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("predict_admet")
    for endpoint_id, box in dialog.endpoints.items():
        box.setChecked(endpoint_id == "herg")
    dialog.outputs["domain"].setChecked(True)
    dialog.run()
    qtbot.waitUntil(lambda: "hERG pIC50 Predicted" in table.column_names, timeout=120_000)

    assert [name for name in table.column_names if name.startswith("hERG pIC50")] == [
        "hERG pIC50 Predicted",
        "hERG pIC50 Low",
        "hERG pIC50 High",
        "hERG pIC50 Distance",
        "hERG pIC50 In Domain",
    ]
    assert not [name for name in table.column_names if name.startswith("HLM Clearance")]

    terfenadine, metformin, _verapamil, blank = (int(oid) for oid in table.oids)
    # the interval brackets the prediction, and a blank row gets nothing
    for oid in (terfenadine, metformin):
        low = float(table.cell("hERG pIC50 Low", oid))
        high = float(table.cell("hERG pIC50 High", oid))
        assert low <= float(table.cell("hERG pIC50 Predicted", oid)) <= high
    assert table.cell("hERG pIC50 Predicted", blank) == ""

    # the ordering hERG is known for: terfenadine was withdrawn over this channel, metformin
    # does not touch it. This is the model's sanity check, not its evaluation.
    assert float(table.cell("hERG pIC50 Predicted", terfenadine)) > float(
        table.cell("hERG pIC50 Predicted", metformin)
    )


@installed
def test_it_writes_a_class_and_a_class_set_for_clearance(chem, qtbot) -> None:
    """Clearance is a classification, so its columns are a label, a confidence and the set of
    classes the model will not rule out — not a number with an interval."""
    table = chem.workspace.table
    dialog = chem.open_tool("predict_admet")
    for endpoint_id, box in dialog.endpoints.items():
        box.setChecked(endpoint_id == "hlm_clint")
    dialog.run()
    qtbot.waitUntil(lambda: "HLM Clearance Predicted" in table.column_names, timeout=120_000)

    assert [name for name in table.column_names if name.startswith("HLM Clearance")] == [
        "HLM Clearance Predicted",
        "HLM Clearance Confidence",
        "HLM Clearance Possible",
    ]
    terfenadine, _metformin, _verapamil, blank = (int(oid) for oid in table.oids)
    assert table.cell("HLM Clearance Predicted", terfenadine) in {"Stable", "Cleared"}
    assert table.cell("HLM Clearance Predicted", blank) == ""


def test_the_column_contract_for_each_task_is_pinned() -> None:
    """What each endpoint's task means for the columns written, so a change to either shows up
    here rather than in a user's table."""
    from chemsuite.tools.qsar.columns import names_for

    assert names_for("HLM Clearance", ["prediction", "interval"], "classification") == [
        "HLM Clearance Predicted",
        "HLM Clearance Confidence",
        "HLM Clearance Possible",
    ]
    assert names_for("hERG pIC50", ["prediction", "interval"], "regression") == [
        "hERG pIC50 Predicted",
        "hERG pIC50 Low",
        "hERG pIC50 High",
    ]
