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
def test_it_writes_a_class_and_a_class_set_for_herg(chem, qtbot) -> None:
    """hERG is a classification too, split at 10 µM, so it writes a label and not a pIC50."""
    table = chem.workspace.table
    dialog = chem.open_tool("predict_admet")
    for endpoint_id, box in dialog.endpoints.items():
        box.setChecked(endpoint_id == "herg")
    dialog.outputs["domain"].setChecked(True)
    dialog.run()
    qtbot.waitUntil(lambda: "hERG Predicted" in table.column_names, timeout=120_000)

    assert [name for name in table.column_names if name.startswith("hERG")] == [
        "hERG Predicted",
        "hERG Confidence",
        "hERG Possible",
        "hERG Distance",
        "hERG In Domain",
    ]
    assert not [name for name in table.column_names if name.startswith("HLM Clearance")]

    terfenadine, metformin, _verapamil, blank = (int(oid) for oid in table.oids)
    for oid in (terfenadine, metformin):
        assert table.cell("hERG Predicted", oid) in {"Clear", "Blocker"}
    assert table.cell("hERG Predicted", blank) == ""

    # the call hERG is known for: terfenadine was withdrawn over this channel, metformin does
    # not touch it. This is the model's sanity check, not its evaluation.
    assert table.cell("hERG Predicted", terfenadine) == "Blocker"
    assert table.cell("hERG Predicted", metformin) == "Clear"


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
    assert names_for("hERG", ["prediction", "interval"], "classification") == [
        "hERG Predicted",
        "hERG Confidence",
        "hERG Possible",
    ]
    # a regression endpoint would write an interval instead; nothing ADMET ships is one today
    assert names_for("Papp", ["prediction", "interval"], "regression") == [
        "Papp Predicted",
        "Papp Low",
        "Papp High",
    ]


def test_the_interval_row_is_called_confidence_when_every_endpoint_is_a_class() -> None:
    """One checkbox covers two shapes of answer, so its label follows the endpoints.

    ADMET's are both classes, so "Interval" would name a column it never writes; permeability's
    are both regressions and keep it.
    """
    from chemsuite.admet import ENDPOINTS as ADMET
    from chemsuite.permeability import ENDPOINTS as PERMEABILITY
    from chemsuite.tools.qsar.endpoint_dialog import interval_label

    assert interval_label(ADMET)[0] == "Confidence"
    assert interval_label(PERMEABILITY)[0] == "Interval"
    # a mixed package keeps the regression wording, which is the one that needs the warning
    assert interval_label(ADMET + PERMEABILITY)[0] == "Interval"


@installed
def test_the_dialog_offers_confidence_rather_than_interval(chem) -> None:
    dialog = chem.open_tool("predict_admet")
    assert dialog.outputs["interval"].text() == "Confidence"
