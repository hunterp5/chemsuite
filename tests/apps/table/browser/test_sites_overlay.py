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
"""The Browser's sites-of-metabolism overlay: what it scores, marks and remembers."""

from __future__ import annotations

import json

import pytest
from rdkit import Chem

from tests.gui import gui

pytestmark = gui

#: Testosterone, paracetamol, and a row with nothing in its structure cell.
SMILES = ["CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O", "CC(=O)Nc1ccc(O)cc1", ""]


@pytest.fixture
def drugs(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows({"ID": ["Testosterone", "Paracetamol", "Blank"], "SMILES": SMILES},
                   undoable=False)  # fmt: skip
    table.convert_column("SMILES", "structure")
    table.history.mark_clean()
    window._install(Workspace(table))
    window.resize(1000, 700)
    window.show()
    return window


def _browser(host, oid: int = 1):
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.browser.tool import open_viewer

    panel = open_viewer(ToolContext(host), "2d", at=oid)
    panel.refresh()
    return panel


def _names(panel) -> list[str]:
    model = panel.sites.list.result_model
    return [model.value(row, 0) for row in range(model.rowCount())]


def _scores(panel) -> list[float]:
    model = panel.sites.list.result_model
    return [model.value(row, 1) for row in range(model.rowCount())]


def test_the_overlay_is_off_until_it_is_asked_for(drugs) -> None:
    panel = _browser(drugs)
    assert not panel.sites.on
    assert not panel.sites.list.isVisible()
    assert panel.sites.list.rowCount() == 0
    assert not panel.depiction.marks  # the drawing is the plain structure


def test_every_atom_is_ranked_for_the_isoform_and_the_best_marked(drugs) -> None:
    from chemsuite.apps.table.metabolism.sites import predict_sites

    panel = _browser(drugs)
    panel.sites.action.setChecked(True)
    mol = Chem.MolFromSmiles(SMILES[0])
    expected = predict_sites(mol, ("3A4",))["3A4"]

    assert panel.sites.on and panel.sites.list.isVisible()
    assert len(_names(panel)) == mol.GetNumAtoms()  # every heavy atom, not the top three
    assert _names(panel)[0] == f"C{expected[0].atom}"  # named as the tool's columns name it
    assert _scores(panel) == sorted(_scores(panel), reverse=True)  # best first
    assert _scores(panel)[0] == pytest.approx(expected[0].score, abs=5e-4)

    marked = dict(panel.depiction.marks.scores)
    assert expected[0].atom in marked  # the best atom is marked on the drawing
    assert panel.depiction.marks.notes[expected[0].atom] == f"C{expected[0].atom}"
    assert len(marked) <= 5  # and not every atom of the list


def test_a_weak_second_site_is_not_marked_beside_a_strong_first(drugs) -> None:
    """Testosterone's best 3A4 atom scores fifteen times the next: marking five would say
    there are five sites."""
    panel = _browser(drugs)
    panel.sites.action.setChecked(True)
    scores = _scores(panel)
    assert scores[1] < scores[0] * 0.1
    assert len(panel.depiction.marks.scores) == 1


def test_switching_isoform_reranks_without_scoring_the_molecule_again(drugs, monkeypatch) -> None:
    from chemsuite.apps.table.browser import metabolism

    runs: list[int] = []
    real = metabolism.SitesBar._score
    monkeypatch.setattr(
        metabolism.SitesBar,
        "_score",
        staticmethod(lambda mol: (runs.append(1), real(mol))[1]),
    )
    panel = _browser(drugs)
    panel.sites.action.setChecked(True)
    first = _scores(panel)
    assert len(runs) == 1

    panel.sites.isoform.setCurrentIndex(panel.sites.isoform.findData("2D6"))
    assert panel.sites.isoform_name() == "2D6"
    assert len(runs) == 1, "the nine isoforms are scored in one pass and kept"
    assert _scores(panel) != first


def test_picking_an_atom_in_the_list_emphasizes_it_among_the_marks(drugs) -> None:
    panel = _browser(drugs)
    panel.sites.action.setChecked(True)
    [(best, _)] = panel.depiction.marks.scores
    assert panel.depiction.marks.emphasis == -1
    row = 4  # an atom well down the ranking, which would not be marked on its own
    atom = panel.sites.list.row_data(row)
    panel.sites.list.selectRow(row)
    assert panel.sites.picked_atom() == atom
    assert [a for a, _ in panel.depiction.marks.scores] == [best, atom]  # the best stays
    assert panel.depiction.marks.notes[atom] == _names(panel)[row]
    assert panel.depiction.marks.emphasis == atom

    panel.sites.list.selectRow(0)  # the best atom itself: brought forward, not added twice
    assert [a for a, _ in panel.depiction.marks.scores] == [best]
    assert panel.depiction.marks.emphasis == best

    panel.sites.list.clearSelection()
    assert panel.depiction.marks.emphasis == -1


def test_a_row_with_no_structure_empties_the_list_rather_than_failing(drugs) -> None:
    panel = _browser(drugs)
    panel.sites.action.setChecked(True)
    assert _names(panel)
    panel.go(2)  # the blank cell
    assert panel.oid == 3
    assert _names(panel) == []
    assert not panel.depiction.marks


def test_the_overlay_is_saved_with_the_document_and_comes_back(drugs) -> None:
    panel = _browser(drugs)
    panel.sites.action.setChecked(True)
    panel.sites.isoform.setCurrentIndex(panel.sites.isoform.findData("2C9"))
    state = json.loads(json.dumps(panel.state()))
    assert state["sites"] is True and state["isoform"] == "2C9"

    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.browser.tool import open_viewer

    again = open_viewer(ToolContext(drugs), "2d", state)  # a second viewer, as on reopening
    assert again is not panel
    assert again.sites.on and again.sites.isoform_name() == "2C9"
    assert again.sites.list.isVisible() and _names(again)
    assert again.state() == state


def test_editing_the_structures_drops_the_scores_kept_for_them(drugs) -> None:
    panel = _browser(drugs)
    panel.sites.action.setChecked(True)
    before = _scores(panel)[0]
    oid = int(drugs.workspace.table.oids[0])
    drugs.workspace.table.set_cells("SMILES", [oid], ["Cn1cnc2c1c(=O)n(C)c(=O)n2C"])
    panel.refresh()
    assert _scores(panel)[0] != before, "the row is scored again from the structure it holds now"


def test_the_overlay_is_there_in_2d_only_and_comes_back(drugs, monkeypatch) -> None:
    from chemsuite.apps.table.browser.panel import StructureViewer

    monkeypatch.setattr(StructureViewer, "_failed", lambda self: None)  # offscreen: no GPU
    panel = _browser(drugs)
    panel.sites.action.setChecked(True)
    panel.set_mode("3d")
    assert panel.mode == "3d"
    assert not panel.sites.action.isVisible() and not panel.sites._isoform_action.isVisible()
    assert not panel.sites.on and panel.sites.list.isHidden()
    assert panel.state()["sites"] is True  # saved as it was left
    panel.set_mode("2d")
    assert panel.sites.action.isVisible() and panel.sites.on
    assert not panel.sites.list.isHidden() and panel.depiction.marks
