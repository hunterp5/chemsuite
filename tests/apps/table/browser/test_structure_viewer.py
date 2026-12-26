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
"""The 3D Viewer panel: what it draws for the selection, conformers, measuring, saving."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDockWidget
from rdkit import Chem
from rdkit.Chem import AllChem

from tests.gui import gui

pytestmark = gui

ROOT = Path(__file__).parents[4]


@pytest.fixture(autouse=True)
def gpu(monkeypatch):
    """The offscreen platform has no GPU drawing, so the 3D view would report it and the
    viewer fall back to 2D; the tests act as if drawing works (the 3D scene is built all the
    same) and call the real handler when testing the fallback."""
    from chemsuite.apps.table.browser.panel import StructureViewer

    real = StructureViewer._failed
    monkeypatch.setattr(StructureViewer, "_failed", lambda self, *_: None)
    return real


def _conformers(smiles: str, count: int) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, count, randomSeed=7)
    return mol


@pytest.fixture
def chem(window):
    """Rows A (butanol, 3 conformers), B (benzene, 1 conformer) and C (piperidine, 2D only)."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.core.mols import mol_to_blob

    table = Table()
    smiles = ["CCCCO", "c1ccccc1", "C1CCNCC1"]
    table.add_rows({"ID": ["A", "B", "C"], "SMILES": smiles}, undoable=False)
    table.convert_column("SMILES", "structure")
    mols = [_conformers("CCCCO", 3), _conformers("c1ccccc1", 1)]
    column = StructureColumn.from_parsed([mol_to_blob(m) for m in mols] + [b""], [*smiles[:2], ""])
    table.add_column("SMILES 3D", column)
    table.history.mark_clean()
    window._install(Workspace(table))
    window.resize(1000, 700)
    window.show()
    return window


ATOMS = {1: 15, 2: 12, 3: 17}  # each row's atoms, with every hydrogen


def _current(chem, oid: int) -> None:
    """Move the table's cursor to *oid*, leaving the selection alone."""
    from PySide6.QtCore import QItemSelectionModel

    model = chem.workspace.model
    chem.view.selectionModel().setCurrentIndex(
        model.index(int(model.rows_of_oids([oid])[0]), 0),
        QItemSelectionModel.SelectionFlag.NoUpdate,
    )


def _open(chem, qtbot, oid: int = 1):
    """The Browser opened in 3D (as a saved 3D view reopens), with *oid* the table's current
    row."""
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.browser.tool import open_viewer

    _current(chem, oid)
    panel = open_viewer(ToolContext(chem), "3d")
    assert panel.mode == "3d"
    _shows(panel, qtbot, oid)
    return panel


def _rows_text(panel) -> str:
    return f"{panel.position.value()} {panel.count_label.text()}"


def _shows(panel, qtbot, oid: int) -> None:
    qtbot.waitUntil(
        lambda: panel.oid == oid and len(panel.renderer.scene) == ATOMS[oid], timeout=30_000
    )


def _current_oid(chem) -> int:
    return chem.workspace.model.oid_at(chem.view.currentIndex().row())


def test_opens_on_the_current_row_in_the_3d_column(chem, qtbot) -> None:
    panel = _open(chem, qtbot, 2)
    assert panel in chem.panels
    assert panel.column_name() == "SMILES 3D"
    assert _rows_text(panel) == "2 of 3"


def test_browsing_moves_the_table_and_follows_it(chem, qtbot) -> None:
    panel = _open(chem, qtbot, 1)
    panel.go_by(1)
    assert panel.oid == 2 and _current_oid(chem) == 2
    assert chem.workspace.selection.oids == set()  # browsing never selects
    assert panel.previous_row.isEnabled() and panel.next_row.isEnabled()
    _current(chem, 1)  # moved in the table
    assert panel.oid == 1 and not panel.previous_row.isEnabled()


def test_browse_selected_and_visible(chem, qtbot) -> None:
    from chemsuite.apps.table.model.table.filters import OidFilter

    table = chem.workspace.table
    panel = _open(chem, qtbot, 1)
    assert panel.browsed.tolist() == [1, 2, 3]  # Browse Visible, nothing hidden
    chem.workspace.selection.set([1, 2], "test")
    panel.browse_selected.setChecked(True)
    qtbot.waitUntil(lambda: panel.browsed.tolist() == [1, 2], timeout=5_000)
    table.set_filter("test", OidFilter([1, 3]))  # row 2 hidden
    qtbot.waitUntil(lambda: panel.browsed.tolist() == [1], timeout=5_000)
    panel.browse_visible.setChecked(False)  # the hidden selected row too
    qtbot.waitUntil(lambda: panel.browsed.tolist() == [1, 2], timeout=5_000)
    panel.browse_selected.setChecked(False)  # every row
    qtbot.waitUntil(lambda: panel.browsed.tolist() == [1, 2, 3], timeout=5_000)
    before = chem.view.currentIndex()
    panel.go(1)
    _shows(panel, qtbot, 2)  # a hidden row can be viewed; the table's cursor stays
    assert chem.view.currentIndex() == before
    # In the table's sort order.
    table.set_sort([("ID", False)])
    qtbot.waitUntil(lambda: panel.browsed.tolist() == [3, 2, 1], timeout=5_000)
    assert panel.oid == 2 and _rows_text(panel) == "2 of 3"


def test_opens_on_the_selection(chem, qtbot) -> None:
    chem.workspace.selection.set([1, 3], "test")
    panel = _open(chem, qtbot, 1)
    assert panel.browse_selected.isChecked() and panel.browsed.tolist() == [1, 3]


def test_one_selected_row_browses_every_row(chem, qtbot) -> None:
    chem.workspace.selection.set([1], "test")  # a click selects one row: not a picked set
    panel = _open(chem, qtbot, 1)
    assert not panel.browse_selected.isChecked() and panel.browsed.tolist() == [1, 2, 3]


def test_deselecting_the_row_shown_moves_on(chem, qtbot) -> None:
    from PySide6.QtCore import Qt

    chem.workspace.selection.set([1, 2], "test")
    panel = _open(chem, qtbot, 1)
    panel.browse_selected.setChecked(True)
    qtbot.waitUntil(lambda: panel.browsed.tolist() == [1, 2], timeout=5_000)
    panel._clicked(0, Qt.KeyboardModifier.ControlModifier)  # Ctrl-click: deselect row 1
    assert chem.workspace.selection.oids == {2}
    _shows(panel, qtbot, 2)
    assert _rows_text(panel) == "1 of 1"


def test_conformer_stepper_and_overlay(chem, qtbot) -> None:
    panel = _open(chem, qtbot, 1)
    first = panel.renderer.scene.positions.copy()
    assert panel.conformers.counter.text() == "1 / 3"
    assert not panel.conformers.previous.isEnabled() and panel.conformers.next.isEnabled()
    panel.step(1)
    assert panel.conformers.counter.text() == "2 / 3"
    assert (panel.renderer.scene.positions != first).any()
    panel.step(10)
    assert panel.conformers.counter.text() == "3 / 3" and not panel.conformers.next.isEnabled()
    panel.go_by(1)  # another row starts at its first conformer
    _shows(panel, qtbot, 2)
    assert panel.conformer == 0 and not panel.conformers.next.isVisible()  # one: no stepper
    panel.go_by(-1)
    _shows(panel, qtbot, 1)
    panel.overlay_action.setChecked(True)
    qtbot.waitUntil(lambda: panel.conformers.counter.text() == "3 Conformers", timeout=5_000)
    # every conformer, hydrogens only on the oxygen: 5 heavy atoms + 1 H, three times
    assert len(panel.renderer.scene) == 18
    assert not panel.conformers.previous.isEnabled() and not panel.conformers.next.isEnabled()


def _with_energies(chem) -> None:
    """Row A's butanol again in "Energies 3D", its conformers carrying energies."""
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.chem.conformers import energies
    from chemsuite.core.mols import mol_to_blob

    mol = _conformers("CCCCO", 3)
    energies.annotate(mol, [-5.0, -4.0, -2.5], "MMFF94")
    blobs = [mol_to_blob(mol), b"", b""]
    table = chem.workspace.table
    table.add_column("Energies 3D", StructureColumn.from_parsed(blobs, ["CCCCO", "", ""]))


def test_the_conformer_list_follows_the_view_both_ways(chem, qtbot) -> None:
    _with_energies(chem)
    panel = _open(chem, qtbot, 1)
    bar, listing = panel.conformers, panel.conformers.list
    assert not listing.isVisible()  # the first column's conformers carry no energies
    assert bar.counter.text() == "1 / 3"
    panel.column.setCurrentText("Energies 3D")
    qtbot.waitUntil(listing.isVisible, timeout=5_000)
    assert listing.rowCount() == 3
    texts = [[listing.item(r, c).text() for c in range(4)] for r in range(3)]
    assert [t[0] for t in texts] == ["1", "2", "3"] and texts[1][1] == "1.00"
    assert texts[2][3] == "-2.50"
    assert sum(float(t[2]) for t in texts) == pytest.approx(100, abs=0.2)
    assert "MMFF94" in listing.horizontalHeaderItem(1).toolTip()
    # each conformer's torsion strain, as the engine grades it one conformer at a time
    from chemsuite.chem.torsions.library import shipped
    from chemsuite.chem.torsions.score import score, strain

    mol = _conformers("CCCCO", 3)
    graded = [strain(score(mol, shipped(), c.GetId())) for c in mol.GetConformers()]
    assert [listing.item(r, 4).text() for r in range(3)] == [f"{s:.2f}" for s in graded]
    assert "not an energy" in listing.horizontalHeaderItem(4).toolTip().lower()
    assert bar.counter.text() == "1 / 3   ΔE +0.00"
    panel.step(2)  # the view moves the list's highlight
    assert [i.row() for i in listing.selectionModel().selectedRows()] == [2]
    assert bar.counter.text() == "3 / 3   ΔE +2.50"
    listing.selectRow(1)  # the list moves the view
    assert panel.conformer == 1 and bar.chosen == ()
    qtbot.waitUntil(lambda: bar.counter.text() == "2 / 3   ΔE +1.00", timeout=5_000)
    listing.selectAll()  # several: overlaid, as thin sticks without carbon hydrogens
    qtbot.waitUntil(lambda: len(panel.renderer.scene) == 18, timeout=5_000)
    assert bar.chosen == (0, 1, 2) and bar.counter.text() == "3 of 3 Conformers"
    listing.sortItems(1, Qt.SortOrder.DescendingOrder)  # sorting only reorders the lines
    assert listing.item(0, 0).text() == "3"
    state = json.loads(json.dumps(panel.state()))
    assert state["chosen"] == [0, 1, 2] and state["energies"] is True
    panel.step(-1)  # stepping goes back to one conformer
    assert bar.chosen == () and panel.conformer == 0
    bar.energies.setChecked(False)
    qtbot.waitUntil(lambda: not listing.isVisible(), timeout=5_000)
    bar.energies.setChecked(True)
    panel.go_by(1)  # another row (blank here): no list
    qtbot.waitUntil(lambda: panel.oid == 2 and not listing.isVisible(), timeout=5_000)


def test_a_column_of_the_conformer_list_can_be_hidden_and_stays_hidden(
    chem, qtbot, tmp_path
) -> None:
    from chemsuite.apps.table.browser.conformer_list import HEADERS
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    _with_energies(chem)
    panel = _open(chem, qtbot, 1)
    listing = panel.conformers.list
    energy = HEADERS.index("Energy (kcal/mol)")
    assert not any(listing.isColumnHidden(at) for at in range(len(HEADERS)))  # all, at first
    actions = {action.text(): action for action in listing.columns_menu().actions()}
    assert list(actions) == list(HEADERS[1:]), "the number is what a line is known by"
    actions["Energy (kcal/mol)"].trigger()
    assert listing.isColumnHidden(energy)
    path = tmp_path / "hidden.csd"
    assert chem._save_to(path)
    chem._install(Workspace(Table()))
    chem.open_path(path)
    qtbot.waitUntil(lambda: chem.workspace.path == path, timeout=10_000)
    (reopened,) = [p for p in chem.panels if getattr(p, "tool_id", None) == "viewer"]
    listing = reopened.conformers.list
    assert [at for at in range(len(HEADERS)) if listing.isColumnHidden(at)] == [energy]
    {a.text(): a for a in listing.columns_menu().actions()}["Energy (kcal/mol)"].trigger()
    assert not listing.isColumnHidden(energy)


def test_the_browser_s_own_quick_conformer_has_no_energies() -> None:
    from chemsuite.apps.table.browser.scene3d import make_3d
    from chemsuite.chem.conformers import energies

    made = make_3d({1: Chem.MolFromSmiles("CCCCO")})[1]
    assert made is not None and energies.rows(made) == []


def test_overlay_rows_draws_every_browsed_row_with_3d(chem, qtbot) -> None:
    """Thin sticks, hydrogens only on the oxygen: benzene's 6 atoms, butanol's 5 + 1 at its
    shown conformer (all 3 with Overlay too); piperidine has only 2D and is not embedded."""
    panel = _open(chem, qtbot, 2)
    panel.rows_action.setChecked(True)
    qtbot.waitUntil(lambda: panel._atom_rows.tolist() == [2] * 6 + [1] * 6, timeout=5_000)
    assert len(panel.renderer.scene) == 6 + 6
    assert panel.rows() == [2, 1, 3] and ("SMILES 3D", 3) not in panel._made
    panel._clicked(6, Qt.KeyboardModifier.ControlModifier)  # butanol's first atom: row 1
    assert chem.workspace.selection.oids == {1}
    panel.overlay_action.setChecked(True)
    qtbot.waitUntil(lambda: len(panel.renderer.scene) == 6 + 3 * 6, timeout=5_000)
    assert panel.state()["overlay_rows"] is True
    panel.rows_action.setChecked(False)
    panel.overlay_action.setChecked(False)
    _shows(panel, qtbot, 2)


def test_keys_step_rows_and_conformers(chem, qtbot) -> None:
    from PySide6.QtCore import Qt

    panel = _open(chem, qtbot, 1)
    qtbot.keyClick(panel, Qt.Key.Key_Down)
    assert panel.conformer == 1
    qtbot.keyClick(panel, Qt.Key.Key_End)
    assert panel.oid == 3
    qtbot.keyClick(panel, Qt.Key.Key_Left)
    assert panel.oid == 2
    qtbot.keyClick(panel, Qt.Key.Key_Home)
    assert panel.oid == 1 and panel.conformer == 0


def test_measuring_marks_atoms(chem, qtbot) -> None:
    from rdkit.Chem import rdMolTransforms

    panel = _open(chem, qtbot, 1)
    panel.set_measuring(True)
    panel._clicked(0, None)
    panel._clicked(1, None)
    distance = rdMolTransforms.GetBondLength(_conformers("CCCCO", 3).GetConformer(0), 0, 1)
    assert panel.measurement() == f"{distance:.2f} Å"
    panel._clicked(2, None)
    assert panel.measurement().endswith("°")
    panel.set_measuring(False)
    assert panel.measurement() == ""


def test_a_2d_row_is_made_3d_in_the_background(chem, qtbot) -> None:
    panel = _open(chem, qtbot, 1)
    panel.column.setCurrentText("SMILES")  # 2D only
    panel.go(2)
    _shows(panel, qtbot, 3)
    spread = panel.renderer.scene.positions.std(axis=0)
    assert spread.min() > 0.3  # a chair, not the flat 2D drawing
    _assert_fitted(panel)  # fitted when its 3D structure arrived, not while it was empty


def _assert_fitted(panel) -> None:
    renderer = panel.renderer
    scene, camera = renderer.scene, renderer.camera
    width, height = renderer.width(), renderer.height()
    xy, depth = camera.project(scene.positions, width, height)
    size = scene.radii * np.array([camera.pixels_per_unit(d, height) for d in depth])
    lo, hi = (xy - size[:, None]).min(axis=0), (xy + size[:, None]).max(axis=0)
    assert np.all(np.abs((lo + hi) / 2 - [width / 2, height / 2]) < 3)
    assert max((hi[0] - lo[0]) / width, (hi[1] - lo[1]) / height) > 0.9


def test_each_row_browsed_to_is_centered_and_fitted(chem, qtbot) -> None:
    panel = _open(chem, qtbot, 1)
    panel.renderer.camera.turn(120, 60)  # the user turned and zoomed
    panel.renderer.camera.zoom(3.0)
    panel.go_by(1)
    _shows(panel, qtbot, 2)
    _assert_fitted(panel)
    panel.step(0)
    panel.window().resize(1300, 700)  # wider: still fitted
    qtbot.wait(20)
    _assert_fitted(panel)


def test_state_round_trip(chem, qtbot) -> None:
    from chemsuite.apps.table.browser.scene3d import BY_ROW
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.browser.tool import open_viewer
    from chemsuite.chem.molview.geometry import SPACEFILL

    panel = _open(chem, qtbot, 1)
    panel.style_box.setCurrentIndex(panel.style_box.findData(SPACEFILL))
    panel.color.setCurrentIndex(panel.color.findData(BY_ROW))
    panel.browse_visible.setChecked(False)
    panel.step(2)
    panel.renderer.camera.turn(40, 10)
    panel.renderer.camera.zoom(1.5)
    state = json.loads(json.dumps(panel.state()))  # as saved in the document
    _current(chem, 3)
    again = open_viewer(ToolContext(chem), "2d", state)  # a second viewer, as on reopening
    assert again is not panel
    assert again.state() == state
    assert _current_oid(chem) == 1  # the saved row is the table's current row again


def test_state_survives_save_and_reopen(chem, qtbot, tmp_path) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    panel = _open(chem, qtbot, 1)
    panel.step(1)
    panel.go_by(0)
    saved = panel.state()
    path = tmp_path / "viewer.csd"
    assert chem._save_to(path)
    chem._install(Workspace(Table()))
    chem.open_path(path)
    qtbot.waitUntil(lambda: chem.workspace.path == path, timeout=10_000)
    reopened = [p for p in chem.panels if getattr(p, "tool_id", None) == "viewer"]
    assert len(reopened) == 1
    assert reopened[0].state()["conformer"] == 1
    assert reopened[0].state()["row"] == 1
    assert reopened[0].state()["camera"] == saved["camera"]
    assert reopened[0].mode == "3d"


# -- 2D (Data ▸ Browser) ------------------------------------------------------------------------


@pytest.fixture
def browser(window, qtbot):
    """Data ▸ Browser on rows A–D (D's SMILES is invalid), with a number column."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": list("ABCD"),
            "SMILES": ["CCO", "c1ccccc1", "CC(=O)O", "not a smiles"],
            "pIC50": [5.1, 6.25, 7.0, 4.5],
        },
        undoable=False,
    )
    table.convert_column("SMILES", "structure")
    window._install(Workspace(table))
    window.show()
    qtbot.waitExposed(window)
    return window.show_browser()


def ids(window, oids) -> list[str]:
    table = window.workspace.table
    return [table.cell("ID", int(o)) for o in oids]


def shown_id(viewer) -> str:
    return viewer.table.cell("ID", viewer.oid)


def test_the_browser_opens_in_2d(window, browser) -> None:
    assert browser.mode == "2d" and browser in window.panels
    assert browser.renderer is None  # 2D never makes the 3D view (or touches the GPU)
    assert not browser.depiction.pixmap().isNull()
    browser.set_mode("3d")
    assert window.show_browser() is browser and browser.mode == "3d"  # brought forward, as is


def test_a_cells_browse_opens_the_browser_at_its_row(window, browser) -> None:
    from ..grid.test_column_actions import trigger

    model = window.workspace.model
    browser.set_mode("3d")
    trigger(window.cell_menu(model.index(2, 0)), "Browse")
    assert shown_id(browser) == model.index(2, 0).data() and browser.mode == "3d"  # as it was
    window.panels[0].close()


def test_3d_made_after_the_viewer_closed_is_dropped(window, browser, monkeypatch) -> None:
    import shiboken6

    browser.set_mode("3d")
    key = (browser.column_name(), browser.oid)
    finish = []
    monkeypatch.setattr(browser, "_run", lambda _label, _work, done: finish.append(done))
    browser._made.pop(key, None)
    browser._make_3d(key[0], {key[1]: None})
    shiboken6.delete(browser)  # closed while its Make 3D structures job ran
    finish[0]({})


def test_a_cells_browse_opens_a_new_browser_in_2d(chem) -> None:
    from ..grid.test_column_actions import trigger

    model = chem.workspace.model
    trigger(chem.cell_menu(model.index(1, 0)), "Browse")
    viewer = chem.panels[-1]
    assert viewer.mode == "2d" and viewer.table.cell("ID", viewer.oid) == "B"


def test_browses_selected_rows_in_display_order(window, browser, qtbot) -> None:
    table = window.workspace.table
    window.workspace.selection.set(table.oids[[3, 0, 2]].tolist(), "test")
    table.set_sort([("ID", False)])
    browser.browse_selected.setChecked(True)
    qtbot.waitUntil(lambda: len(browser.browsed) == 3)
    assert ids(window, browser.browsed) == ["D", "C", "A"]
    browser.go(0)
    assert shown_id(browser) == "D"
    browser.go_by(1)
    assert shown_id(browser) == "C"
    # The table cursor follows, without touching the selection.
    assert window.workspace.model.oid_at(window.view.currentIndex().row()) == browser.oid
    assert len(window.workspace.selection) == 3


def test_the_row_shown_is_marked_in_the_table_not_selected(window, browser) -> None:
    model = window.workspace.model
    assert model.marked_oid == browser.oid
    browser.go(2)
    assert model.marked_oid == browser.oid and not len(window.workspace.selection)
    window.view.setCurrentIndex(model.index(1, 0))  # followed from the table
    assert model.marked_oid == browser.oid == model.oid_at(1)
    dock = browser.parentWidget()
    while not isinstance(dock, QDockWidget):
        dock = dock.parentWidget()
    dock.close()  # closing the pane clears the mark
    assert model.marked_oid is None


def test_the_row_browsed_to_goes_to_the_top_of_the_table(window, browser, qtbot) -> None:
    table, view = window.workspace.table, window.view
    table.add_rows({"ID": [f"R{i}" for i in range(200)]}, undoable=False)
    qtbot.waitUntil(lambda: len(browser.browsed) == 204)
    for column in range(view.model().columnCount()):
        view.setColumnWidth(column, 800)  # wide enough to scroll sideways
    qtbot.waitUntil(lambda: view.horizontalScrollBar().maximum() > 300)
    view.horizontalScrollBar().setValue(300)
    assert view.horizontalScrollBar().value() == 300
    browser.go(100)
    assert view.rowAt(0) == window.workspace.model.rows_of_oids([browser.oid])[0] == 100
    assert view.horizontalScrollBar().value() == 300  # not sideways


def test_keys_and_messages(window, browser, qtbot) -> None:
    qtbot.keyClick(browser, Qt.Key.Key_End)
    assert shown_id(browser) == "D"
    assert browser.depiction.text() == "No structure"  # the invalid SMILES
    qtbot.keyClick(browser, Qt.Key.Key_Up)  # rows, in 2D
    assert shown_id(browser) == "C"
    assert not browser.depiction.pixmap().isNull()
    qtbot.keyClick(browser, Qt.Key.Key_Space)
    assert browser.oid in window.workspace.selection and browser.select_box.isChecked()
    qtbot.keyClick(browser, Qt.Key.Key_Home)
    assert shown_id(browser) == "A" and not browser.previous_row.isEnabled()


def test_jump_box_and_follow_table_cursor(window, browser) -> None:
    browser.position.setValue(3)
    assert shown_id(browser) == "C"
    window.view.setCurrentIndex(window.workspace.model.index(1, 0))
    assert shown_id(browser) == "B"


def test_deselecting_while_browsing_selected_stays_in_place(window, browser, qtbot) -> None:
    window.workspace.selection.set(window.workspace.table.oids[:3].tolist(), "test")
    browser.browse_selected.setChecked(True)
    qtbot.waitUntil(lambda: len(browser.browsed) == 3)
    browser.go(1)
    browser.set_selected(False)  # B leaves the selected rows
    qtbot.waitUntil(lambda: len(browser.browsed) == 2)
    assert shown_id(browser) == "C"
    assert browser.count_label.text() == "of 2"
    assert window.workspace.model.marked_oid == browser.oid  # the mark moved on with it


def test_empty_scope(window, browser, qtbot) -> None:
    browser.browse_selected.setChecked(True)
    qtbot.waitUntil(lambda: browser.oid is None)
    assert browser.depiction.text() == "No rows selected"
    assert not browser.select_box.isEnabled()


def test_caption_shows_the_chosen_columns(window, browser) -> None:
    table = window.workspace.table
    assert browser.caption_names == ["ID"]  # an ID-like column by default
    assert browser.caption.lines == [("ID", "A")]
    browser.set_caption(["ID", "pIC50"])
    browser.go(1)
    assert browser.caption.lines == [("ID", "B"), ("pIC50", table.cell("pIC50", browser.oid))]
    assert browser.caption_button.text() == "ID, pIC50"
    browser._fill_caption_menu()
    names = [a.text() for a in browser.caption_menu.actions() if a.text()]
    assert names == ["None", "ID", "pIC50"]  # no structure column
    browser._toggle_caption("ID", False)
    assert browser.caption_names == ["pIC50"]
    browser.set_caption([])
    assert browser.caption.lines == [] and browser.caption_button.text() == "None"


def test_the_drawing_fits_at_once_when_the_view_is_resized(browser, qtbot) -> None:
    depiction = browser.depiction
    depiction.resize(600, 500)
    depiction.show_mol(depiction.mol)
    depiction.resize(300, 250)  # smaller: fitted before the sharp redraw
    pixmap = depiction.pixmap()
    dpr = depiction.devicePixelRatioF()
    assert pixmap.width() <= 300 * dpr + 1 and pixmap.height() <= 250 * dpr + 1


def test_export_includes_the_caption(window, browser, tmp_path) -> None:
    from PySide6.QtGui import QImage

    browser.set_caption([])
    plain = browser.picture()
    browser.set_caption(["ID", "pIC50"])
    captioned = browser.picture()
    assert not plain.isNull() and plain.size() == captioned.size()
    assert plain != captioned
    assert browser.export(tmp_path / "view")
    assert not QImage(str(tmp_path / "view.png")).isNull()


def test_export_draws_at_the_size_asked_for(browser, tmp_path, qtbot) -> None:
    from PySide6.QtGui import QImage

    from chemsuite.apps.table.browser import export

    browser.set_caption(["ID"])
    dialog = export.dialog(browser)
    qtbot.addWidget(dialog)
    view = browser.depiction
    assert dialog.pixel_size()[0] == 2 * view.width()
    dialog.units.set_value("in")
    dialog.dpi.setValue(600)
    dialog.width.setValue(2.0)
    width, height = dialog.pixel_size()
    assert width == 1200 and abs(height - 1200 * view.height() / view.width()) <= 1
    dialog.transparent.setChecked(True)
    dialog.path = str(tmp_path / "figure.png")
    dialog.accept()
    saved = QImage(dialog.path)
    assert (saved.width(), saved.height()) == (width, height)
    assert saved.dotsPerMeterX() == round(600 / 2.54 * 100)
    assert saved.pixelColor(width - 2, height - 2).alpha() == 0
    assert not dialog.isVisible()


def test_a_failed_export_keeps_the_dialog_open(browser, tmp_path, qtbot) -> None:
    from chemsuite.apps.table.browser import export

    dialog = export.dialog(browser)
    qtbot.addWidget(dialog)
    dialog.show()
    dialog.path = str(tmp_path / "no such folder" / "figure.png")
    dialog.accept()
    assert dialog.isVisible() and "Could not export" in dialog.status.text()


# -- one viewer, two drawings ---------------------------------------------------------------------


def test_switching_keeps_the_row_column_rows_and_caption(chem, qtbot) -> None:
    _current(chem, 2)
    viewer = chem.show_browser()
    viewer.column.setCurrentText("SMILES 3D")
    viewer.browse_visible.setChecked(False)
    viewer.set_caption(["ID"])
    viewer.refresh()
    before = (viewer.oid, viewer.column_name(), viewer.browsed.tolist(), viewer.caption.lines)
    viewer.set_mode("3d")
    assert viewer.pages.currentIndex() == 1
    _shows(viewer, qtbot, 2)
    assert (
        viewer.oid,
        viewer.column_name(),
        viewer.browsed.tolist(),
        viewer.caption.lines,
    ) == before
    camera = viewer.renderer.camera.state()
    viewer.renderer.camera.turn(30, 10)  # the user turned it
    turned = viewer.renderer.camera.state()
    assert turned != camera
    viewer.set_mode("2d")
    assert viewer.pages.currentIndex() == 0
    assert (
        viewer.oid,
        viewer.column_name(),
        viewer.browsed.tolist(),
        viewer.caption.lines,
    ) == before
    viewer.set_mode("3d")
    assert viewer.renderer.camera.state() == turned  # back as it was, not refitted


def test_3d_controls_only_in_3d(chem) -> None:
    viewer = chem.show_browser()
    form = viewer.options.form
    three_d = [viewer.overlay_action, viewer.measure_action, viewer.reset_action]
    assert not any(a.isVisible() for a in three_d)
    assert not form.isRowVisible(viewer.style_box) and form.isRowVisible(viewer.column)
    assert form.isRowVisible(viewer.caption_button)
    viewer.set_mode("3d")
    assert all(a.isVisible() for a in three_d)
    assert form.isRowVisible(viewer.style_box)
    viewer.set_measuring(True)
    viewer.set_mode("2d")
    assert not viewer.measuring and not viewer.measure_action.isChecked()


def test_3d_is_made_ahead_for_the_rows_around(chem, qtbot) -> None:
    _current(chem, 1)
    viewer = chem.show_browser()
    viewer.column.setCurrentText("SMILES")  # 2D only
    viewer.refresh()
    viewer.make_ahead()
    assert viewer._ahead == {("SMILES", 1)}  # the row shown first, one row at a time
    viewer.go(1)
    viewer.make_ahead()  # nothing more is queued meanwhile
    assert viewer._waiting == {("SMILES", 1)}
    keys = {("SMILES", oid) for oid in (1, 2, 3)}  # then the rows either side, in turn
    qtbot.waitUntil(lambda: keys <= viewer._made.keys(), timeout=30_000)
    viewer.go(0)
    viewer.set_mode("3d")
    assert len(viewer.renderer.scene) > 0  # ready at once, no wait for a conformer


def test_without_3d_graphics_the_viewer_stays_2d(chem, qtbot, gpu) -> None:
    viewer = _open(chem, qtbot, 1)
    gpu(viewer)  # the real handler: the graphics cannot draw
    assert viewer.mode == "2d" and viewer.gpu_failed
    button = viewer.mode_buttons["3d"]
    assert not button.isEnabled() and button.toolTip().startswith("⚠")
    viewer.set_mode("3d")
    assert viewer.mode == "2d"
    assert not viewer.depiction.pixmap().isNull()
    viewer.make_ahead()
    assert not viewer._ahead  # no 3D made for a view that cannot show it


def test_a_saved_3d_viewer_reopens_in_3d(chem) -> None:
    chem.restore_panels([{"tool": "molview", "state": {"row": 2, "column": "SMILES 3D"}}])
    viewer = chem.panels[-1]
    assert viewer.tool_id == "viewer" and viewer.mode == "3d" and viewer.oid == 2
    assert chem.panel_states()[-1]["tool"] == "viewer"


def test_shaders_are_built_from_the_current_sources() -> None:
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import build_shaders
    finally:
        sys.path.pop(0)
    folders = build_shaders.folders()
    assert len(folders) == 2  # ui/render3d and apps/viewer/ui
    for folder in folders:
        manifest = json.loads((folder / build_shaders.MANIFEST).read_text())
        assert manifest == build_shaders.hashes(folder), "shaders changed: run build_shaders.py"
        for source in build_shaders.sources(folder):
            assert source.with_name(source.name + ".qsb").exists()


RENDER = """
import sys
import numpy as np
from PySide6.QtWidgets import QApplication, QHBoxLayout, QWidget
from rdkit import Chem
from rdkit.Chem import AllChem
app = QApplication([])
from chemsuite.apps.table.browser.renderer import MolRenderer
from chemsuite.apps.table.plots.view3d import View3D
from chemsuite.chem.molview.geometry import SPACEFILL, combine, molecule_part
mol = Chem.AddHs(Chem.MolFromSmiles("O=C=O"))
AllChem.EmbedMolecule(mol, randomSeed=1)
window = QWidget()
layout = QHBoxLayout(window)
plot = View3D()  # a 3D plot in the same window: one graphics API for both
spots = np.array([[0.0, 0.0, 0.0], [0.6, -0.6, 0.0]])
plot.set_points(spots, np.array([[0.9, 0.1, 0.1, 1.0], [0.1, 0.2, 0.9, 1.0]]), 24.0)
plot.set_lines(np.array([[-1, -1, -1], [1, 1, 1]], float), (0.2, 0.2, 0.2, 1.0))
view = MolRenderer()
failed = []
view.failed.connect(lambda: failed.append(1))
plot.failed.connect(lambda: failed.append(1))
layout.addWidget(plot)
layout.addWidget(view)
window.resize(500, 250)
view.set_scene(combine([molecule_part(mol, style=SPACEFILL, hydrogens="all")]), fit=True)
try:
    window.show()
    for _ in range(20):
        app.processEvents()
except Exception as error:  # graphics too old to draw at all
    print("NO-RHI", type(error).__name__)
    sys.exit(0)
image = view.grabFramebuffer()
picture = plot.grabFramebuffer()
if image.isNull() or picture.isNull():
    print("NO-RHI")
    sys.exit(0)
print("FAILED" if failed else "OK", view.rhi().backendName())
xy, _ = view.camera.project(view.scene.positions, image.width(), image.height())
for (x, y), number in zip(xy, view.scene.atom_number):
    c = image.pixelColor(int(x), int(y))
    print(int(number), c.red(), c.green(), c.blue())
xy, _ = plot.camera.project(spots, picture.width(), picture.height())
for (x, y) in xy:
    c = picture.pixelColor(int(x), int(y))
    print("PLOT", c.red(), c.green(), c.blue())
"""


@pytest.mark.skipif(
    sys.platform.startswith("linux") and not os.environ.get("DISPLAY"),
    reason="needs a display for the GPU",
)
def test_molecules_and_3d_plots_draw_side_by_side() -> None:
    """Draws a molecule and a 3D plot with the GPU in one window, in a subprocess: the
    offscreen platform the other tests use has no GPU drawing."""
    env = {k: v for k, v in os.environ.items() if k != "QT_QPA_PLATFORM"}
    out = subprocess.run(
        [sys.executable, "-c", RENDER], capture_output=True, text=True, env=env, cwd=ROOT,
        timeout=120,
    )  # fmt: skip
    assert out.returncode == 0, out.stderr
    if "NO-RHI" in out.stdout:
        if os.environ.get("CHEMSUITE_REQUIRE_GPU"):  # CI's Linux 3D step: must draw
            pytest.fail("no GPU drawing: " + out.stderr)
        pytest.skip("no GPU drawing on this machine")
    assert "OK" in out.stdout.split(), out.stdout + out.stderr
    rows = [line.split() for line in out.stdout.splitlines() if line[:1].isdigit()]
    assert len(rows) == 3
    for number, r, g, b in ((int(v) for v in row) for row in rows):
        if number == 8:  # oxygen: red
            assert r > 120 and r > 2 * g and r > 2 * b, (r, g, b)
        else:  # carbon: gray
            assert abs(r - g) < 30 and abs(g - b) < 30 and r > 40, (r, g, b)
    (red, blue) = [
        tuple(int(v) for v in line.split()[1:]) for line in out.stdout.splitlines()
        if line.startswith("PLOT")
    ]  # fmt: skip
    assert red[0] > 180 and red[1] < 80 and red[2] < 80, red  # the points, in their colors
    assert blue[2] > 180 and blue[0] < 80, blue


def test_3d_known_unavailable_at_start_up_is_never_tried(chem, qtbot, gpu, monkeypatch) -> None:
    from chemsuite.apps.table.browser.panel import StructureViewer
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(StructureViewer, "_failed", gpu)
    monkeypatch.setattr(graphics, "_problem", graphics.TURNED_OFF)
    _current(chem, 1)
    viewer = chem.open_tool("viewer")
    assert viewer.mode == "2d" and viewer.renderer is None
    assert viewer.mode_buttons["3d"].toolTip() == f"⚠ {graphics.TURNED_OFF}"


def test_a_superposed_row_shows_its_reference(window, qtbot) -> None:
    """A row Superpose wrote names its reference; 3D draws it too, as thin sticks without the
    hydrogens on carbon, until Show Reference is turned off."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.apps.table.superpose.model import (
        REFERENCE_KIND,
        blob_with_reference,
        reference_block,
    )
    from chemsuite.apps.table.tools.browser.tool import open_viewer
    from chemsuite.core.assets import Asset, PutAsset

    table = Table()
    blob = blob_with_reference(_conformers("c1ccccc1", 1), "ref-1")
    table.add_rows({"ID": ["A"]}, undoable=False)
    table.add_column("Aligned", StructureColumn.from_parsed([blob], ["c1ccccc1"]))
    reference = Asset(
        "ref-1", REFERENCE_KIND, "Row 1", reference_block(_conformers("Cc1ccccc1", 1))
    )
    table.edit("Superpose", [PutAsset("ref-1", None, reference)])
    window._install(Workspace(table))
    window.show()
    _current(window, int(table.oids[0]))
    panel = open_viewer(ToolContext(window), "3d")
    qtbot.waitUntil(
        lambda: len(panel.renderer.scene) == 12 + 7, timeout=30_000
    )  # benzene + toluene
    panel.show_reference.setChecked(False)
    qtbot.waitUntil(lambda: len(panel.renderer.scene) == 12, timeout=5_000)
    assert panel.state()["reference"] is False
    table.undo()  # the reference asset goes: nothing to draw even with Show Reference on
    panel.show_reference.setChecked(True)
    qtbot.waitUntil(lambda: len(panel.renderer.scene) == 12, timeout=5_000)


def test_browse_on_a_3d_cell_opens_the_conformer_view(window, qtbot) -> None:
    """A cell's Browse opens the Browser on the column that was clicked, and a cell holding
    conformers opens in 3D, where they can be stepped through, rather than in 2D."""
    from chemsuite.apps.table.browser.scene3d import THREE_D, TWO_D
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.core.mols import mol_to_blob

    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCO"))
    AllChem.EmbedMultipleConfs(mol, numConfs=5, randomSeed=7)
    table = Table()
    table.add_rows({"ID": ["A"], "SMILES": ["CCCCO"]}, undoable=False)
    table.convert_column("SMILES", "structure")
    table.add_column("SMILES 3D", StructureColumn.from_parsed([mol_to_blob(mol)], ["CCCCO"]))
    window._install(Workspace(table))
    window.show()
    qtbot.waitExposed(window)
    oid = int(table.oids[0])

    flat = window.show_browser(oid, "SMILES")
    assert flat.mode == TWO_D, "a 2D cell opens in 2D, as Data ▸ Browser does"
    assert flat.column.currentText() == "SMILES"

    panel = window.show_browser(oid, "SMILES 3D")
    assert panel.mode == THREE_D, "a cell holding conformers opens in 3D"
    assert panel.column.currentText() == "SMILES 3D", "on the column that was browsed"
