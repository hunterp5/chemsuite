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
"""Tools ▸ Pharmacophores: the panel listing what the document keeps, and the pocket drawing.

The engine is tested in ``tests/pharmacophore``; these tests are the bridge — the store, the
panel and the viewer's own layer.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import Qt

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.ui.pharmacophores import EXCLUSIONS, WHOLE, PharmacophorePanel
from chemsuite.pharmacophore.model import (
    ACCEPTOR,
    DONOR,
    HYDROPHOBE,
    Exclusion,
    Feature,
    Hypothesis,
)
from chemsuite.tools.macromolecule import pharmacophore, tool
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[2] / "data" / "protein"

HYPOTHESIS = Hypothesis(
    name="1CRN site",
    features=(
        Feature.make(ACCEPTOR, (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)),
        Feature.make(DONOR, (4.0, 0.0, 0.0), (1.0, 0.0, 0.0)),
        Feature.make(HYDROPHOBE, (0.0, 3.0, 0.0)),
    ),
    exclusions=(Exclusion.make((0.0, 0.0, 5.0), 1.2),),
    source="1CRN",
)


@pytest.fixture
def opened(window, qtbot, monkeypatch):
    """Crambin in the document, with one pharmacophore kept in its frame."""
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = ToolContext(window)
    job = tool.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    store = tool.macromolecule_workspace(ctx).pharmacophores
    store.add("1CRN", HYPOTHESIS)
    return window


def _panel(window) -> PharmacophorePanel:
    panel = pharmacophore.open_pharmacophores(ToolContext(window))
    assert isinstance(panel, PharmacophorePanel)
    return panel


def test_the_panel_lists_each_hypothesis_with_its_features_under_it(opened) -> None:
    panel = _panel(opened)
    assert panel.rows.topLevelItemCount() == 1
    top = panel.rows.topLevelItem(0)
    assert top.text(0) == "1CRN site" and top.text(4) == "1CRN · 3 features"
    assert panel.title() == "Pharmacophore: 1CRN site"
    assert top.childCount() == 4  # three features and the exclusion volumes
    assert top.child(0).text(1).startswith("Acceptor")
    assert "▸" in top.child(0).text(1)  # a directed feature says so
    assert top.child(2).text(1) == "Hydrophobe" and top.child(2).text(2) == "1.4"
    assert top.child(3).text(0) == "1 exclusion volume"
    # opening it twice fills the one panel rather than docking a second
    assert _panel(opened) is panel


def test_the_panel_hides_a_hypothesis_and_one_feature_through_the_store(opened) -> None:
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened)).pharmacophores
    (kept,) = tuple(store)
    top = panel.rows.topLevelItem(0)
    assert top.checkState(0) == Qt.CheckState.Checked
    top.child(1).setCheckState(0, Qt.CheckState.Unchecked)
    assert store.get(kept.id).hidden == frozenset({1})
    assert store.get(kept.id).hypothesis.enabled == HYPOTHESIS.features  # still matched
    top.setCheckState(0, Qt.CheckState.Unchecked)
    assert not store.get(kept.id).visible
    # the rows already show the change, so the store's event does not rebuild them under Qt
    assert panel.rows.topLevelItem(0) is top
    assert top.child(1).checkState(0) == Qt.CheckState.Unchecked
    assert top.child(0).checkState(0) == Qt.CheckState.Checked
    panel.fill(list(store))  # filled afresh, the boxes read the same
    rebuilt = panel.rows.topLevelItem(0)
    assert rebuilt.checkState(0) == Qt.CheckState.Unchecked
    assert rebuilt.child(1).checkState(0) == Qt.CheckState.Unchecked
    assert rebuilt.child(0).checkState(0) == Qt.CheckState.Checked


def test_the_viewer_draws_the_visible_proteins_pharmacophores(opened, qtbot) -> None:
    """What the layer holds, without a GPU: the view itself is tested in tests/macromolecule/ui
    (the offscreen platform these tests run on cannot draw)."""
    from chemsuite.macromolecule.look.pharmacophore import drawn

    viewer = tool.open_viewer(ToolContext(opened))
    store = tool.macromolecule_workspace(ToolContext(opened)).pharmacophores
    (kept,) = tuple(store)
    (shown,) = viewer.shown_pharmacophores()
    assert shown.id == kept.id and shown.hypothesis == HYPOTHESIS and not shown.hidden
    whole = len(drawn([shown])[0])

    store.set_feature_visible(kept.id, 0, False)
    (shown,) = viewer.shown_pharmacophores()
    assert shown.hidden == frozenset({0}) and len(drawn([shown])[0]) < whole
    store.set_visible(kept.id, False)
    assert viewer.shown_pharmacophores() == []  # nothing to draw: the layer is empty
    store.set_visible(kept.id, True)

    session = tool.macromolecule_workspace(ToolContext(opened)).session()
    session.set_visible("1CRN", False)  # a hidden protein's pharmacophore is not drawn
    assert viewer.shown_pharmacophores() == []
    viewer.draw_pharmacophores()  # sets the layer, and does nothing where there is no 3D


def test_the_panels_selection_lights_the_features_in_the_pocket(opened) -> None:
    viewer = tool.open_viewer(ToolContext(opened))
    panel = _panel(opened)
    top = panel.rows.topLevelItem(0)
    top.child(0).setSelected(True)
    assert panel.chosen() == [(tuple(viewer.pharmacophores)[0].id, 0)]
    assert viewer._pharmacophores_lit == ((tuple(viewer.pharmacophores)[0].id, 0),)
    top.child(0).setSelected(False)
    top.child(3).setSelected(True)  # the exclusion volumes' row
    assert viewer._pharmacophores_lit == ((tuple(viewer.pharmacophores)[0].id, EXCLUSIONS),)
    top.setSelected(True)  # the hypothesis's own row lights nothing by itself
    top.child(3).setSelected(False)
    assert viewer._pharmacophores_lit == ()
    assert panel.chosen() == [(tuple(viewer.pharmacophores)[0].id, WHOLE)]


def test_remove_forgets_the_chosen_pharmacophore(opened) -> None:
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened)).pharmacophores
    assert not panel.remove.isEnabled()
    (kept,) = tuple(store)
    panel.rows.topLevelItem(0).setSelected(True)
    assert panel.remove.isEnabled()
    assert panel.remove_chosen() == [kept.id]
    assert not len(store) and panel.rows.topLevelItemCount() == 0
    assert panel.title() == "Pharmacophores · 0"


def test_the_store_outliving_the_viewer_changes_nothing_in_a_closed_window(opened) -> None:
    viewer = tool.open_viewer(ToolContext(opened))
    store = tool.macromolecule_workspace(ToolContext(opened)).pharmacophores
    viewer.close_panel()  # the window closed; the store lives on with the document
    store.add("1CRN", HYPOTHESIS)  # must not call into the closed window
    assert len(store) == 2


def test_the_panel_reopens_with_the_document(opened) -> None:
    panel = _panel(opened)
    assert panel.state() == {}
    again = pharmacophore.restore_pharmacophores(ToolContext(opened), {})
    assert again is panel


def test_the_pharmacophores_and_their_panel_come_back_with_the_document(
    opened, qtbot, tmp_path
) -> None:
    panel = _panel(opened)
    kept = tuple(tool.macromolecule_workspace(ToolContext(opened)).pharmacophores)
    store = tool.macromolecule_workspace(ToolContext(opened)).pharmacophores
    store.set_feature_visible(kept[0].id, 2, False)
    path = tmp_path / "pharmacophore.csd"
    assert opened._save_to(path)
    assert panel.tool_id in [entry.get("tool") for entry in opened.panel_states()]
    opened.open_path(path)
    qtbot.waitUntil(lambda: opened.workspace.path == path, timeout=10_000)
    qtbot.wait(20)
    ctx = ToolContext(opened)
    (back,) = tuple(tool.macromolecule_workspace(ctx).pharmacophores)
    assert back.protein == "1CRN" and back.hypothesis == HYPOTHESIS
    assert back.hidden == frozenset({2})  # what was hidden stays hidden
    again = ctx.find_panel(PharmacophorePanel.tool_id)
    assert isinstance(again, PharmacophorePanel)
    assert again.rows.topLevelItem(0).child(2).checkState(0) == Qt.CheckState.Unchecked


def test_a_session_file_carries_the_pharmacophores(opened, qtbot, tmp_path) -> None:
    from chemsuite.macromolecule.workspace import file as session_file
    from chemsuite.tools.macromolecule import session_files

    ctx = ToolContext(opened)
    path = str(tmp_path / "crambin.cspx")
    job = session_files.save_session(ctx, path)
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    written = session_file.read(path).state["pharmacophores"]
    assert [one["protein"] for one in written] == ["1CRN"]
    session_files.clear_session(ctx, tool.KEEP_ROWS)
    store = tool.macromolecule_workspace(ctx).pharmacophores
    assert len(store) == 1  # kept by protein id, so an undo brings it back with its protein
    job = session_files.open_session(ctx, path)
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    kept = [one for one in store if one.protein == "1CRN"]
    assert [one.hypothesis for one in kept] == [HYPOTHESIS] and len(store) == 1


def test_a_pharmacophore_whose_protein_was_removed_is_not_listed(opened, qtbot) -> None:
    """It is kept, so undoing the removal brings it back with its protein, but a row for a
    protein that is gone would be a row nothing can be done with."""
    ctx = ToolContext(opened)
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ctx).pharmacophores
    assert panel.rows.topLevelItemCount() == 1
    tool.remove_protein(ctx, "1CRN")
    assert len(store) == 1 and panel.rows.topLevelItemCount() == 0
    opened.workspace.table.undo()
    assert panel.rows.topLevelItemCount() == 1


def test_choosing_a_row_does_not_throw_the_viewer_window_forward(opened) -> None:
    """The viewer is found without ``find_panel``, which raises the window it is in."""
    ctx = ToolContext(opened)
    viewer = tool.open_viewer(ctx)
    assert pharmacophore.viewer_panel(ctx) is viewer
    assert pharmacophore.light(ctx, [("h1", 0)])
    assert viewer._pharmacophores_lit == (("h1", 0),)
