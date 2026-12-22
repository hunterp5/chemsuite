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
"""Ligand ▸ Pharmacophores: the panel listing what the document keeps, and the pocket drawing.

The engine is tested in ``tests/pharmacophore``; these tests are the bridge — the store, the
panel and the viewer's own layer.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QLineEdit

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import VIEWER
from chemsuite.macromolecule.ui.pharmacophores import EXCLUSIONS, WHOLE, PharmacophorePanel
from chemsuite.pharmacophore.model import (
    ACCEPTOR,
    ANY_DIRECTION,
    DONOR,
    HYDROPHOBE,
    POSITIVE,
    WIDE_ANGLE,
    Exclusion,
    Feature,
    Hypothesis,
)
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.pharmacophore import pharmacophore
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[3] / "data" / "protein"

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
    ctx = ToolContext(window, VIEWER)
    job = tool.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    store = tool.macromolecule_workspace(ctx).pharmacophores
    store.add("1CRN", HYPOTHESIS)
    return window


def _panel(window) -> PharmacophorePanel:
    panel = pharmacophore.open_pharmacophores(ToolContext(window, VIEWER))
    assert isinstance(panel, PharmacophorePanel)
    return panel


def test_the_panel_lists_each_hypothesis_with_its_features_under_it(opened) -> None:
    panel = _panel(opened)
    assert panel.rows.topLevelItemCount() == 1
    top = panel.rows.topLevelItem(0)
    assert top.text(0) == "1CRN site" and top.text(6) == "1CRN · 3 features"
    assert panel.title() == "Pharmacophore: 1CRN site"
    assert top.childCount() == 4  # three features and the exclusion volumes
    assert top.child(0).text(1) == "Acc"  # the abbreviation, its name in the tooltip
    assert top.child(0).toolTip(1).startswith("Acceptor.")
    assert top.child(0).checkState(5) == Qt.CheckState.Checked  # a direction is asked for
    assert top.child(2).text(1) == "Hyd" and top.child(2).text(2) == "1.4"
    assert top.child(3).text(0) == "1 exclusion volume"
    # opening it twice fills the one panel rather than docking a second
    assert _panel(opened) is panel


def test_the_panel_hides_a_hypothesis_and_one_feature_through_the_store(opened) -> None:
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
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

    viewer = tool.open_viewer(ToolContext(opened, VIEWER))
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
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

    session = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).session()
    session.set_visible("1CRN", False)  # a hidden protein's pharmacophore is not drawn
    assert viewer.shown_pharmacophores() == []
    viewer.draw_pharmacophores()  # sets the layer, and does nothing where there is no 3D


def test_the_panels_selection_lights_the_features_in_the_pocket(opened) -> None:
    viewer = tool.open_viewer(ToolContext(opened, VIEWER))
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
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    assert not panel.remove.isEnabled()
    (kept,) = tuple(store)
    panel.rows.topLevelItem(0).setSelected(True)
    assert panel.remove.isEnabled()
    assert panel.remove_chosen() == [kept.id]
    assert not len(store) and panel.rows.topLevelItemCount() == 0
    assert panel.title() == "Pharmacophores · 0"


def test_the_store_outliving_the_viewer_changes_nothing_in_a_closed_window(opened) -> None:
    viewer = tool.open_viewer(ToolContext(opened, VIEWER))
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    viewer.close_panel()  # the window closed; the store lives on with the document
    store.add("1CRN", HYPOTHESIS)  # must not call into the closed window
    assert len(store) == 2


def test_the_panel_reopens_with_the_document(opened) -> None:
    panel = _panel(opened)
    assert panel.state() == {"annotate": True}
    again = pharmacophore.restore_pharmacophores(ToolContext(opened, VIEWER), {})
    assert again is panel


def test_the_pharmacophores_and_their_panel_come_back_with_the_document(
    opened, qtbot, tmp_path
) -> None:
    panel = _panel(opened)
    kept = tuple(tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    store.set_feature_visible(kept[0].id, 2, False)
    path = tmp_path / "pharmacophore.csd"
    assert opened._save_to(path)
    assert panel.tool_id in [entry.get("tool") for entry in opened.panel_states()]
    opened.open_path(path)
    qtbot.waitUntil(lambda: opened.workspace.path == path, timeout=10_000)
    qtbot.wait(20)
    ctx = ToolContext(opened, VIEWER)
    (back,) = tuple(tool.macromolecule_workspace(ctx).pharmacophores)
    assert back.protein == "1CRN" and back.hypothesis == HYPOTHESIS
    assert back.hidden == frozenset({2})  # what was hidden stays hidden
    again = ctx.find_panel(PharmacophorePanel.tool_id)
    assert isinstance(again, PharmacophorePanel)
    assert again.rows.topLevelItem(0).child(2).checkState(0) == Qt.CheckState.Unchecked


def test_a_session_file_carries_the_pharmacophores(opened, qtbot, tmp_path) -> None:
    from chemsuite.macromolecule.workspace import file as session_file
    from chemsuite.tools.macromolecule import session_files

    ctx = ToolContext(opened, VIEWER)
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
    ctx = ToolContext(opened, VIEWER)
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ctx).pharmacophores
    assert panel.rows.topLevelItemCount() == 1
    tool.remove_protein(ctx, "1CRN")
    assert len(store) == 1 and panel.rows.topLevelItemCount() == 0
    opened.workspace.table.undo()
    assert panel.rows.topLevelItemCount() == 1


def test_choosing_a_row_does_not_throw_the_viewer_window_forward(opened) -> None:
    """The viewer is found without ``find_panel``, which raises the window it is in."""
    ctx = ToolContext(opened, VIEWER)
    viewer = tool.open_viewer(ctx)
    assert pharmacophore.viewer_panel(ctx) is viewer
    assert pharmacophore.light(ctx, [("h1", 0)])
    assert viewer._pharmacophores_lit == (("h1", 0),)


# -- editing a feature in the panel -------------------------------------------------------------


def _index(panel, item, column: int):
    return panel.rows.indexFromItem(item, column)


def _delegate(panel):
    return panel.rows.itemDelegateForColumn(1)


def test_the_delegate_opens_an_editor_only_where_a_cell_can_be_edited(opened) -> None:
    panel = _panel(opened)
    delegate = _delegate(panel)
    top = panel.rows.topLevelItem(0)
    feature, walls = top.child(0), top.child(3)
    port = panel.rows.viewport()

    def editor(item, column):
        return delegate.createEditor(port, None, _index(panel, item, column))

    assert isinstance(editor(feature, 0), QLineEdit)
    assert isinstance(editor(feature, 1), QComboBox)
    assert isinstance(editor(feature, 2), QDoubleSpinBox)
    assert isinstance(editor(feature, 3), QDoubleSpinBox)
    assert isinstance(editor(top, 0), QLineEdit)  # a hypothesis's own name
    assert editor(top, 1) is None and editor(top, 2) is None  # and nothing else of it
    assert editor(walls, 0) is None and editor(walls, 2) is None  # the exclusion volumes' row
    spin = editor(feature, 2)
    assert spin.minimum() > 0.0  # a tolerance of zero is no sphere, and the engine refuses it


def test_the_editor_opens_with_what_is_kept_and_writes_it_back(opened) -> None:
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    delegate = _delegate(panel)
    item = panel.rows.topLevelItem(0).child(2)  # the hydrophobe
    at = _index(panel, item, 2)
    spin = delegate.createEditor(panel.rows.viewport(), None, at)
    delegate.setEditorData(spin, at)
    assert spin.value() == pytest.approx(HYPOTHESIS.features[2].tolerance)
    spin.setValue(2.2)
    delegate.setModelData(spin, panel.rows.model(), at)
    assert store.get(kept.id).hypothesis.features[2].tolerance == pytest.approx(2.2)
    assert item.text(2) == "2.2"  # the row shows it without being rebuilt under Qt
    assert panel.rows.topLevelItem(0).child(2) is item
    assert store.get(kept.id).hypothesis.features[0] == HYPOTHESIS.features[0]

    weight = _index(panel, item, 3)
    box = delegate.createEditor(panel.rows.viewport(), None, weight)
    delegate.setEditorData(box, weight)
    box.setValue(2.0)
    delegate.setModelData(box, panel.rows.model(), weight)
    assert store.get(kept.id).hypothesis.features[2].weight == pytest.approx(2.0)
    assert item.text(3) == "2.00"


def test_a_features_type_can_be_changed_and_takes_its_direction_with_it(opened) -> None:
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    delegate = _delegate(panel)
    item = panel.rows.topLevelItem(0).child(0)  # the directed acceptor
    at = _index(panel, item, 1)
    box = delegate.createEditor(panel.rows.viewport(), None, at)
    delegate.setEditorData(box, at)
    assert box.currentData() == ACCEPTOR
    box.setCurrentIndex(box.findData(DONOR))
    delegate.setModelData(box, panel.rows.model(), at)
    changed = store.get(kept.id).hypothesis.features[0]
    assert changed.kind == DONOR and changed.directed  # a donor is directed too
    assert changed.direction == HYPOTHESIS.features[0].direction
    assert item.text(1) == "Don"

    box.setCurrentIndex(box.findData(HYDROPHOBE))  # a hydrophobe carries no direction
    delegate.setModelData(box, panel.rows.model(), at)
    plain = store.get(kept.id).hypothesis.features[0]
    assert plain.kind == HYDROPHOBE and plain.direction is None and not plain.directed
    assert item.data(5, Qt.ItemDataRole.CheckStateRole) is None  # and no box to tick


def test_a_features_label_is_edited_from_what_is_kept_not_from_the_row(opened) -> None:
    """The row falls back to "Feature 1" where a feature has no label of its own, and a
    no-op edit must not write that fallback in."""
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    delegate = _delegate(panel)
    item = panel.rows.topLevelItem(0).child(0)
    assert item.text(0) == "Feature 1" and not HYPOTHESIS.features[0].label
    at = _index(panel, item, 0)
    line = delegate.createEditor(panel.rows.viewport(), None, at)
    delegate.setEditorData(line, at)
    assert line.text() == ""  # the label, not the row's text
    delegate.setModelData(line, panel.rows.model(), at)
    assert store.get(kept.id).hypothesis.features[0].label == ""
    line.setText("hinge acceptor")
    delegate.setModelData(line, panel.rows.model(), at)
    assert store.get(kept.id).hypothesis.features[0].label == "hinge acceptor"
    assert item.text(0) == "hinge acceptor"


def test_a_pharmacophore_is_renamed_in_its_own_row(opened) -> None:
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    delegate = _delegate(panel)
    top = panel.rows.topLevelItem(0)
    at = _index(panel, top, 0)
    line = delegate.createEditor(panel.rows.viewport(), None, at)
    delegate.setEditorData(line, at)
    assert line.text() == "1CRN site"
    line.setText("hinge pharmacophore")
    delegate.setModelData(line, panel.rows.model(), at)
    assert store.get(kept.id).name == "hinge pharmacophore"
    assert top.text(0) == "hinge pharmacophore"
    assert panel.title() == "Pharmacophore: hinge pharmacophore"


def test_optional_and_direction_are_ticked_in_their_own_columns(opened) -> None:
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    item = panel.rows.topLevelItem(0).child(0)
    assert item.checkState(4) == Qt.CheckState.Unchecked
    item.setCheckState(4, Qt.CheckState.Checked)
    assert store.get(kept.id).hypothesis.features[0].optional
    assert store.get(kept.id).hypothesis.needed == 2  # one fewer must be met

    wide = replace(HYPOTHESIS.features[0], angle=WIDE_ANGLE)  # a hydroxyl's hydrogen sweeps one
    store.set_feature(kept.id, 0, wide)
    item = panel.rows.topLevelItem(0).child(0)
    assert item.checkState(5) == Qt.CheckState.Checked
    item.setCheckState(5, Qt.CheckState.Unchecked)
    off = store.get(kept.id).hypothesis.features[0]
    assert not off.directed and off.angle == WIDE_ANGLE + ANY_DIRECTION
    assert off.direction == HYPOTHESIS.features[0].direction  # kept, so it can come back
    item.setCheckState(5, Qt.CheckState.Checked)
    back = store.get(kept.id).hypothesis.features[0]
    assert back.directed and back == wide  # the cone it had, not the type's default
    # the hydrophobe has no direction, so it has no box
    plain = panel.rows.topLevelItem(0).child(2)
    assert plain.data(5, Qt.ItemDataRole.CheckStateRole) is None


def test_a_feature_is_added_where_the_viewer_selection_is(opened) -> None:
    ctx = ToolContext(opened, VIEWER)
    tool.open_viewer(ctx)
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ctx).pharmacophores
    (kept,) = tuple(store)
    session = tool.macromolecule_workspace(ctx).session()
    assert not panel.add.isEnabled()  # nothing picked, and no pharmacophore chosen
    panel.rows.topLevelItem(0).setSelected(True)
    assert not panel.add.isEnabled()
    s = session.display("1CRN").structure
    picked = np.zeros(s.n_atoms, bool)
    picked[:4] = True
    session.select({"1CRN": picked})
    assert panel.add.isEnabled()
    assert panel.add_chosen(POSITIVE)
    added = store.get(kept.id).hypothesis.features[-1]
    assert added.kind == POSITIVE
    assert np.allclose(added.center, s.xyz()[picked].astype(float).mean(axis=0), atol=1e-4)
    assert len(store.get(kept.id).hypothesis.features) == 4
    assert panel.rows.topLevelItem(0).childCount() == 5  # four features and the walls


def test_remove_forgets_the_chosen_features_and_keeps_the_rest(opened) -> None:
    panel = _panel(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    store.set_feature_visible(kept.id, 2, False)
    top = panel.rows.topLevelItem(0)
    top.child(0).setSelected(True)
    top.child(1).setSelected(True)
    assert panel.remove.isEnabled()
    assert panel.remove_chosen() == []  # no whole pharmacophore was chosen
    left = store.get(kept.id)
    assert left.hypothesis.features == (HYPOTHESIS.features[2],)
    assert left.hidden == frozenset({0})  # the hidden hydrophobe came down with them
    assert len(store) == 1
    assert not panel.rows.selectedItems()  # the selection does not jump to other features
    panel.rows.topLevelItem(0).child(1).setSelected(True)  # the exclusion volumes' row
    assert panel.remove_chosen() == []  # nothing to forget there, and nothing is removed
    assert store.get(kept.id).hypothesis.features == (HYPOTHESIS.features[2],)


def _viewer(window):
    return ToolContext(window, VIEWER).find_panel("protein")


def _file_menu(panel):
    menu = panel.menu_bar.menus()["File"]
    menu.aboutToShow.emit()
    return menu


def _action(menu, text: str):
    return next(a for a in menu.actions() if a.text() == text)


def test_the_file_menu_lists_each_pharmacophore_to_export(opened) -> None:
    panel = _viewer(opened)
    exporting = _action(_action(_file_menu(panel), "Export").menu(), "Pharmacophore").menu()
    assert exporting.isEnabled()
    assert [a.text() for a in exporting.actions()] == ["1CRN site"]
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    store.clear()
    assert (
        not _action(_action(_file_menu(panel), "Export").menu(), "Pharmacophore").menu().isEnabled()
    )


def test_export_writes_the_chosen_pharmacophore_and_import_reads_it_back(opened, tmp_path) -> None:
    from chemsuite.macromolecule.ui import pharmacophore_files

    panel = _viewer(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    path = tmp_path / "1crn.ph4"
    said = pharmacophore_files.export(panel, kept.id, str(path))
    assert said == f"Exported 1CRN site to {path.name}"
    assert panel.status.text() == said
    assert b"\r\n" not in path.read_bytes()  # LF on both systems

    panel.session.focus("1CRN", int(panel.session.display("1CRN").structure.residue_of[0]))
    said = pharmacophore_files.import_file(panel, str(path))
    # a .ph4's scheme line is whitespace-separated, so a name with a space in it comes
    # back with an underscore: what the user guide says, and the .pml below keeps it whole
    assert said == "Imported 1CRN_site (3 features) onto 1CRN"
    assert len(store) == 2
    (first, second) = tuple(store)
    assert second.protein == "1CRN"
    assert second.hypothesis.made == "file"
    assert second.hypothesis.source == path.name
    for mine, theirs in zip(first.hypothesis.features, second.hypothesis.features, strict=True):
        assert mine.kind == theirs.kind
        assert np.allclose(mine.center, theirs.center, atol=1e-5)
        assert mine.directed is theirs.directed


def test_an_exported_pml_keeps_what_a_ph4_cannot(opened, tmp_path) -> None:
    from chemsuite.macromolecule.ui import pharmacophore_files

    panel = _viewer(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    store.set_feature(kept.id, 2, replace(HYPOTHESIS.features[2], optional=True))
    path = tmp_path / "1crn.pml"
    pharmacophore_files.export(panel, kept.id, str(path))
    assert pharmacophore_files.import_file(panel, str(path)).startswith("Imported")
    added = tuple(store)[-1].hypothesis
    assert added.features[2].optional is True


def test_import_refuses_a_file_that_is_not_a_pharmacophore(opened, tmp_path) -> None:
    from chemsuite.macromolecule.ui import pharmacophore_files

    panel = _viewer(opened)
    path = tmp_path / "nonsense.ph4"
    path.write_text("ATOM      1  N   MET A   1\n", encoding="utf-8")
    said = pharmacophore_files.import_file(panel, str(path))
    assert said.startswith("Could not read nonsense.ph4: not a MOE pharmacophore")
    assert len(tuple(tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores)) == 1
    missing = pharmacophore_files.import_file(panel, str(tmp_path / "gone.pml"))
    assert missing.startswith("Could not read gone.pml: ")


def test_import_needs_a_protein_in_hand(opened, tmp_path) -> None:
    from chemsuite.macromolecule.ui import pharmacophore_files

    panel = _viewer(opened)
    store = tool.macromolecule_workspace(ToolContext(opened, VIEWER)).pharmacophores
    (kept,) = tuple(store)
    path = tmp_path / "1crn.pml"
    pharmacophore_files.export(panel, kept.id, str(path))
    panel.session.display("1CRN").visible = False
    assert pharmacophore_files.import_file(panel, str(path)) == "Show a protein in the viewer first"
    assert not _action(_file_menu(panel), "Import Pharmacophore…").isEnabled()
    assert len(store) == 1
