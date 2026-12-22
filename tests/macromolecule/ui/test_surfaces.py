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
"""The surfaces drawn in the viewer, built in the background, and the pane that manages them."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import Qt

from chemsuite.macromolecule.look import skin, surface
from chemsuite.macromolecule.ui.surface_layers import layer
from chemsuite.macromolecule.workspace import surfaces

from .test_protein_ui import (  # noqa: F401 - fixtures
    _Runner,
    action_in,
    add_protein,
    deferring,
    menu_of,
    panel,
    structure,
    table,
)

COARSE = surface.SurfaceOptions(quality="coarse")


def _atp() -> int:
    return int(np.flatnonzero(structure("1atp.cif.gz").res_name == "ATP")[0])


def _peptide(session, **what) -> str:
    chain = surfaces.chains(session.display("1ATP"))[1]
    record = surfaces.of_chain(session, "1ATP", chain)
    session.surfaces.change(record.key, options=COARSE, **what)
    return record.key


# -- drawing --------------------------------------------------------------------------------------
def test_surfaces_are_layers_shown_hidden_and_removed_apart(panel) -> None:  # noqa: F811
    session, layers = panel.session, panel.surface_layers
    one = _peptide(session)
    two = session.surfaces.duplicate(one).key
    assert layers._made[one].mesh is layers._made[two].mesh  # one shape: built once
    assert {layer(one), layer(two)} <= set(panel.view.mesh_names)
    mesh = layers._made[one].mesh
    session.surfaces.change(one, visible=False)
    assert layer(one) not in panel.view.mesh_names and layer(two) in panel.view.mesh_names
    session.surfaces.change(one, visible=True)
    assert layers._made[one].mesh is mesh  # kept, not built again
    session.set_visible("1ATP", False)
    assert not [n for n in panel.view.mesh_names if n.startswith("surface")]
    session.set_visible("1ATP", True)
    session.surfaces.forget(one)
    assert layer(one) not in panel.view.mesh_names


def test_a_color_changes_the_look_and_not_the_mesh(panel) -> None:  # noqa: F811
    session, layers = panel.session, panel.surface_layers
    key = _peptide(session)
    drawn = layers.drawn(key)
    session.surfaces.change(key, scheme="chain", transparency=0.8)
    assert layers.drawn(key) is drawn and drawn.look[:, 3] == pytest.approx(0.2)
    session.select_text("chain I")
    assert (drawn.look[:, 4] > 0).all()  # the selection tints it
    session.surfaces.change(key, style=skin.MESH)
    assert layers.drawn(key).lines and panel.view._layers[layer(key)].lines
    session.surfaces.change(key, style=skin.DOTS, scheme=skin.ELECTROSTATICS)
    dots = layers.drawn(key)
    assert len(dots.look) == len(dots.mesh) and len(np.unique(dots.look[:, 0])) > 10


def test_the_second_proteins_surface_is_owned_by_its_atoms(panel, table) -> None:  # noqa: F811
    add_protein(table, "3HTB", "3htb.cif.gz")
    session = panel.session
    record = surfaces.of_protein(session, "3HTB")
    first = structure("1atp.cif.gz").n_atoms
    assert panel.surface_layers.drawn(record.key).mesh.owner.min() >= first
    session.set_visible("1ATP", False)  # its atoms are numbered from 0 now
    assert panel.surface_layers.drawn(record.key).mesh.owner.min() < first


def test_a_surface_is_built_in_the_background_and_a_stale_one_dropped(deferring) -> None:  # noqa: F811
    panel, runner = deferring  # noqa: F811
    session, layers = panel.session, panel.surface_layers
    key = surfaces.of_protein(session, "1ATP").key
    assert layers.drawn(key) is None and layers.busy()
    assert [label for label, *_ in runner.jobs] == ["Building a surface"]
    layers.redraw()  # drawn again: nothing more is started
    assert len(runner.jobs) == 1
    session.surfaces.change(key, options=COARSE)  # changed before the first arrived
    assert len(runner.jobs) == 2 and runner.jobs[0][3].cancelled
    runner.finish(1)
    newest = layers.drawn(key)
    assert len(newest.mesh.triangles) and not layers.busy()
    runner.finish(0)  # the stale one arrives last: dropped
    assert layers.drawn(key) is newest
    session.surfaces.change(key, scheme=skin.ELECTROSTATICS)
    assert runner.jobs[2][0] == "Coloring a surface by electrostatics"
    assert (layers.drawn(key).look[:, :3] == 1).all()  # white until it arrives
    runner.finish(2)
    assert (layers.drawn(key).look[:, :3] != 1).any()


def test_a_canceled_build_is_not_started_over(deferring) -> None:  # noqa: F811
    panel, runner = deferring  # noqa: F811
    key = surfaces.of_protein(panel.session, "1ATP").key
    runner.jobs[0][3].done.emit()  # it ended with no result
    panel.surface_layers.redraw()
    assert len(runner.jobs) == 1 and not panel.surface_layers.busy()
    panel.session.surfaces.change(key, options=COARSE)
    assert len(runner.jobs) == 2


def test_moving_atoms_let_the_running_build_finish(deferring) -> None:  # noqa: F811
    """While a run plays, each surface that arrives is drawn, then the newest frame's starts."""
    from dataclasses import replace

    from chemsuite.macromolecule.ui import surface_layers

    panel, runner = deferring  # noqa: F811
    layers = panel.surface_layers
    key = _peptide(panel.session)
    count = len(runner.jobs)
    shape = layers._running[key][0]
    moved = replace(shape, place=("run", 7))
    layers._build(key, moved, None, False)
    assert len(runner.jobs) == count and not runner.jobs[-1][3].cancelled
    real = surface_layers.shape_of
    try:
        surface_layers.shape_of = lambda record, shown: moved
        runner.finish(count - 1)
        assert layers.drawn(key) is not None and len(runner.jobs) == count + 1
        assert layers._running[key][0] is moved
    finally:
        surface_layers.shape_of = real


def test_see_through_layers_go_back_to_front(panel) -> None:  # noqa: F811
    """A pocket inside its protein's surface is drawn first, from any side."""
    session, view = panel.session, panel.view
    pocket = surfaces.of_pocket(session, surfaces.site_of(session, "1ATP", _atp()))
    whole = surfaces.of_protein(session, "1ATP")
    for made in (pocket, whole):
        session.surfaces.change(made.key, options=COARSE)
    layers = [view._layers[layer(whole.key)], view._layers[layer(pocket.key)]]
    for _ in range(6):
        view.camera.turn(1.0, 0.4)
        assert view._back_to_front(layers) == layers[::-1]


# -- a pocket in focus ----------------------------------------------------------------------------
def test_a_focused_pockets_wall_does_not_fade(panel) -> None:  # noqa: F811
    from chemsuite.macromolecule.look import scene

    session = panel.session
    whole = surfaces.of_protein(session, "1ATP").key
    session.focus("1ATP", _atp())
    surfaces.of_pocket(session, surfaces.site_of(session, "1ATP", _atp()))
    pocket = panel.surface_layers.drawn("s2")
    ghost = session.display("1ATP").ghost
    assert ghost[pocket.mesh.owner].any()  # some of it is of residues past the site
    assert (pocket.look[:, 4] < scene.GHOST).all()
    assert (panel.surface_layers.drawn(whole).look[:, 4] >= scene.GHOST).any()


# -- the pane -------------------------------------------------------------------------------------
@pytest.fixture
def pane(panel, qtbot):  # noqa: F811
    from chemsuite.macromolecule.ui.surfaces import SurfacesPanel

    framed: list = []
    widget = SurfacesPanel(panel.session, framed.append)
    widget.framed = framed
    qtbot.addWidget(widget)
    yield widget
    widget.close_panel()


def _new(pane, *path: str) -> None:
    pane.fill_new()
    menu = pane.making
    for title in path[:-1]:
        menu = action_in(menu, title).menu()
    action_in(menu, path[-1]).trigger()


def test_the_pane_makes_lists_and_ticks_surfaces(pane, panel) -> None:  # noqa: F811
    session = panel.session
    pane.fill_new()
    assert not action_in(pane.making, "Selection").isEnabled()
    assert not pane.settings.isEnabled()
    _new(pane, "Chain", "Chain I")
    assert [r.name for r in pane.chosen()] == ["Chain I"] and pane.settings.isEnabled()
    pane.change_options(quality="coarse")
    session.select_text("resi 10-20")
    _new(pane, "Selection")
    ligand = structure("1atp.cif.gz").residue_label(_atp())
    _new(pane, "Ligand Pocket", ligand)
    top = pane.rows.topLevelItem(0)
    assert top.text(0) == "1ATP" and top.childCount() == 3
    assert [top.child(i).text(0) for i in range(3)] == ["Chain I", "Selection", "ATP Pocket"]
    assert "within 5 Å" in top.child(2).toolTip(0) and top.child(2).text(1) == "Hydrophobicity"
    _new(pane, "Near Selection")
    assert [r.name for r in pane.chosen()] == ["Near Selection"]
    pane.remove()
    top = pane.rows.topLevelItem(0)
    top.child(0).setCheckState(0, Qt.CheckState.Unchecked)
    assert not session.surfaces.get("s1").visible
    assert top.checkState(0) == Qt.CheckState.PartiallyChecked
    top.setCheckState(0, Qt.CheckState.Unchecked)
    assert not any(r.visible for r in session.surfaces)
    top.setCheckState(0, Qt.CheckState.Checked)
    assert all(r.visible for r in session.surfaces)


def test_the_settings_are_the_chosen_rows(pane, panel) -> None:  # noqa: F811
    session = panel.session
    one = _peptide(session)
    two = session.surfaces.duplicate(one).key
    pane.choose([one])
    pane.color.setCurrentIndex(pane.color.findData("chain"))
    pane.color.activated.emit(pane.color.currentIndex())
    assert session.surfaces.get(one).scheme == "chain" != session.surfaces.get(two).scheme
    pane.choose([two])
    assert pane.color.currentData() == session.surfaces.get(two).scheme
    pane.rows.clearSelection()
    pane.rows.topLevelItem(0).setSelected(True)  # the protein: all of its surfaces
    pane.style_.setCurrentIndex(pane.style_.findData(skin.DOTS))
    pane.style_.activated.emit(pane.style_.currentIndex())
    assert {r.style for r in session.surfaces} == {skin.DOTS}
    pane.change_options(kind=surface.VDW)
    assert not pane.probe.isEnabled() and not pane.reach.isEnabled()


def test_a_single_color_is_asked_for(pane, panel, monkeypatch) -> None:  # noqa: F811
    from PySide6.QtGui import QColor
    from PySide6.QtWidgets import QColorDialog

    key = _peptide(panel.session)
    pane.choose([key])
    before = panel.session.surfaces.get(key)
    pane.color.setCurrentIndex(pane.color.findData(skin.FLAT))
    monkeypatch.setattr(QColorDialog, "getColor", lambda *a: QColor())  # canceled
    pane.color.activated.emit(pane.color.currentIndex())
    assert panel.session.surfaces.get(key) == before
    assert pane.color.currentData() == before.scheme
    pane.color.setCurrentIndex(pane.color.findData(skin.FLAT))
    monkeypatch.setattr(QColorDialog, "getColor", lambda *a: QColor(255, 0, 0))
    pane.color.activated.emit(pane.color.currentIndex())
    changed = panel.session.surfaces.get(key)
    assert changed.scheme == skin.FLAT and changed.rgb == (1.0, 0.0, 0.0)


def test_rename_duplicate_remove_select_and_frame(pane, panel) -> None:  # noqa: F811
    session = panel.session
    key = _peptide(session)
    pane.choose([key])
    row = pane.rows.topLevelItem(0).child(0)
    row.setText(0, "Inhibitor")
    assert session.surfaces.get(key).name == "Inhibitor"
    row.setText(0, " ")
    assert session.surfaces.get(key).name == "Inhibitor" == row.text(0)
    pane.duplicate()
    assert [r.name for r in pane.chosen()] == ["Inhibitor 2"]
    pane.select_atoms()
    shown = session.display("1ATP")
    assert np.array_equal(shown.selected, session.surfaces.get(key).mask(shown))
    pane.frame()
    assert len(pane.framed[0]) == shown.selected.sum()
    pane.remove()
    assert [r.name for r in session.surfaces] == ["Inhibitor"]
    pane.rows.topLevelItem(0).setSelected(True)
    pane.remove()
    assert pane.rows.topLevelItemCount() == 0 and not pane.settings.isEnabled()


def test_the_pane_follows_a_session_opened_in_place(pane, panel) -> None:  # noqa: F811
    session = panel.session
    key = _peptide(session)
    state = session.state()
    session.surfaces.forget(key)
    surfaces.of_protein(session, "1ATP")
    session.set_state(state)
    top = pane.rows.topLevelItem(0)
    assert [top.child(i).text(0) for i in range(top.childCount())] == ["Chain I"]
    top.child(0).setCheckState(0, Qt.CheckState.Unchecked)
    assert not session.surfaces.get(key).visible


def test_a_proteins_rows_go_and_come_with_it(pane, panel, table) -> None:  # noqa: F811
    _peptide(panel.session)
    table.undo()
    assert pane.rows.topLevelItemCount() == 0
    table.redo()
    assert pane.rows.topLevelItem(0).childCount() == 1


def test_clicking_a_color_of_the_legend_changes_it(pane, panel, monkeypatch) -> None:  # noqa: F811
    from PySide6.QtGui import QColor
    from PySide6.QtWidgets import QColorDialog

    session, layers = panel.session, panel.surface_layers
    assert not pane.legend.legend.entries
    one = _peptide(session, scheme="chain")
    two = session.surfaces.duplicate(one).key
    three = session.surfaces.duplicate(one).key
    session.surfaces.change(three, scheme="hydrophobicity")
    session.surfaces.change(two, palette=(("chain", "E", (0.0, 0.0, 1.0)),))
    atoms = session.display("1ATP").colours.copy()
    pane.choose([one, two, three])
    assert list(pane.legend.buttons) == ["I"] and pane.reset_button.isEnabled()  # two's
    drawn, button = layers.drawn(one), pane.legend.buttons["I"]
    before = session.surfaces.get(one)
    monkeypatch.setattr(QColorDialog, "getColor", lambda *a: QColor())  # canceled
    button.click()
    assert session.surfaces.get(one) == before
    monkeypatch.setattr(QColorDialog, "getColor", lambda *a: QColor(255, 0, 0))
    button.click()
    assert pane.legend.buttons["I"] is button
    assert pane.legend.legend.entries[0].rgb == (1.0, 0.0, 0.0)
    assert layers.drawn(one) is drawn and np.allclose(drawn.look[:, :3], (1, 0, 0))
    assert session.surfaces.get(two).own_colors() == {"E": (0.0, 0.0, 1.0), "I": (1.0, 0.0, 0.0)}
    assert not session.surfaces.get(three).own_colors()  # colored another way
    assert np.array_equal(session.display("1ATP").colours, atoms)
    pane.choose([one])
    pane.reset_button.click()
    assert not session.surfaces.get(one).palette and not pane.reset_button.isEnabled()
    session.surfaces.change(one, scheme=skin.FLAT)
    pane.legend.buttons[skin.FLAT].click()
    assert session.surfaces.get(one).rgb == (1.0, 0.0, 0.0)


def test_a_pockets_legend_has_every_color_drawn(pane, panel) -> None:  # noqa: F811
    session = panel.session
    record = surfaces.of_pocket(session, surfaces.site_of(session, "1ATP", _atp()))
    session.surfaces.change(record.key, options=COARSE, scheme="element", reach=3.0)
    pane.choose([record.key])
    drawn = np.unique(panel.surface_layers.drawn(record.key).look[:, :3], axis=0)
    said = np.array([e.rgb for e in pane.legend.legend.entries])
    assert all(np.isclose(said, c, atol=1e-5).all(axis=1).any() for c in drawn)


def test_a_long_legend_scrolls_and_a_short_one_does_not(qtbot) -> None:
    from chemsuite.macromolecule.look.legend import Entry, Legend
    from chemsuite.macromolecule.ui.surface_legend import TALLEST, SurfaceLegend

    widget = SurfaceLegend()
    qtbot.addWidget(widget)
    widget.set_legend(Legend((Entry("A", "Chain A", (1.0, 0.0, 0.0)),)))
    widget.show()
    assert widget._scroll.height() == widget._inside.sizeHint().height() < TALLEST
    many = tuple(Entry(str(n), f"Chain {n}", (1.0, 0.0, 0.0)) for n in range(60))
    widget.set_legend(Legend(many))
    assert widget._scroll.height() == TALLEST and len(widget.buttons) == 60


def test_the_legend_follows_an_edit_of_the_protein(pane, panel, table) -> None:  # noqa: F811
    from chemsuite.core.table import Asset, PutAsset
    from chemsuite.macromolecule.structure.select import select

    record = surfaces.of_protein(panel.session, "1ATP")
    panel.session.surfaces.change(record.key, options=COARSE, scheme="chain")
    pane.choose([record.key])
    assert set(pane.legend.buttons) == {"E", "I"}
    asset = table.assets["1ATP"]
    whole = structure("1atp.cif.gz")
    fewer = whole.subset(~select(whole, "chain I"))
    table.edit("Delete", [PutAsset("1ATP", asset, Asset("1ATP", "protein", "1ATP", fewer, {}))])
    assert set(pane.legend.buttons) == {"E"}
    table.undo()
    assert set(pane.legend.buttons) == {"E", "I"}
