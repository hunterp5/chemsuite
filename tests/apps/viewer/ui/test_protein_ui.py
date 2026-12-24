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
"""The Protein Viewer panel: session, tree, sequence strip, menus, state."""

from __future__ import annotations

from functools import cache
from pathlib import Path

import numpy as np
import pytest
from PySide6.QtCore import QObject, QPoint, Qt, Signal

from chemsuite.apps.viewer.ligands import interactions as contacts
from chemsuite.apps.viewer.look import scene
from chemsuite.apps.viewer.structure import io, store
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.apps.viewer.structure.select import SelectionError, select
from chemsuite.apps.viewer.ui.sequence_view import POLYMER
from chemsuite.core.assets import Asset, AssetStore, PutAsset

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


@cache
def structure(name: str) -> Structure:
    return io.read(DATA / name)


def add_protein(table: AssetStore, name: str, file: str, packed: bool = False) -> None:
    s = structure(file)
    payload = s.to_bytes() if packed else s
    table.edit(f"Open {name}", [PutAsset(name, None, Asset(name, "protein", name, payload, {}))])


@pytest.fixture
def table() -> AssetStore:
    t = AssetStore()
    add_protein(t, "1ATP", "1atp.cif.gz")
    return t


def menu_of(panel, title: str):
    """The viewer's menu-bar menu *title*, filled as when it opens."""
    menu = panel.menu_bar.menus()[title]  # the Sequence menu too, pinned at the right
    menu.aboutToShow.emit()
    return menu


def action_in(menu, text: str):
    return next(a for a in menu.actions() if a.text() == text)


def interactions_menu(panel):
    return action_in(menu_of(panel, "Ligand"), "Interactions").menu()


@pytest.fixture
def panel(qtbot, table, monkeypatch):
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    widget = MacromoleculePanel(table)
    qtbot.addWidget(widget)
    widget.resize(900, 600)
    return widget


# the session follows the document


def test_the_session_follows_the_documents_proteins(panel, table) -> None:
    session = panel.session
    assert [d.id for d in session.displays] == ["1ATP"]
    add_protein(table, "3HTB", "3htb.cif.gz", packed=True)  # stored bytes are decoded
    assert [d.id for d in session.displays] == ["1ATP", "3HTB"]
    assert panel.tree.topLevelItemCount() == 2
    table.undo()
    assert [d.id for d in session.displays] == ["1ATP"]
    table.redo()
    assert session.display("3HTB").structure.n_atoms == structure("3htb.cif.gz").n_atoms


def test_a_reopened_protein_keeps_its_display_when_another_arrives(qtbot) -> None:
    """A reopened document holds stored bytes: adding a protein (or any asset undo) must not
    decode it again and lose its selection and focus."""
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel

    table = AssetStore()
    add_protein(table, "1ATP", "1atp.cif.gz", packed=True)
    widget = MacromoleculePanel(table)
    qtbot.addWidget(widget)
    session = widget.session
    shown = session.display("1ATP")
    session.select_text("resn ATP")
    add_protein(table, "3HTB", "3htb.cif.gz", packed=True)
    assert session.display("1ATP") is shown and shown.selected.any()
    table.undo()
    assert session.display("1ATP") is shown


def test_hiding_a_protein_takes_it_out_of_the_scene(panel, table) -> None:
    add_protein(table, "3HTB", "3htb.cif.gz")
    session = panel.session
    both = session.scene.atom_offsets[-1]
    item = panel.tree.topLevelItem(1)
    panel.tree.press_eye(item)
    # the list is not rebuilt under Qt's feet: the row whose eye was clicked lives on
    assert panel.tree.topLevelItem(1) is item
    assert not session.display("3HTB").visible
    assert session.scene.atom_offsets[-1] == both - structure("3htb.cif.gz").n_atoms
    chains = [r.label for r in panel.sequence.strip.rows if r.kind == POLYMER]
    assert chains == ["1ATP E", "1ATP I"]  # 1ATP's chains only


# selecting


def test_the_select_menu_picks_and_there_is_no_selection_field(panel) -> None:
    from PySide6.QtWidgets import QAbstractSpinBox, QLineEdit

    session = panel.session
    action_in(menu_of(panel, "Select"), "Ligands").trigger()
    assert session.selected_count() == 31
    action_in(menu_of(panel, "Select"), "Clear Selection").trigger()
    assert session.selected_count() == 0
    action_in(menu_of(panel, "Select"), "All").trigger()
    shown = session.display("1ATP")
    assert shown.selected[shown.active].all()
    fields = [f for f in panel.findChildren(QLineEdit)
              if not isinstance(f.parent(), QAbstractSpinBox)]  # fmt: skip
    assert not fields  # the selection bar is gone


def test_saved_selections_survive_by_uid(panel) -> None:
    session = panel.session
    session.select_text("ligand")
    session.save_selection("atp")
    session.clear_selection()
    assert session.select_text("$atp") == 31
    with pytest.raises(Exception, match="not a name"):
        session.save_selection("two words")


def test_a_selection_only_changes_the_look(panel, qtbot) -> None:
    session = panel.session
    before = session.scene
    with (
        qtbot.waitSignal(panel.signals.lookChanged),
        qtbot.assertNotEmitted(panel.signals.sceneChanged),
    ):
        session.select_text("chain I")
    after = session.scene
    assert after.geometry is before.geometry and after.cartoon is before.cartoon
    selected = after.sphere_look[:, 4] == scene.SELECTED
    chain_i = session.display("1ATP").structure.atom_chain[after.geometry.atoms] == 1
    assert np.array_equal(selected, chain_i)


def test_tree_entries_select_what_they_name(panel) -> None:
    top = panel.tree.topLevelItem(0)
    labels = [top.child(i).text(0) for i in range(top.childCount())]
    assert labels[:3] == ["Chain E (336)", "Chain I (20)", "ATP E355"]
    assert "Ions (2)" in labels and "Waters (103)" in labels
    panel.tree.select_item(top.child(2))
    s = structure("1atp.cif.gz")
    assert panel.session.display("1ATP").selected.sum() == 31
    panel.tree.select_item(top.child(1))
    selected = panel.session.display("1ATP").selected
    assert np.array_equal(np.unique(s.atom_chain[selected]), [1])


def test_tree_entries_of_a_chain_without_a_name_select_it(tmp_path) -> None:
    from chemsuite.apps.viewer.structure.select import select
    from chemsuite.apps.viewer.ui.tree import residue_expression

    from ..structure.test_select import blank_chain

    s = blank_chain(tmp_path / "docked.pdb")
    ligand = s.n_residues - 1
    picked = select(s, residue_expression(s, ligand))
    assert picked.sum() == 2 and (s.residue_of[picked] == ligand).all()  # not THR 1


def test_tree_entries_of_a_segment_select_it(tmp_path) -> None:
    from chemsuite.apps.viewer.structure.select import select
    from chemsuite.apps.viewer.ui.tree import residue_expression

    from ..structure.test_select import segmented

    s = segmented(tmp_path / "md.pdb")
    picked = select(s, residue_expression(s, 46))  # THR 1 of PROB
    assert picked.sum() == 7 and (s.residue_of[picked] == 46).all()


def test_clicking_letters_selects_residues(panel, qtbot) -> None:
    strip = panel.sequence.strip
    row = strip.rows[0]
    first = int(np.flatnonzero(row.sequence.modeled)[0])

    def point(position: int) -> QPoint:
        return QPoint(strip.label_width + position * strip.cell + 2, strip.line + 2)

    qtbot.mouseClick(strip, Qt.MouseButton.LeftButton, pos=point(first))
    shown = panel.session.display("1ATP")
    s = shown.structure
    residues = np.unique(s.residue_of[shown.selected])
    assert residues.tolist() == [int(row.sequence.residue_at[first])]
    qtbot.mouseClick(strip, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.ShiftModifier,
                     pos=point(first + 4))  # fmt: skip
    assert len(np.unique(s.residue_of[shown.selected])) == 5
    # a missing residue (the unmodeled start) selects nothing new
    missing = int(np.flatnonzero(~row.sequence.modeled)[0])
    qtbot.mouseClick(strip, Qt.MouseButton.LeftButton, pos=point(missing))
    assert not shown.selected.any()


def test_clicks_in_the_view_select_atoms_residues_and_chains(panel) -> None:
    session = panel.session
    shown = session.display("1ATP")
    s = shown.structure
    atom = int(np.flatnonzero(s.name == "CA")[20])
    residue = (s.residue_of == s.residue_of[atom]) & shown.active
    # under a cartoon no atom is drawn: a click there takes the residue
    assert shown.styles[atom] == scene.HIDDEN
    panel._clicked(atom, Qt.KeyboardModifier.NoModifier)
    assert np.array_equal(shown.selected, residue)
    session.show_as(scene.STICK)  # the residue drawn: now a click takes one atom
    panel._clicked(atom, Qt.KeyboardModifier.NoModifier)
    assert np.flatnonzero(shown.selected).tolist() == [atom]
    panel._clicked(atom + 1, Qt.KeyboardModifier.ShiftModifier)
    assert np.flatnonzero(shown.selected).tolist() == [atom, atom + 1]
    panel._double_clicked(atom)
    assert np.array_equal(shown.selected, residue)
    panel._clicked(atom, Qt.KeyboardModifier.AltModifier)
    assert np.array_equal(shown.selected, (s.atom_chain == 0) & shown.active)
    panel._clicked(-1, Qt.KeyboardModifier.NoModifier)
    assert session.selected_count() == 0


# showing


def test_show_hide_and_color_act_on_the_selection(panel, qtbot) -> None:
    session = panel.session
    session.select_text("chain I")
    with qtbot.waitSignal(panel.signals.sceneChanged):
        session.show_as(scene.SPACEFILL)
    shown = session.display("1ATP")
    chain_i = shown.structure.atom_chain == 1
    assert (shown.styles[chain_i & shown.active] == scene.SPACEFILL).all()
    session.show_cartoon(False)
    assert not shown.cartoon[shown.structure.chain_of == 1].any()
    session.select_text("ligand")
    session.show_surface(True)
    (kept,) = session.surfaces.of("1ATP")
    drawn = panel.surface_layers.drawn(kept.key)
    assert set(np.unique(drawn.mesh.owner)) <= set(np.flatnonzero(
        shown.structure.atom_kind == 2).tolist())  # fmt: skip
    session.color((1.0, 0.0, 1.0))
    assert np.allclose(shown.colors[shown.structure.atom_kind == 2, :3], (1, 0, 1))


def test_hydrogens_follow_their_atom_and_the_choice(qtbot, monkeypatch) -> None:
    from PySide6.QtWidgets import QMenu

    from chemsuite.apps.viewer.ui.menus import fill_hydrogens
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    table = AssetStore()
    add_protein(table, "1D3Z", "1d3z_2models.cif.gz")  # NMR: it has hydrogens
    panel = MacromoleculePanel(table)
    qtbot.addWidget(panel)
    session = panel.session
    nmr = session.display("1D3Z")
    s = nmr.structure
    session.select_text("resi 10-20")
    session.show_as(scene.STICK)

    def drawn(text: str) -> int:
        atoms = select(s, text)
        return int(np.isin(session.scene.geometry.atoms, np.flatnonzero(atoms)).sum())

    polar, nonpolar = "resi 10-20 and hydrogen and name H", "resi 10-20 and name HA"
    assert drawn(polar) > 0 and drawn(nonpolar) == 0  # the default: polar ones
    menu = QMenu()
    fill_hydrogens(menu, session)
    assert [a.text() for a in menu.actions() if a.isChecked()] == ["Polar Hydrogens"]
    session.show_hydrogens("all")
    assert drawn(nonpolar) == len(np.flatnonzero(select(s, nonpolar)))
    session.show_hydrogens("none")
    assert drawn("hydrogen") == 0
    assert nmr.styles[select(s, polar)].max() == scene.STICK  # styles are never rewritten


def test_label_layout_goes_front_to_back_and_skips_overlaps() -> None:
    from chemsuite.apps.viewer.ui import labels

    boxes = np.array([[0, 0, 50, 10], [10, 5, 50, 10], [100, 0, 50, 10], [200, 0, 50, 10]])
    depth = np.array([5.0, 1.0, 3.0, 40.0])
    assert labels.layout(boxes, depth).tolist() == [1, 2, 3]  # 0 hides behind 1
    assert labels.layout(boxes, depth, near=2.0, far=30.0).tolist() == [2, 0]  # in the slab
    assert labels.layout(boxes, -depth).tolist() == []  # behind the camera
    many = np.array([[i * 60.0, 0, 50, 10] for i in range(400)])
    assert len(labels.layout(many, np.arange(400.0))) == labels.MAX_LABELS


def test_residues_and_atoms_are_labeled_and_kept_by_uid(panel, table, qtbot) -> None:
    from chemsuite.apps.viewer.workspace.session import ATOM_LABEL, RESIDUE_LABEL

    session = panel.session
    s = structure("1atp.cif.gz")
    session.select_text("chain E and resi 72")
    with qtbot.waitSignal(panel.signals.labelsChanged):
        session.label(RESIDUE_LABEL)
    positions, texts = session.labeled()
    ca = np.flatnonzero(select(s, "chain E and resi 72 and name CA"))[0]
    assert texts == ["LYS 72"] and np.allclose(positions[0], s.xyz(0)[ca])
    session.select_text("resn ATP and name N6")
    session.label(ATOM_LABEL)
    session.select_text("resn ATP")
    session.label(RESIDUE_LABEL)  # a ligand's label sits in its middle
    positions, texts = session.labeled()
    assert texts == ["LYS 72", "N6", "ATP 355"]
    atp = select(s, "resn ATP") & s.active()
    assert np.allclose(positions[2], s.xyz(0)[atp].mean(axis=0), atol=1e-4)
    session.focus("1ATP", int(s.residue_of[np.flatnonzero(atp)[0]]))
    assert "LYS 72" in session.labeled()[1]  # in the pocket: not faded
    session.select_text("chain E and resi 200")
    session.label(RESIDUE_LABEL)
    assert "GLU 200" not in session.labeled()[1]  # faded by the focus
    state = panel.state()
    again = type(panel)(table)
    qtbot.addWidget(again)
    again.set_state(state)
    assert again.session.labels == session.labels
    session.clear_labels()
    assert session.labeled()[1] == []
    again.set_state({"session": {"labels": [["1ATP", "x", "atom"], ["1ATP", 3, "bond"], 7]}})
    assert again.session.labels == {}


def test_the_overlay_draws_labels_without_overlaps(panel) -> None:
    from chemsuite.apps.viewer.workspace.session import ATOM_LABEL

    panel.view.resize(800, 600)
    panel.overlay.resize(800, 600)
    panel.view.fit()
    panel.session.select_text("resn ATP")
    panel.session.label(ATOM_LABEL)
    boxes, texts = panel.overlay.placed_labels()
    assert 0 < len(texts) <= 31
    for i in range(len(boxes)):
        x, y, w, h = boxes[i]
        others = np.delete(boxes, i, axis=0)
        assert not (
            (others[:, 0] < x + w) & (x < others[:, 0] + others[:, 2])
            & (others[:, 1] < y + h) & (y < others[:, 1] + others[:, 3])
        ).any()  # fmt: skip
    panel.overlay.grab()  # paints without error


def test_the_context_menu_offers_what_was_clicked(panel) -> None:
    from chemsuite.apps.viewer.ui.menus import context_menu

    s = structure("1atp.cif.gz")
    atom = int(np.flatnonzero(s.atom_kind == 2)[0])
    menu = context_menu(
        panel.session, atom, panel, frame=panel.frame_selection, center=panel.center_selection
    )
    titles = [a.text() for a in menu.actions()]
    assert titles[0] == s.atom_label(atom)
    assert titles[2:6] == ["Select", "Focus", "Center", "Frame Selection"]
    select = action_in(menu, "Select").menu()
    assert [a.text() for a in select.actions() if a.text()] == [
        "Ligand", "Chain", "Residues Within 5 Å", "Add Ligand", "Add Chain", "Clear Selection",
    ]  # fmt: skip
    action_in(select, "Residues Within 5 Å").trigger()
    assert panel.session.selected_count() > 31
    empty = context_menu(
        panel.session, -1, panel, frame=panel.frame_selection, center=panel.center_selection
    )
    assert [a.text() for a in empty.actions()][:3] == ["Select", "Focus", "Center"]
    assert [a.text() for a in action_in(empty, "Select").menu().actions() if a.text()] == [
        "All", "Clear Selection",
    ]  # fmt: skip


def _right_click(panel, atom: int):
    from chemsuite.apps.viewer.ui.menus import context_menu

    return context_menu(panel.session, atom, panel, frame=panel.frame_selection,
                        center=panel.center_selection, copy_as=panel.copy_selection,
                        panel=panel)  # fmt: skip


def _titles(menu) -> list[str]:
    return [a.text() for a in menu.actions() if a.text()]


def test_the_context_menu_calls_a_ligand_a_ligand(panel) -> None:
    session = panel.session
    atom = _atp_atom("N6")
    session.select_text("resn ATP")
    count = session.selected_count()
    menu = _right_click(panel, atom)
    titles = _titles(menu)
    assert "Delete Ligand" in titles and "Residue Group" not in titles
    assert "Delete Atom" not in titles and "Delete Residue" not in titles
    assert _titles(action_in(menu, "Label").menu()) == ["Ligand", "Atom"]
    assert "Rename Ligand…" in _titles(action_in(menu, "Edit Selection").menu())
    before = session.display("1ATP").structure
    session.clear_selection()  # it deletes what was clicked, selected or not
    action_in(_right_click(panel, atom), "Delete Ligand").trigger()
    after = session.display("1ATP").structure
    assert before.n_atoms - after.n_atoms == count and "ATP" not in after.res_name


def test_the_context_menu_deletes_a_residue_unless_a_ligand_is_selected(panel) -> None:
    s = panel.session.display("1ATP").structure
    atom = int(np.flatnonzero(s.atom_kind == 0)[0])
    titles = _titles(_right_click(panel, atom))
    assert {"Delete Atom", "Delete Residue", "Residue Group"} <= set(titles)
    panel.session.select_text("resn ATP")
    assert not [t for t in _titles(_right_click(panel, atom)) if t.startswith("Delete")]
    panel.session.select_text("resn ATP or resi 72")
    assert {"Delete Atom", "Delete Residue"} <= set(_titles(_right_click(panel, atom)))


@pytest.mark.parametrize(("kind", "word"), [(3, "Water"), (4, "Ion")])
def test_the_context_menu_names_waters_and_ions(panel, kind: int, word: str) -> None:
    s = panel.session.display("1ATP").structure
    menu = _right_click(panel, int(np.flatnonzero(s.atom_kind == kind)[0]))
    assert _titles(action_in(menu, "Select").menu())[0] == word
    assert [t for t in _titles(menu) if t.startswith("Delete")] == [f"Delete {word}"]


def test_the_context_menu_focuses_a_residue_a_chain_or_the_selection(panel) -> None:
    from chemsuite.apps.viewer.ui.menus import context_menu

    session = panel.session
    shown = session.display("1ATP")
    s = shown.structure

    def focus(atom: int):
        menu = context_menu(session, atom, panel, frame=panel.frame_selection,
                            center=panel.center_selection)  # fmt: skip
        return action_in(menu, "Focus").menu()

    lysine = int(np.flatnonzero((s.res_name == "LYS") & (s.res_seq == 72))[0])
    atom = s.atoms_of(lysine).start
    assert not action_in(focus(atom), "Selection").isEnabled()
    assert not action_in(focus(atom), "Clear Focus").isEnabled()
    action_in(focus(atom), "Residue").trigger()
    assert set(session.focus_area) == {"1ATP"} and panel.view.slab[1] < 1e8
    assert panel.view.ghost_near > 0  # nothing faded hides the residue
    action_in(focus(atom), "Clear Focus").trigger()
    assert not session.has_focus and panel.view.slab[1] > 1e8
    action_in(focus(atom), "Chain").trigger()
    assert len(session.focus_area["1ATP"]) > 2000
    session.select_text("resi 72+91 and protein")
    action_in(focus(-1), "Selection").trigger()
    assert len(session.focus_area["1ATP"]) == session.selected_count()
    assert action_in(focus(-1), "Clear Focus").isEnabled()
    ligand = focus(_atp_atom("N6"))
    assert ligand.actions()[0].text() == "Ligand"
    ligand.actions()[0].trigger()
    assert session.focused_residue() is not None and not session.focus_area


def test_center_moves_the_view_without_turning_or_zooming(panel) -> None:
    from chemsuite.apps.viewer.ui.menus import context_menu

    center = action_in(menu_of(panel, "View"), "Center Selection")
    assert not center.isEnabled()  # nothing selected
    panel.view.fit()
    camera = panel.view.camera
    turned, distance = camera.rotation.copy(), camera.distance
    panel.session.select_text("resn ATP")
    menu = context_menu(panel.session, -1, panel, frame=panel.frame_selection,
                        center=panel.center_selection)  # fmt: skip
    action_in(menu, "Center").trigger()
    camera = panel.view.camera
    shown = panel.session.display("1ATP")
    atoms = shown.xyz[shown.selected]
    assert np.allclose(camera.center, (atoms.min(axis=0) + atoms.max(axis=0)) / 2)
    assert np.array_equal(camera.rotation, turned) and camera.distance == distance
    assert not panel.view.auto_fitting and not panel.session.has_focus
    near, far = camera.clip_range()  # and nothing drawn is cut away
    _xy, depth = camera.project(panel.view.extent()[0], 900, 600)
    assert depth.max() < far and (near < depth.min() or near == pytest.approx(distance * 0.02))


def test_the_context_menu_labels_the_ligand_or_the_atom(panel) -> None:
    s = structure("1atp.cif.gz")
    atom = int(np.flatnonzero(s.atom_kind == 2)[0])
    menu = _right_click(panel, atom)
    labels = action_in(menu, "Label").menu()
    action_in(labels, "Ligand").trigger()
    assert panel.session.labeled()[1] == ["ATP 355"]
    action_in(labels, "Atom").trigger()
    assert panel.session.labeled()[1] == ["ATP 355", str(s.name[atom])]
    gone = {"Measure From Here", "Add Ligand to Table", "Copy Ligand SMILES"}
    assert not gone & set(_titles(menu))


def test_copy_selection_as_offers_smiles_for_ligands_alone(panel) -> None:
    from PySide6.QtGui import QGuiApplication

    atom = _atp_atom("PG")
    assert not action_in(_right_click(panel, atom), "Copy Selection As").isEnabled()
    panel.session.select_text("chain E and resi 100")
    copying = action_in(_right_click(panel, atom), "Copy Selection As").menu()
    assert _titles(copying) == ["PDB", "mmCIF", "SMILES"]
    assert action_in(copying, "PDB").isEnabled()
    assert not action_in(copying, "SMILES").isEnabled()
    panel.session.select_text("resn ATP")
    for menu in (_right_click(panel, atom), menu_of(panel, "Edit")):
        QGuiApplication.clipboard().clear()
        action_in(action_in(menu, "Copy Selection As").menu(), "SMILES").trigger()
        assert QGuiApplication.clipboard().text().startswith("Nc1")


def test_around_adds_what_lies_near_the_selection(panel) -> None:
    from chemsuite.apps.viewer.ui.select_menu import AROUND

    session = panel.session
    around = action_in(menu_of(panel, "Select"), "Around")
    assert not around.isEnabled()  # nothing selected
    session.select_text("resn ATP")
    atp = session.selected_count()
    around = action_in(menu_of(panel, "Select"), "Around").menu()
    titles = [a.text() for a in around.actions() if a.text()]
    assert len(titles) == 2 * len(AROUND) and titles[1] == "Residues Within 5 Å"
    next(a for a in around.actions() if a.text() == "Residues Within 5 Å").trigger()
    shown = session.display("1ATP")
    s = shown.structure
    grown = session.selected_count()
    assert grown > atp
    for residue in np.unique(s.residue_of[shown.selected]):  # whole residues
        span = s.atoms_of(int(residue))
        assert shown.selected[span][shown.active[span]].all()
    with pytest.raises(SelectionError):
        session.save_selection("selection")


def test_alternate_locations_can_be_switched(qtbot, monkeypatch) -> None:
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    t = AssetStore()
    add_protein(t, "3HTB", "3htb.cif.gz")
    panel = MacromoleculePanel(t)
    qtbot.addWidget(panel)
    shown = panel.session.display("3HTB")
    residue = next(iter(shown.structure.default_altlocs))
    other = "B" if shown.structure.default_altlocs[residue] == "A" else "A"
    span = shown.structure.atoms_of(residue)
    panel.session.choose_altloc("3HTB", residue, other)
    visible = shown.styles[span] != scene.HIDDEN
    assert set(shown.structure.altloc[span][visible]) <= {"", other}


def test_switching_the_residue_at_a_shared_place_shows_the_other_one(qtbot, monkeypatch) -> None:
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    t = AssetStore()
    add_protein(t, "1EJG", "1ejg_microhet.cif.gz")
    panel = MacromoleculePanel(t)
    qtbot.addWidget(panel)
    shown = panel.session.display("1EJG")
    s = shown.structure
    pro, ser = (int(r) for r in np.flatnonzero(s.res_seq == 22))
    top = panel.tree.topLevelItem(0)
    assert top.child(0).text(0) == "Chain A (10)"  # places, not residues
    shown.styles[s.atoms_of(pro)] = scene.STICK
    panel.session.choose_altloc("1EJG", pro, "B")
    assert (shown.styles[s.atoms_of(pro)] == scene.HIDDEN).all()
    span = s.atoms_of(ser)
    backbone = np.isin(s.name[span], ["N", "CA", "C", "O"]) & (s.altloc[span] == "B")
    assert (shown.styles[span][backbone] == scene.STICK).all()  # SER takes PRO's style
    panel.session.choose_altloc("1EJG", ser, "A")
    panel.session.choose_altloc("1EJG", pro, "C")  # the latest pick wins, on either residue
    assert shown.active[s.atoms_of(ser)].any() and not shown.active[s.atoms_of(pro)].any()
    assert shown.altlocs == {pro: "C"}


# saving and the GPU fallback


def test_framing_a_residue_centers_it_with_its_surroundings(panel) -> None:
    from chemsuite.apps.viewer.ui.panel import AROUND

    shown = panel.session.display("1ATP")
    whole = panel.view.camera.radius
    atoms = shown.xyz[shown.structure.residue_of == 40]
    panel.frame_atoms(atoms)
    camera = panel.view.camera
    assert np.linalg.norm(camera.center - atoms.mean(axis=0)) < 1.0
    assert AROUND - 1.5 <= camera.radius < whole


def test_the_panel_reopens_as_it_was(panel, table, qtbot, monkeypatch) -> None:
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    session = panel.session
    session.select_text("chain I")
    session.show_as(scene.STICK)
    session.color_by("chain", everything=True)
    session.save_selection("peptide")
    panel.view.camera.zoom(0.5)
    state = panel.state()
    monkeypatch.setattr(graphics, "_problem", None)
    again = MacromoleculePanel(table)
    qtbot.addWidget(again)
    again.set_state(state)
    old, new = session.display("1ATP"), again.session.display("1ATP")
    assert np.array_equal(old.styles, new.styles)
    assert np.array_equal(old.cartoon, new.cartoon)
    assert new.scheme == "chain"
    assert again.session.named == session.named
    assert again.view.camera.distance == pytest.approx(panel.view.camera.distance)


def test_the_models_bar_shows_only_while_a_shown_protein_has_several(panel, table) -> None:
    bar = panel.models_bar
    assert not bar.isVisibleTo(panel)  # 1ATP has one model
    add_protein(table, "1D3Z", "1d3z_2models.cif.gz")
    assert bar.isVisibleTo(panel)
    assert bar.count.text() == "of 2" and bar.position.value() == 1
    assert not bar._protein_action.isVisible()  # one protein to step: no list
    panel.session.set_visible("1D3Z", False)
    assert not bar.isVisibleTo(panel)


def test_stepping_models_moves_the_atoms_and_keeps_the_selection(panel, table, qtbot) -> None:
    add_protein(table, "1D3Z", "1d3z_2models.cif.gz")
    session, bar = panel.session, panel.models_bar
    nmr = session.display("1D3Z")
    session.select_text("resi 10-20")
    selected = session.selected_count()
    assert not bar.previous.isEnabled() and bar.next.isEnabled()
    bar.next.trigger()
    assert nmr.model == 1 and bar.position.value() == 2 and bar.slider.value() == 1
    drawn = session.scene
    d = drawn.displays.index(nmr)
    start, stop = drawn.atom_offsets[d], drawn.atom_offsets[d + 1]
    own = (drawn.pick_atoms >= start) & (drawn.pick_atoms < stop)
    local = drawn.pick_atoms[own] - start
    assert own.any() and np.allclose(drawn.pick_centers[own], nmr.structure.xyz(1)[local])
    assert session.selected_count() == selected
    assert bar.previous.isEnabled() and not bar.next.isEnabled()
    bar.position.setValue(1)  # typed: back to the first
    assert nmr.model == 0
    panel.models_bar.slider.setValue(1)
    assert nmr.model == 1
    state = panel.state()
    again = type(panel)(table)
    qtbot.addWidget(again)
    again.set_state(state)
    assert again.session.display("1D3Z").model == 1
    assert again.models_bar.position.value() == 2


def test_playing_loops_and_stops_when_the_protein_goes(panel, table) -> None:
    add_protein(table, "1D3Z", "1d3z_2models.cif.gz")
    bar, nmr = panel.models_bar, panel.session.display("1D3Z")
    bar.play.setChecked(True)
    assert bar.playing and bar.play.text() == "Pause"
    bar._tick()
    bar._tick()
    assert nmr.model == 0  # 0 → 1 → back to 0
    table.undo()  # the protein is gone
    assert not bar.playing and not bar.play.isChecked()


def test_the_list_picks_which_protein_the_bar_steps(panel, table) -> None:
    add_protein(table, "1D3Z", "1d3z_2models.cif.gz")
    add_protein(table, "1D3Z-2", "1d3z_2models.cif.gz")
    bar = panel.models_bar
    assert bar._protein_action.isVisible() and bar.protein.count() == 2
    bar.protein.setCurrentIndex(1)
    bar.next.trigger()
    assert panel.session.display("1D3Z-2").model == 1
    assert panel.session.display("1D3Z").model == 0


class _Job(QObject):
    done = Signal()

    def __init__(self) -> None:
        super().__init__()
        self.canceled = False

    def cancel(self) -> None:
        self.canceled = True


class _Runner:
    """Holds background work until a test finishes it, in any order."""

    def __init__(self) -> None:
        self.jobs: list[tuple[str, object, object, _Job]] = []

    def __call__(self, label, work, on_done) -> _Job:
        job = _Job()
        self.jobs.append((label, work, on_done, job))
        return job

    def finish(self, index: int) -> None:
        _label, work, on_done, job = self.jobs[index]
        on_done(work(job))
        job.done.emit()


@pytest.fixture
def deferring(qtbot, table, monkeypatch):
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    runner = _Runner()
    widget = MacromoleculePanel(table, run=runner)
    qtbot.addWidget(widget)
    return widget, runner


def test_interactions_are_found_in_the_background(deferring) -> None:
    panel, runner = deferring
    session = panel.session
    session.show_interactions(True)
    assert not len(session.scene.lines.triangles)
    runner.finish(0)
    assert len(session.scene.lines.triangles)


def test_work_for_a_protein_that_went_is_ignored(deferring, table) -> None:
    panel, runner = deferring
    panel.session.select_text("all")
    panel.session.show_surface(True)
    assert len(runner.jobs) == 1
    table.undo()  # the protein is gone before its surface arrives
    runner.finish(0)
    assert panel.session.displays == [] and not panel.surface_layers.busy()


def test_closing_the_viewer_cancels_its_work(deferring) -> None:
    panel, runner = deferring
    panel.session.select_text("all")
    panel.session.show_surface(True)
    assert len(runner.jobs) == 1
    panel.close()
    assert runner.jobs[0][3].canceled


def test_state_for_a_protein_not_loaded_yet_waits_for_it(qtbot, monkeypatch) -> None:
    from chemsuite.apps.viewer.look.display import runs
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    t = AssetStore()
    panel = MacromoleculePanel(t)
    qtbot.addWidget(panel)
    n = structure("1crn.cif.gz").n_atoms
    panel.set_state({"session": {"proteins": {"1CRN": {"styles": runs(np.full(n, 4))}}}})
    add_protein(t, "1CRN", "1crn.cif.gz")
    assert (panel.session.display("1CRN").styles == scene.SPACEFILL).all()


def test_bad_state_is_ignored(panel) -> None:
    panel.set_state({"session": {"proteins": {"1ATP": {"styles": [1, 2, 3], "scheme": "x"}}},
                     "columns": "junk", "camera": {"distance": "far"}})  # fmt: skip
    shown = panel.session.display("1ATP")
    assert len(shown.styles) == shown.structure.n_atoms and shown.scheme == "element"


def test_without_3d_the_view_says_why_and_the_rest_works(qtbot, table, monkeypatch) -> None:
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", graphics.TURNED_OFF)
    panel = MacromoleculePanel(table)
    qtbot.addWidget(panel)
    assert panel.view is None
    assert panel.views.currentWidget().text() == f"⚠ {graphics.TURNED_OFF}"
    assert panel.session.select_text("ligand")
    panel.frame_selection()
    panel.reset_view()
    assert "camera" not in panel.state()


def test_a_view_that_fails_when_drawn_is_replaced(panel, monkeypatch) -> None:
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    panel.view.failed.emit()
    assert panel.view is None
    assert panel.views.currentWidget().text().startswith("⚠")


def test_stored_proteins_round_trip_through_a_session_file(tmp_path) -> None:
    from chemsuite.apps.viewer.workspace import file

    t = AssetStore()
    add_protein(t, "1ATP", "1atp.cif.gz")  # held as a Structure, written as bytes
    path = tmp_path / "protein.cspx"
    file.save(path, t.assets.values(), None)
    (back,) = file.read(path).assets
    restored = store.unpack(back.data())
    assert np.array_equal(restored.uid, structure("1atp.cif.gz").uid)


# pocket work: interactions, focus, measurements


def _atp_atom(name: str) -> int:
    s = structure("1atp.cif.gz")
    return int(np.flatnonzero((s.res_name[s.residue_of] == "ATP") & (s.name == name))[0])


def test_interactions_of_the_ligands_or_the_selection(panel) -> None:
    session = panel.session
    action_in(interactions_menu(panel), "Show Interactions").trigger()  # nothing selected: ligands
    assert action_in(interactions_menu(panel), "Show Interactions").isChecked()
    shown = session.display("1ATP")
    s = shown.structure
    assert np.array_equal(shown.query, s.res_kind[s.residue_of] == 2)
    assert len(session.scene.lines) > 0
    assert "interactions" in panel.view.mesh_names
    session.select_text("chain I")
    session.show_interactions()
    assert np.array_equal(shown.query, s.atom_chain == 1)
    action_in(interactions_menu(panel), "Show Interactions").trigger()
    assert not action_in(interactions_menu(panel), "Show Interactions").isChecked()
    assert not shown.query.any()
    assert len(session.scene.lines) == 0


def test_protein_interactions_have_a_switch_of_their_own(panel) -> None:
    session = panel.session
    shown = session.display("1ATP")
    s = shown.structure
    amino = s.res_kind[s.residue_of] == 0
    assert not action_in(interactions_menu(panel), "Backbone Hydrogen Bonds").isChecked()
    action_in(interactions_menu(panel), "Show Protein Interactions").trigger()
    assert session.protein_interactions_shown and not session.interactions_shown
    assert np.array_equal(shown.protein_query, amino)  # nothing selected: all of it
    lines = len(session.scene.lines)
    action_in(interactions_menu(panel), "Backbone Hydrogen Bonds").trigger()
    assert session.backbone_hbonds_shown and len(session.scene.lines) > lines > 0
    session.select_text("chain I")
    session.show_protein_interactions()
    assert np.array_equal(shown.protein_query, amino & (s.atom_chain == 1))
    session.select_text("resn ATP")  # no amino acid selected: all of it
    session.show_protein_interactions()
    assert np.array_equal(shown.protein_query, amino)
    session.show_interactions()
    action_in(interactions_menu(panel), "Show Protein Interactions").trigger()
    assert session.interactions_shown and not session.protein_interactions_shown


def test_the_context_menu_toggles_the_interactions_and_their_types(panel) -> None:
    session = panel.session
    menu = _right_click(panel, _atp_atom("PG"))
    titles = _titles(menu)
    assert "Render Style" in titles and "Show" not in titles
    assert not {"Show Interactions", "Hide Interactions"} & set(titles)
    sub = action_in(menu, "Interactions").menu()
    offered = [a.text() for a in sub.actions()]
    assert offered == [a.text() for a in interactions_menu(panel).actions()]
    shown = action_in(sub, "Show Interactions")
    assert not shown.isChecked()
    shown.trigger()
    assert session.interactions_shown
    kind, title = next(iter(contacts.NAMES.items()))
    action_in(sub, title).trigger()
    assert not session.interaction_kind_shown(kind)
    shown.trigger()  # the same open menu turns them off again
    assert not session.interactions_shown


def test_show_strength_puts_collars_on_the_interaction_lines(panel) -> None:
    session = panel.session
    session.show_interactions()
    worn = len(session.scene.lines)
    strength = action_in(interactions_menu(panel), "Show Strength")
    assert strength.isChecked()  # the collars are on at first
    strength.trigger()
    assert not action_in(interactions_menu(panel), "Show Strength").isChecked()
    assert not session.display("1ATP").show_strength and len(session.scene.lines) < worn
    action_in(interactions_menu(panel), "Show Strength").trigger()
    assert len(session.scene.lines) == worn


def test_view_interaction_types_hides_a_kind(panel) -> None:
    from chemsuite.apps.viewer.ligands import interactions as it

    session = panel.session
    session.show_interactions()
    kinds = interactions_menu(panel)
    unticked = [title for title in it.NAMES.values() if not action_in(kinds, title).isChecked()]
    assert unticked == ["Salt Bridge", "Hydrophobic", "Metal"]
    assert it.WATER_BRIDGE in session.scene.interactions[0].kind.tolist()
    action_in(kinds, "Water Bridge").trigger()
    assert not session.interaction_kind_shown(it.WATER_BRIDGE)
    assert it.WATER_BRIDGE not in session.scene.interactions[0].kind.tolist()
    assert len(session.scene.lines) > 0  # the others still drawn
    kinds = interactions_menu(panel)
    assert not action_in(kinds, "Water Bridge").isChecked()
    action_in(kinds, "Water Bridge").trigger()
    assert it.WATER_BRIDGE in session.scene.interactions[0].kind.tolist()


def test_hovering_an_atom_names_its_interactions(panel) -> None:
    """What the pointer is over goes in the strip's right zone, so it never overwrites the
    message in the left one saying what just happened."""
    panel.status.setText("Prepared 1ATP")
    panel.session.show_interactions()
    panel._hovered("1ATP", _atp_atom("N6"))
    said = panel.status.detail.text()
    assert "Hydrogen Bond" in said and "GLU 121/O" in said
    assert panel.status.text() == "Prepared 1ATP"  # the message is still there
    panel._hovered("no such protein", 0)
    assert panel.status.detail.text() == "" and panel.status.text() == "Prepared 1ATP"


def test_focus_shows_the_pocket_and_fades_the_rest(panel, qtbot) -> None:
    session = panel.session
    s = structure("1atp.cif.gz")
    atp = int(s.residue_of[_atp_atom("N6")])
    with qtbot.waitSignal(panel.signals.focusChanged):
        session.focus("1ATP", atp)
    shown = session.display("1ATP")
    pocket = ~shown.ghost
    assert pocket[s.residue_of == atp].all()
    for residue in np.unique(s.residue_of[pocket]):  # whole residues, never half faded
        span = s.atoms_of(int(residue))
        assert pocket[span][shown.active[span]].all(), s.residue_label(int(residue))
    site = np.unique(s.residue_of[pocket & (s.res_kind[s.residue_of] == 0)])
    assert {"LYS", "GLU", "VAL"} <= set(s.res_name[site].tolist()) and len(site) < 40
    assert (
        shown.styles[pocket & shown.active & (s.res_kind[s.residue_of] == 0)] == scene.WIRE
    ).all()  # thinner than the ligand
    assert (shown.styles[(s.residue_of == atp) & shown.active] == scene.STICK).all()
    assert shown.query[s.residue_of == atp].all() and len(session.scene.lines) > 0
    ions = s.res_kind[s.residue_of] == 4
    assert pocket[ions].all()  # both Mn bind the phosphates
    far_waters = (s.res_kind[s.residue_of] == 3) & ~pocket
    assert far_waters.any() and (shown.styles[far_waters] == scene.HIDDEN).all()
    near, far = panel.view.slab
    assert 0 < far - near < 60
    fog_start, fog_end = panel.view.fog
    assert near < fog_start < fog_end == pytest.approx(far)  # the back half of the pocket fades
    # faded structure in front of the ligand is cut: from just in front of the ATP's nearest atom
    _xy, depth = panel.view.camera.project(
        shown.xyz[s.residue_of == atp], panel.view.width(), panel.view.height()
    )
    cut = panel.view.ghost_near
    assert near <= cut < depth.min() and cut == pytest.approx(max(depth.min() - 1.5, near))
    panel.view.camera.zoom(0.5)
    panel.view.camera_changed()
    assert panel.view.slab != (near, far)  # the slab follows the camera
    assert panel.view.ghost_near != cut  # and so does the cut
    session.clear_focus()
    assert not shown.ghost.any() and panel.view.slab[1] > 1e8 and panel.view.fog is None
    assert panel.view.ghost_near == 0.0


def test_the_binding_site_picks_whole_residues(panel) -> None:
    from chemsuite.apps.viewer.ui.select_menu import PICKS

    session = panel.session
    for title in ("Binding Site", "Ligands and Binding Site"):
        session.select_text(dict(PICKS)[title])
        shown = session.display("1ATP")
        s = shown.structure
        for residue in np.unique(s.residue_of[shown.selected & (s.res_kind[s.residue_of] == 0)]):
            span = s.atoms_of(int(residue))
            assert shown.selected[span][shown.active[span]].all(), (title, s.residue_label(residue))


def test_the_focus_menu_lists_the_ligands(panel) -> None:
    ligand = menu_of(panel, "Ligand")
    focus = action_in(ligand, "Focus").menu()
    assert [a.text() for a in focus.actions()] == ["E/ATP 355"]
    focus.actions()[0].trigger()
    assert panel.session.focused_residue() is not None
    ligand = menu_of(panel, "Ligand")
    assert action_in(ligand, "Focus").menu().actions()[0].isChecked()


def test_measuring_takes_the_clicks(panel) -> None:
    session = panel.session
    a, b, c = _atp_atom("PG"), _atp_atom("PB"), _atp_atom("PA")
    session.measure(2)
    panel._clicked(a, Qt.KeyboardModifier.NoModifier)
    assert session.picked and session.selected_count() == 0  # not a selection
    panel._clicked(b, Qt.KeyboardModifier.NoModifier)
    assert len(session.measurements) == 1 and not session.picked
    (points, text), = session.measured()  # fmt: skip
    assert text.endswith(" Å") and 2.5 < float(text.split()[0]) < 3.5
    assert panel.overlay.labels()[0][1] == text
    session.measure(3)
    for atom in (a, b, c):
        panel._clicked(atom, Qt.KeyboardModifier.NoModifier)
    assert session.measured()[1][1].endswith("°")
    panel._escape()
    assert session.measuring == 0
    panel._clicked(a, Qt.KeyboardModifier.NoModifier)
    assert session.selected_count() > 0  # selecting again
    session.clear_measurements()
    assert session.measured() == []


def test_pocket_work_reopens_as_it_was(panel, table, qtbot, monkeypatch) -> None:
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    session = panel.session
    atp = int(structure("1atp.cif.gz").residue_of[_atp_atom("N6")])
    session.focus("1ATP", atp)
    session.measure(2)
    panel._clicked(_atp_atom("PG"), Qt.KeyboardModifier.NoModifier)
    panel._clicked(_atp_atom("PB"), Qt.KeyboardModifier.NoModifier)
    state = panel.state()
    monkeypatch.setattr(graphics, "_problem", None)
    again = MacromoleculePanel(table)
    qtbot.addWidget(again)
    again.resize(900, 600)
    again.set_state(state)
    old, new = session.display("1ATP"), again.session.display("1ATP")
    assert np.array_equal(old.ghost, new.ghost) and np.array_equal(old.query, new.query)
    assert again.session.measured()[0][1] == session.measured()[0][1]
    assert again.session.focused == session.focused
    assert again.view.slab[1] < 1e8


def test_bad_pocket_state_is_ignored(panel) -> None:
    measurements = [[["1ATP", 1]], "junk", [["1ATP", "y"]]]
    panel.set_state({"session": {"focused": ["1ATP", "x"], "measurements": measurements}})
    assert panel.session.focused is None
    assert panel.session.measurements == [(("1ATP", 1),)]


def test_every_part_built_in_the_background_has_a_job_title() -> None:
    from chemsuite.apps.viewer.look import display
    from chemsuite.apps.viewer.ui import builds

    assert set(display.DEFERRED) <= set(builds.TITLES)


# the polish pass: selection feedback, keys, light and dark


def test_the_tree_shows_what_is_selected(panel) -> None:
    from PySide6.QtCore import Qt

    tree = panel.tree
    top = tree.topLevelItem(0)
    chain_e, chain_i = top.child(0), top.child(1)
    panel.session.select_text("chain I and polymer")
    assert chain_i.background(0).style() != Qt.BrushStyle.NoBrush  # all of it: highlighted
    assert chain_e.background(0).style() == Qt.BrushStyle.NoBrush and not chain_e.font(0).bold()
    assert top.font(0).bold()  # some of the protein
    panel.session.clear_selection()
    assert chain_i.background(0).style() == Qt.BrushStyle.NoBrush and not top.font(0).bold()


@pytest.mark.slow
def test_the_viewers_own_keys_while_focus_is_inside(panel, qtbot) -> None:
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QGuiApplication

    from chemsuite.ui.shell.windows import ToolWindow

    window = ToolWindow(panel, "Protein Viewer", name=lambda: "", menu_bar=panel.menu_bar)
    with qtbot.waitActive(window):  # a shortcut needs its window active
        window.show()
        window.activateWindow()
    panel.tree.setFocus()
    qtbot.keyClick(panel.tree, Qt.Key.Key_A, Qt.KeyboardModifier.ControlModifier)
    shown = panel.session.display("1ATP")
    assert shown.selected[shown.active].all()
    panel.session.select_text("ligand")
    qtbot.keyClick(panel.tree, Qt.Key.Key_C, Qt.KeyboardModifier.ControlModifier)
    assert QGuiApplication.clipboard().text().count("HETATM") == 31
    framed: list[int] = []
    panel.frame_selection = lambda: framed.append(1)
    qtbot.keyClick(panel.tree, Qt.Key.Key_F)
    assert framed == [1]
    panel.setParent(None)  # the fixture's panel outlives the window


def test_the_sequence_strip_by_keyboard(panel, qtbot) -> None:
    from PySide6.QtCore import Qt

    strip = panel.sequence.strip
    shown = panel.session.display("1ATP")
    s = shown.structure
    modeled = np.flatnonzero(strip.rows[0].sequence.residue_at >= 0)
    at = int(modeled[0]) + 3  # the first residues of the sequence are not in the model
    strip.setFocus()
    for _ in range(at):
        qtbot.keyClick(strip, Qt.Key.Key_Right)
    assert strip._cursor == (0, at) and not shown.selected.any()
    qtbot.keyClick(strip, Qt.Key.Key_Return)
    first = np.unique(s.residue_of[shown.selected])
    assert len(first) == 1 and first[0] == strip.residue_at(0, at)
    for _ in range(2):
        qtbot.keyClick(strip, Qt.Key.Key_Right, Qt.KeyboardModifier.ShiftModifier)
    assert len(np.unique(s.residue_of[shown.selected])) == 3
    qtbot.keyClick(strip, Qt.Key.Key_Down)
    assert strip._cursor[0] == 1
    qtbot.keyClick(strip, Qt.Key.Key_End)
    assert strip._cursor == (1, len(strip.rows[1].letters) - 1)


def test_the_view_follows_light_and_dark(panel) -> None:
    from PySide6.QtGui import QColor, QPalette

    if panel.view is None:
        return
    panel.set_background("theme")
    dark = QPalette(panel.palette())
    dark.setColor(QPalette.ColorRole.Base, QColor(20, 20, 24))
    panel.setPalette(dark)
    assert panel.view.background == QColor(20, 20, 24)


def test_the_view_starts_black_with_light_labels(panel) -> None:
    from PySide6.QtGui import QColor

    assert panel.background == "black"
    panel.set_background("grey")
    panel.set_view_state({})  # a document saved before the background was kept
    assert panel.background == "black"
    if panel.view is None:
        return
    assert panel.view.background == QColor(0, 0, 0)
    inks = panel.overlay.inks()
    assert inks.base().color() == QColor(0, 0, 0) and inks.text().color() == QColor(255, 255, 255)
    panel.set_background("white")
    assert panel.overlay.inks().text().color() == QColor(0, 0, 0)


def test_closing_the_viewer_window_lets_go_of_the_document(qtbot, table, monkeypatch) -> None:
    """Closing the window must unsubscribe the session: a deleted session left listening
    raised on the next table change, and the listeners after it never heard of the change."""
    from PySide6.QtCore import QCoreApplication, QEvent

    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics
    from chemsuite.ui.shell.windows import ToolWindow

    monkeypatch.setattr(graphics, "_problem", None)
    stopped = []
    panel = MacromoleculePanel(table, watch_current=lambda follow: lambda: stopped.append(True))
    window = ToolWindow(panel, "Protein Viewer", name=lambda: "Kinases",
                        menu_bar=panel.menu_bar, on_close=panel.close_panel)  # fmt: skip
    assert window.windowTitle() == "Protein Viewer — Kinases"
    assert window.menuBar() is panel.menu_bar
    window.show()
    window.close()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    assert stopped == [True]
    heard = []
    table.subscribe_assets(heard.append)
    add_protein(table, "2ATP", "1atp.cif.gz")
    assert heard


def test_the_menu_bar_holds_every_command(panel) -> None:
    from chemsuite.apps.viewer.ui.menubar import MENUS

    assert [a.text() for a in panel.menu_bar.actions()] == list(MENUS)
    display = [a.text() for a in menu_of(panel, "Display").actions() if a.text()]
    assert display == ["Show", "Hide", "Color", "Label", "Hydrogens", "Surfaces", "Density",
                       "Measure"]  # fmt: skip
    ligand = [a.text() for a in menu_of(panel, "Ligand").actions() if a.text()]
    assert ligand == ["Focus", "Interactions", "Torsions",
                      "Pharmacophores", "Ligands to Table", "Interactions to Table"]  # fmt: skip
    simulation = [a.text() for a in menu_of(panel, "Simulation").actions() if a.text()]
    assert simulation == ["Dock…", "Rescore Poses…", "Ligand Strain…", "Build System…",
                          "Restraints", "Simulate…", "Systems", "Simulations"]  # fmt: skip
    select = menu_of(panel, "Select")
    action_in(select, "All").trigger()
    assert panel.session.selected_count() == panel.session.display("1ATP").active.sum()
    assert action_in(menu_of(panel, "Edit"), "Copy").isEnabled()


def test_the_menus_show_their_tooltips(panel) -> None:
    for title in ("File", "Display", "Structure", "Ligand", "Simulation", "View", "Sequence"):
        assert menu_of(panel, title).toolTipsVisible(), title
    around = action_in(menu_of(panel, "Select"), "Around")
    assert around.toolTip() == "Add what lies near the selection to it"


def test_the_panels_menu_ticks_what_is_open(panel) -> None:
    def structures():
        return action_in(action_in(menu_of(panel, "View"), "Panels").menu(), "Structures List")

    assert structures().isChecked()
    structures().trigger()
    assert panel.structures.is_folded() and not structures().isChecked()
    structures().trigger()
    assert not panel.structures.is_folded() and structures().isChecked()


def test_folding_the_structures_list_gives_the_view_its_width_and_keeps_its_height(
    panel, qtbot
) -> None:
    panel.resize(1000, 700)
    panel.show()
    qtbot.waitUntil(lambda: panel.views.height() > 500)
    before, sizes = panel.views.size(), panel.columns.sizes()
    assert panel.structures.header.text() == "Structures"
    panel.structures.header.click()
    qtbot.waitUntil(lambda: panel.views.width() > before.width() + 100)
    assert panel.views.height() == before.height()
    assert panel.tree.isHidden() and panel.structures.header.isVisible()  # the strip opens it
    saved = panel.state()
    assert saved["structures_folded"] is True and saved["columns"] == sizes
    panel.structures.header.click()
    qtbot.waitUntil(lambda: panel.views.width() == before.width())
    assert not panel.tree.isHidden() and panel.views.height() == before.height()
    panel.set_state(saved)
    assert panel.structures.is_folded()


def test_the_structures_list_runs_the_views_full_height_and_folds_to_a_thin_strip(
    panel, qtbot
) -> None:
    from chemsuite.ui.shell.metrics import HEADER_HEIGHT

    def rows(widget) -> tuple[int, int]:
        top = widget.mapTo(panel, QPoint(0, 0)).y()
        return top, top + widget.height()

    panel.resize(1000, 700)
    panel.show()
    qtbot.waitUntil(lambda: panel.views.height() > 500)
    top, bottom = rows(panel.views)
    assert rows(panel.structures.header) == (top, top + HEADER_HEIGHT)
    assert rows(panel.tree) == (top + HEADER_HEIGHT, bottom)
    assert panel.tree.width() == panel.structures.width()
    panel.structures.fold(True)
    qtbot.waitUntil(lambda: panel.structures.width() < 20)
    assert panel.views.mapTo(panel, QPoint(0, 0)).x() == panel.structures.width()  # no gap
    assert rows(panel.structures.header) == (top, bottom)  # the whole strip is the button
    strip = [panel.columns.childAt(x, 300) for x in range(panel.structures.width())]
    assert all(under is panel.structures.header for under in strip)  # not the splitter's handle
    beside = panel.columns.childAt(panel.structures.width(), 300)
    assert beside is not panel.columns.handle(1)


def test_a_viewer_saved_with_its_list_folded_reopens_so(qtbot, table) -> None:
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel

    panel = MacromoleculePanel(table)
    qtbot.addWidget(panel)
    panel.set_state({"columns": [310, 590], "structures_folded": True})
    assert panel.state()["columns"] == [310, 590]
    panel.resize(910, 600)
    panel.show()
    qtbot.waitUntil(lambda: panel.views.width() > 700)
    assert panel.state()["columns"] == [310, 590]
    panel.structures.fold(False)
    qtbot.waitUntil(lambda: abs(panel.structures.width() - 310) < 12)


def test_the_structures_list_cannot_be_dragged_away_altogether(panel) -> None:
    panel.resize(1000, 700)
    panel.show()
    panel.columns.setSizes([0, 1000])
    assert panel.columns.sizes()[0] > 0


# figures: export size, background, projection, depth cue


def test_export_image_sizes_keep_the_views_shape(panel, qtbot) -> None:
    from chemsuite.apps.viewer.ui.export import ExportImageDialog
    from chemsuite.ui.widgets.export_image import CENTIMETERS, INCHES, MAX_PIXELS

    panel.view.resize(400, 300)
    dialog = ExportImageDialog(panel)
    qtbot.addWidget(dialog)
    assert dialog.pixel_size() == (800, 600)  # twice the view
    dialog.width.setValue(1000)
    assert dialog.height.value() == 750 and dialog.primary.text() == "Export 1,000 × 750 px"
    dialog.height.setValue(300)
    assert dialog.width.value() == 400
    dialog.units.set_value(INCHES)  # 400 px at 300 dpi
    assert dialog.width.value() == pytest.approx(400 / 300, abs=0.01)
    dialog.width.setValue(2.0)
    assert dialog.pixel_size() == (600, 450)
    dialog.units.set_value(CENTIMETERS)
    assert dialog.width.value() == pytest.approx(5.08, abs=0.01)
    dialog.dpi.setValue(600)
    assert dialog.pixel_size() == (1200, 900)
    dialog.units.set_value("px")
    dialog.width.setValue(MAX_PIXELS + 1)
    assert "At most" in dialog.status.text() and not dialog.primary.isEnabled()


def test_the_view_menu_sets_background_projection_and_depth_cue(panel) -> None:
    from PySide6.QtGui import QColor

    view = menu_of(panel, "View")
    background = action_in(view, "Background").menu()
    action_in(background, "Black").trigger()
    assert panel.view.background == QColor(0, 0, 0) and panel.background == "black"
    action_in(view, "Orthographic").trigger()
    assert panel.view.camera.orthographic
    action_in(menu_of(panel, "View"), "Depth Cue").trigger()
    assert not panel.view.depth_cue
    view = menu_of(panel, "View")
    assert action_in(view, "Orthographic").isChecked()
    assert not action_in(view, "Depth Cue").isChecked()
    state = panel.state()
    panel.set_background("theme")
    panel.set_orthographic(False)
    panel.set_depth_cue(True)
    assert panel.view.background == panel.palette().base().color()
    panel.set_state(state)
    assert panel.background == "black" and panel.view.camera.orthographic
    assert not panel.view.depth_cue


def test_the_pinned_sequence_menu_keeps_its_shortcut(panel, qtbot) -> None:
    from PySide6.QtCore import Qt

    from chemsuite.ui.shell.windows import ToolWindow

    window = ToolWindow(panel, "Protein Viewer", name=lambda: "", menu_bar=panel.menu_bar)
    with qtbot.waitActive(window):  # a shortcut needs its window active
        window.show()
        window.activateWindow()
    panel.tree.setFocus()
    qtbot.keyClick(panel.tree, Qt.Key.Key_L, Qt.KeyboardModifier.ControlModifier
                   | Qt.KeyboardModifier.ShiftModifier)  # fmt: skip
    assert panel.sequence_shown()
    panel.setParent(None)  # the fixture's panel outlives the window
