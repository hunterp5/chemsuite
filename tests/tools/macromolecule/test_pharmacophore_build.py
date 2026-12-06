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
"""Tools ▸ Pharmacophore…: building one from the ligand the pocket is showing."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from chemsuite.app.document.tools import ToolContext
from chemsuite.pharmacophore import model as m
from chemsuite.tools.macromolecule import common, pharmacophore, tool
from chemsuite.tools.macromolecule.document_host import DocumentHost
from chemsuite.tools.macromolecule.pharmacophore_dialog import (
    LIGAND,
    POCKET,
    SELECTION,
    PharmacophoreDialog,
)
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[2] / "data" / "protein"


@pytest.fixture
def pocket(window, qtbot, monkeypatch):
    """T4 lysozyme with 2-propylphenol (JZ4) in its cavity, the ligand focused."""
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = ToolContext(window)
    job = common.open_protein(DocumentHost(ctx), [str(DATA / "3htb.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    session = tool.macromolecule_workspace(ctx).session()
    shown = session.display("3HTB")
    s = shown.structure
    (residue,) = np.flatnonzero(s.res_name == "JZ4")[:1]  # res_name is per residue
    session.focus("3HTB", int(residue))
    return ctx


def _dialog(ctx: ToolContext, source: str) -> PharmacophoreDialog:
    dialog = PharmacophoreDialog(DocumentHost(ctx))
    dialog.source.set_value(source)
    return dialog


def _ran(dialog: PharmacophoreDialog, qtbot) -> None:
    job = dialog.run()
    assert job is not None
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)


def test_the_focused_ligand_is_what_the_dialog_builds_from(pocket) -> None:
    held = pharmacophore.pocket(DocumentHost(pocket))
    assert not isinstance(held, str)
    assert held.protein == "3HTB" and "JZ4" in held.label
    dialog = _dialog(pocket, POCKET)
    assert dialog.problem() == ""
    assert dialog.name.text() == f"{held.label} site"
    assert dialog.verb() == "Build Pharmacophore"


def test_the_pocket_builds_the_interactions_with_their_exclusion_volumes(pocket, qtbot) -> None:
    dialog = _dialog(pocket, POCKET)
    dialog.radius.setValue(0.8)
    _ran(dialog, qtbot)
    store = tool.macromolecule_workspace(pocket).pharmacophores
    (kept,) = tuple(store)
    assert kept.protein == "3HTB"
    assert kept.hypothesis.made == m.FROM_RECEPTOR
    assert kept.hypothesis.features
    assert {round(one.radius, 2) for one in kept.hypothesis.exclusions} == {0.8}
    panel = pocket.find_panel("protein-pharmacophores")  # kept and listed in the one step
    assert panel is not None and panel.rows.topLevelItemCount() == 1


def test_the_pocket_can_be_built_without_exclusion_volumes(pocket, qtbot) -> None:
    dialog = _dialog(pocket, POCKET)
    dialog.exclusions.setChecked(False)
    _ran(dialog, qtbot)
    (kept,) = tuple(tool.macromolecule_workspace(pocket).pharmacophores)
    assert kept.hypothesis.exclusions == ()


def test_the_ligand_alone_builds_everything_it_could_do_and_no_walls(pocket, qtbot) -> None:
    dialog = _dialog(pocket, LIGAND)
    assert dialog.problem() == ""
    assert dialog.name.text().endswith(" ligand")
    _ran(dialog, qtbot)
    (kept,) = tuple(tool.macromolecule_workspace(pocket).pharmacophores)
    assert kept.hypothesis.made == m.FROM_LIGAND
    assert kept.hypothesis.features and kept.hypothesis.exclusions == ()


def test_the_selection_builds_only_the_part_that_is_picked(pocket, qtbot) -> None:
    session = tool.macromolecule_workspace(pocket).session()
    dialog = _dialog(pocket, SELECTION)
    assert dialog.problem() == "Select the atoms the features sit on"
    shown = session.display("3HTB")
    s = shown.structure
    ligand = s.res_name[s.residue_of] == "JZ4"
    ring = ligand & (s.element == 8)  # the phenol's oxygen
    session.select({"3HTB": ring})
    assert dialog.problem() == ""  # the dialog follows the viewer while it is open
    _ran(dialog, qtbot)
    (kept,) = tuple(tool.macromolecule_workspace(pocket).pharmacophores)
    assert kept.hypothesis.made == m.FROM_SELECTION
    kinds = {one.kind for one in kept.hypothesis.features}
    # what the one oxygen carries, and nothing of the ring or the propyl it was not picked with
    assert kinds and kinds <= {m.DONOR, m.ACCEPTOR, m.METAL}
    assert kept.hypothesis.exclusions == ()


def test_the_dialog_says_what_is_missing_rather_than_building_nothing(window, monkeypatch) -> None:
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = ToolContext(window)
    assert pharmacophore.pocket(DocumentHost(ctx)) == "Open a protein in the viewer first"
    dialog = PharmacophoreDialog(DocumentHost(ctx))
    assert dialog.problem() == "Open a protein in the viewer first"
    assert dialog.run() is None  # nothing to build from: no job
    dialog.done(0)


def test_an_unfocused_pocket_has_no_ligand_in_hand(pocket) -> None:
    session = tool.macromolecule_workspace(pocket).session()
    session.clear_focus()
    held = pharmacophore.pocket(DocumentHost(pocket))
    assert isinstance(held, str) and "Focus a ligand" in held
    assert PharmacophoreDialog(DocumentHost(pocket)).problem() == held


def test_a_name_the_chemist_typed_is_kept_as_the_ligand_changes(pocket) -> None:
    dialog = _dialog(pocket, POCKET)
    dialog.name.setText("hinge")
    dialog._typed("hinge")
    dialog.source.set_value(LIGAND)
    assert dialog.name.text() == "hinge"
    dialog.name.clear()
    dialog._typed("")
    dialog.source.set_value(POCKET)
    assert dialog.name.text().endswith(" site")  # emptied, the suggestion comes back


def test_closing_the_dialog_unhooks_it_from_the_session(pocket) -> None:
    """The window keeps a closed dialog alive, so the hooks must come off in ``done``."""
    dialog = PharmacophoreDialog(DocumentHost(pocket))
    assert dialog._stops
    dialog.done(0)
    assert dialog._stops == []
    tool.macromolecule_workspace(pocket).session().selectionChanged.emit()  # nothing listening


def test_the_row_showing_its_own_3d_ligand_is_the_ligand_in_hand(pocket, qtbot) -> None:
    """A pose stands in for a focused ligand: the pharmacophore is built where it is drawn and
    kept with the protein it is drawn in."""
    from rdkit import Chem

    from chemsuite.macromolecule.chem import ligands
    from chemsuite.tools.macromolecule.rows import LIGAND_COLUMN, PROTEIN_COLUMN

    session = tool.macromolecule_workspace(pocket).session()
    s = session.display("3HTB").structure
    (residue,) = np.flatnonzero(s.res_name == "JZ4")[:1]
    mol = ligands.to_mol(s, int(residue)).mol  # the crystal ligand, as a row's own pose
    pocket.add_rows({"Name": ["propylphenol"], PROTEIN_COLUMN: ["3HTB"],
                     LIGAND_COLUMN: [Chem.MolToMolBlock(mol)]}, "Add",
                    structures=(LIGAND_COLUMN,))  # fmt: skip
    oid = int(pocket.table.oids[-1])
    assert session.show_pose("3HTB", mol, oid)
    held = pharmacophore.pocket(DocumentHost(pocket))
    assert not isinstance(held, str)
    assert held.protein == "3HTB"  # kept with the protein, not with the pose
    assert held.smiles  # the row's molecule knows the bond orders
    dialog = _dialog(pocket, POCKET)
    assert dialog.problem() == ""
    _ran(dialog, qtbot)
    (kept,) = tuple(tool.macromolecule_workspace(pocket).pharmacophores)
    assert kept.protein == "3HTB" and kept.hypothesis.features
    drawn = np.array([one.center for one in kept.hypothesis.features])
    posed = np.array(mol.GetConformer().GetPositions())
    assert np.abs(drawn - posed.mean(axis=0)).max() < 15.0  # in the frame it is drawn in


def test_the_options_are_the_pockets_so_a_ligand_build_hides_them(pocket) -> None:
    dialog = _dialog(pocket, POCKET)
    assert dialog.more.isVisibleTo(dialog)
    assert dialog.more.is_row_visible(dialog.radius)
    dialog.exclusions.setChecked(False)  # no walls, nothing to set about them
    assert not dialog.more.is_row_visible(dialog.radius)
    dialog.exclusions.setChecked(True)
    dialog.source.set_value(LIGAND)
    assert not dialog.more.isVisibleTo(dialog)  # an empty folded section is just a header
    dialog.source.set_value(SELECTION)
    assert not dialog.more.isVisibleTo(dialog)
    dialog.source.set_value(POCKET)
    assert dialog.more.isVisibleTo(dialog)


def test_picking_a_ligands_atoms_is_enough_without_focusing_it(pocket, qtbot) -> None:
    """Choosing what the features sit on is itself a way of saying which ligand is meant."""
    session = tool.macromolecule_workspace(pocket).session()
    s = session.display("3HTB").structure
    session.clear_focus()
    assert isinstance(pharmacophore.pocket(DocumentHost(pocket)), str)
    ligand = s.res_name[s.residue_of] == "JZ4"
    session.select({"3HTB": ligand & (s.element == 8)})
    held = pharmacophore.pocket(DocumentHost(pocket))
    assert not isinstance(held, str)
    assert "JZ4" in held.label and held.selected.sum() == 1
    dialog = _dialog(pocket, SELECTION)
    assert dialog.problem() == ""
    _ran(dialog, qtbot)
    (kept,) = tuple(tool.macromolecule_workspace(pocket).pharmacophores)
    assert kept.hypothesis.made == m.FROM_SELECTION and kept.hypothesis.features


def test_a_pharmacophore_with_an_edited_feature_survives_being_saved(pocket, qtbot) -> None:
    from dataclasses import replace

    from chemsuite.macromolecule.workspace.pharmacophores import Kept

    _ran(_dialog(pocket, POCKET), qtbot)
    store = tool.macromolecule_workspace(pocket).pharmacophores
    (kept,) = tuple(store)
    (directed,) = [
        index for index, one in enumerate(kept.hypothesis.features) if one.direction is not None
    ][:1]
    edited = replace(
        kept.hypothesis.features[directed],
        angle=kept.hypothesis.features[directed].angle + m.ANY_DIRECTION,
        label="hinge",
        optional=True,
        tolerance=1.7,
    )
    assert store.set_feature(kept.id, directed, edited)
    store.set_feature_visible(kept.id, directed, False)
    again = Kept.from_json(store.get(kept.id).to_json())
    assert again.protein == kept.protein and again.name == store.get(kept.id).name
    assert len(again.hypothesis.features) == len(kept.hypothesis.features)
    assert np.allclose(  # a saved center is rounded to four places, which is 0.1 pm
        [one.center for one in again.hypothesis.features],
        [one.center for one in store.get(kept.id).hypothesis.features],
        atol=1e-4,
    )
    back = again.hypothesis.features[directed]
    assert not back.directed and back.angle == edited.angle
    assert np.allclose(back.direction, edited.direction, atol=1e-4)  # the vector is kept
    assert back.label == "hinge" and back.optional and back.tolerance == pytest.approx(1.7)
    assert again.hidden == frozenset({directed})
