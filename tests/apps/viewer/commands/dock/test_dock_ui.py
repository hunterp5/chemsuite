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
"""Simulation ▸ Dock… and Rescore Poses…: the dialogs, the box, and the rows a run writes.

Vina itself is stood in for here (``tests/apps/viewer/dock`` runs the real binary); these tests
are about the bridge: what the dialog asks for, and what lands in the table.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.commands import structures
from chemsuite.apps.viewer.commands.dock import dock, dock_dialog
from chemsuite.apps.viewer.commands.viewer_host import ViewerHost
from chemsuite.apps.viewer.commands.window import TOOL_ID, macromolecule_workspace, open_viewer, say
from chemsuite.apps.viewer.dock import box, export
from chemsuite.apps.viewer.dock import run as dock_run
from chemsuite.apps.viewer.dock.vina import Pose
from chemsuite.apps.viewer.prepare import pipeline
from chemsuite.apps.viewer.structure import store
from chemsuite.bridge.columns import LIGAND_COLUMN, PROTEIN_COLUMN
from chemsuite.chem.conformers import conforge, defaults
from tests.both_apps import save_and_reopen, viewer_context
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[4] / "data" / "protein"


@pytest.fixture
def opened(window, qtbot, monkeypatch):
    """Crambin in the document, prepared, with one ligand row to dock."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = viewer_context(window)
    job = structures.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    asset = viewer_context(window).store.assets["1CRN"]
    prepared = pipeline.prepare(store.as_structure(asset.payload), pipeline.Options())
    macromolecule_workspace(ctx).session().edit("Prepare", {"1CRN": prepared.structure})
    ctx.bridge.add_rows({"Name": ["ethanol"], "Ligand": ["CCO"]}, "Add", structures=("Ligand",))
    return window


def _mol() -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    return mol


@pytest.fixture
def no_vina(monkeypatch):
    """Vina stood in for: two poses a ligand, scored by rank."""

    def fake(receptor, mol, box, options=None, cancel=None, cache=None, files=None):
        return [Pose(mol, 1, -8.5, 0.0, 0.0), Pose(mol, 2, -7.25, 1.5, 2.5)]

    monkeypatch.setattr(dock_run, "dock_one", fake)
    monkeypatch.setattr(dock_run, "score_only", lambda *a, **k: -6.75)


def test_the_dialog_asks_for_a_prepared_protein(window) -> None:
    dialog = dock_dialog.DockDialog(viewer_context(window))
    assert dialog.problem() == "There are no proteins in this document"
    dialog.close()


def test_an_unprepared_protein_is_sent_to_prepare_first(window, qtbot, monkeypatch) -> None:
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = viewer_context(window)
    job = structures.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    ctx.bridge.add_rows({"Ligand": ["CCO"]}, "Add", structures=("Ligand",))
    dialog = dock_dialog.DockDialog(ctx)
    assert "prepare" in dialog.problem().lower()
    dialog.close()


def test_the_box_comes_from_the_atoms_it_is_asked_for(opened) -> None:
    dialog = dock_dialog.DockDialog(viewer_context(opened))
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    whole = dialog.box()
    assert whole is not None and whole.volume > 0
    structure = store.as_structure(viewer_context(opened).store.assets["1CRN"].payload)
    assert whole.holds(structure.xyz())
    assert [field.value() for field in dialog.center] == pytest.approx(
        [round(v, 2) for v in whole.center], abs=0.01
    )
    # nothing is focused and nothing selected, so those sources have no box to give
    dialog.source.set_value(dock_dialog.FOCUSED)
    dialog._update()
    assert dialog.box() is None
    assert "box" in dialog.problem()
    # typed numbers are taken as they stand
    dialog.source.set_value(dock_dialog.TYPED)
    dialog._update()
    for field, value in zip(dialog.center, (1.0, 2.0, 3.0), strict=True):
        field.setValue(value)
    for field in dialog.size:
        field.setValue(15.0)
    typed = dialog.box()
    assert typed is not None
    assert typed.center == pytest.approx((1.0, 2.0, 3.0))
    assert typed.size == pytest.approx((15.0, 15.0, 15.0))
    dialog.close()


def test_the_box_goes_around_a_found_pocket(opened) -> None:
    """P2: the pockets found in the protein are a box source of their own, the box around the
    alpha spheres that fill the pocket rather than the atoms lining it."""
    from chemsuite.apps.viewer.pockets import Options, find_pockets
    from chemsuite.apps.viewer.workspace.pockets import box_points, record_of

    ctx = viewer_context(opened)
    workspace = macromolecule_workspace(ctx)
    without = dock_dialog.DockDialog(ctx)
    assert not without.source.buttons[dock_dialog.POCKET].isEnabled()
    assert "Find Pockets" in without.source.buttons[dock_dialog.POCKET].toolTip()
    without.close()

    shown = workspace.session().display("1CRN")
    found = find_pockets(shown.structure, Options(samples=400, fewest_spheres=10))
    assert len(found) > 1
    workspace.pockets.put(record_of("1CRN", found))

    dialog = dock_dialog.DockDialog(ctx)
    assert dialog.source.buttons[dock_dialog.POCKET].isEnabled()
    assert dialog.pocket.count() == len(found)
    assert dialog.pocket.itemText(0).startswith("Pocket 1")
    dialog.source.set_value(dock_dialog.POCKET)
    kept = workspace.pockets.of("1CRN").found
    first = dialog.box()
    assert first == box.from_points(box_points(kept[0]), padding=dialog.padding.value())
    assert first.holds(box_points(kept[0]))
    dialog.pocket.setCurrentIndex(1)
    assert dialog.box() == box.from_points(box_points(kept[1]), padding=dialog.padding.value())
    assert dialog.box() != first
    assert [field.value() for field in dialog.center] == pytest.approx(
        [round(v, 2) for v in dialog.box().center], abs=0.01
    ), "the dialog shows the box the pocket gives"
    dialog.close()


def test_a_pocket_of_an_edited_protein_is_not_offered_as_a_box(opened) -> None:
    from chemsuite.apps.viewer.pockets import Options, find_pockets
    from chemsuite.apps.viewer.structure import edit as edits
    from chemsuite.apps.viewer.workspace.pockets import lining_atoms, record_of

    ctx = viewer_context(opened)
    workspace = macromolecule_workspace(ctx)
    session = workspace.session()
    shown = session.display("1CRN")
    found = find_pockets(shown.structure, Options(samples=400, fewest_spheres=10))
    workspace.pockets.put(record_of("1CRN", found))
    lining = lining_atoms(shown.structure, workspace.pockets.of("1CRN").found[0])
    assert session.edit("Delete", {"1CRN": edits.delete(shown.structure, lining)})

    dialog = dock_dialog.DockDialog(ctx)
    assert not dialog.source.buttons[dock_dialog.POCKET].isEnabled()
    assert dialog.pocket.count() == 0
    assert dialog.source.value() != dock_dialog.POCKET
    dialog.close()


def test_every_pose_is_kept_in_the_viewer_and_copied_to_a_row_on_request(
    opened, qtbot, no_vina
) -> None:
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    ctx = viewer_context(opened)
    dialog = dock_dialog.DockDialog(ctx)
    dialog.structure.setCurrentText("Ligand")
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    assert dialog.problem() == ""
    assert dialog.verb() == "Dock 4 Rows"  # the three rows without a ligand are skipped
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    table = opened.workspace.table
    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    assert [pose.rank for pose in panel.run.poses] == [1, 2]
    assert [pose.affinity for pose in panel.run.poses] == [-8.5, -7.25]
    assert {pose.ligand for pose in panel.run.poses} == {"ethanol"}
    assert dock.POSE_COLUMN not in table  # nothing written until asked for
    panel.rows.selectAll()
    assert len(panel.send_to_table()) == 2
    poses = [
        oid for oid in table.oids.tolist() if str(table.cell(dock.POSE_COLUMN, oid) or "") != ""
    ]
    assert len(poses) == 2  # the two poses of the one ligand row
    assert [str(table.cell(dock.POSE_COLUMN, o)) for o in poses] == ["1", "2"]
    assert [float(table.cell(dock.AFFINITY_COLUMN, o)) for o in poses] == [-8.5, -7.25]
    assert all(str(table.cell(PROTEIN_COLUMN, o)) == "1CRN" for o in poses)
    assert all(str(table.cell(dock.PARENT_COLUMN, o)) == "ethanol" for o in poses)
    # the pose is a 3D structure, so the row follows into the pocket like any ligand row
    column = table.column(LIGAND_COLUMN)
    mol = column.obj(int(table.slots_of(np.array([poses[0]]))[0]))
    assert mol is not None and mol.GetNumConformers() == 1


def test_rescoring_keeps_one_pose_a_row_in_the_viewer(opened, qtbot, no_vina) -> None:
    """A rescore is work done in the pocket, so its scores stay in the viewer's panel and
    the table is left alone until they are asked for."""
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    ctx = viewer_context(opened)
    ctx.bridge.add_rows(
        {"Name": ["pose"], "Ligand": [Chem.MolToMolBlock(_mol())]},
        "Add pose",
        structures=("Ligand",),
    )
    table = opened.workspace.table
    before = len(table.oids)
    dialog = dock_dialog.RescoreDialog(ctx)
    assert dialog.problem() == ""
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    run_poses = panel.run
    assert len(run_poses.poses) == 2  # the 2D row got a conformer, the pose taken as it stands
    assert {pose.affinity for pose in run_poses.poses} == {-6.75}
    assert dock.AFFINITY_COLUMN not in table and len(table.oids) == before
    # Copy to Table is what puts them there
    panel.rows.selectAll()
    assert len(panel.send_to_table()) == 2
    scored = [
        oid for oid in table.oids.tolist() if str(table.cell(dock.AFFINITY_COLUMN, oid) or "") != ""
    ]
    assert len(scored) == 2
    assert {float(table.cell(dock.AFFINITY_COLUMN, o)) for o in scored} == {-6.75}


def test_a_ligand_with_no_3d_gets_conformers_from_our_own_generator() -> None:
    """A SMILES or a flat drawing is never handed to Vina flat: Vina searches the rotatable
    bonds but does not build a 3D structure, so chemsuite generates the conformers."""
    flat = Chem.MolFromSmiles("CCO")
    assert flat.GetNumConformers() == 0
    grown = dock.dockable(flat, dock.conformer_settings(1))
    assert len(grown) == 1 and grown[0].GetConformer().Is3D()
    assert dock.dockable(None, dock.conformer_settings(1)) == []


def test_a_ligand_that_already_holds_3d_is_docked_as_it_stands() -> None:
    """3D input is recognized and kept — an SD record, a pose, or the Conformers tool's work —
    each conformer docked on its own, and nothing is generated for it. A cap sends the first
    that many of an ensemble: each conformer costs a whole Vina search."""
    from chemsuite.chem.conformers.etkdg import generate

    made = generate(Chem.MolFromSmiles("C1CCCCC1C(=O)O"), dock.conformer_settings(3)).mol
    assert made is not None and made.GetNumConformers() > 1
    held = dock.dockable(made, dock.conformer_settings(1))
    assert len(held) == made.GetNumConformers()
    assert all(one.GetNumConformers() == 1 and one.GetConformer().Is3D() for one in held)
    first = made.GetConformer(0).GetPositions()
    assert np.allclose(held[0].GetConformer().GetPositions(), first)
    one = dock.dockable(made, dock.conformer_settings(1), cap=1)
    assert len(one) == 1 and np.allclose(one[0].GetConformer().GetPositions(), first)


def test_docking_generates_on_generate_conformers_defaults() -> None:
    """A row with no 3D gets conformers from the shared defaults (`chem/conformers/defaults.py`):
    CONFORGE where cdpkit is installed, which is what it is in the app for, and no energy
    window. Before 2026-12-01 docking asked ETKDG for them with a 10 kcal/mol window."""
    assert defaults.default_settings(1) == dock.conformer_settings(1)
    assert dock.conformer_settings(1).energy_window is None
    assert dock.conformer_settings(0).count == 1  # never nothing to dock
    if conforge.available():
        assert dock.conformer_settings(1).method == "conforge"

    seen: list[object] = []
    real = dock.generate_conformers

    def spy(cells, settings, **kwargs):
        seen.append(settings)
        return real(cells, settings, **kwargs)

    flat = Chem.MolFromSmiles("C1CCCCC1C(=O)O")  # a ring, so a pucker is worth a conformer
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(dock, "generate_conformers", spy)
        inputs, skipped = dock.ligand_inputs([flat], ["lig"], np.array([1]), 4)
    assert skipped == 0 and inputs
    assert seen == [defaults.default_settings(4)]


def test_a_runs_conformers_are_built_in_one_pooled_batch() -> None:
    """Every ligand that needs conformers is built in a single `generate_conformers` call, so
    the work can go to worker processes. One molecule at a time in the job's own thread,
    CONFORGE and ETKDG hold the GIL that the GUI thread needs and the window freezes: asking
    1,890 FDA drugs for 100 conformers that way froze the app for hours (`ToolContext`'s
    `in_process` says why)."""
    flat = [Chem.MolFromSmiles(s) for s in ("C1CCCCC1C(=O)O", "CCCCCO", "c1ccccc1CCO")]
    batches: list[int] = []
    singles: list[object] = []
    real = dock.generate_conformers

    def spy(cells, settings, **kwargs):
        batches.append(len(cells))
        return real(cells, settings, **kwargs)

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(dock, "generate_conformers", spy)
        patch.setattr(dock, "generate", lambda *a, **k: singles.append(a))
        inputs, skipped = dock.ligand_inputs(flat, ["a", "b", "c"], np.array([1, 2, 3]), 2)
    assert skipped == 0 and inputs
    assert batches == [3]  # one call for the whole run, not one a molecule
    assert singles == []  # the per-molecule generator is never reached


def test_a_cancel_while_building_conformers_docks_nothing() -> None:
    """The conformers are built before any ligand is docked, so a cancel there has nothing
    worth keeping: it stops at once and carries no partial result. Before this the loop never
    looked at the token, and Cancel did nothing for the whole of a long run."""
    from chemsuite.core.jobs import Canceled, CancelToken

    token = CancelToken()
    token.cancel()
    with pytest.raises(Canceled) as stopped:
        dock.dockable_many([Chem.MolFromSmiles("CCCCO")], dock.conformer_settings(4), cancel=token)
    assert stopped.value.partial is None


def test_a_ligand_that_holds_conformers_keeps_them_without_generating() -> None:
    """A row that already carries 3D coordinates is docked as it stands, every conformer of
    it, and no generator runs for it."""
    made = dock.generate(Chem.MolFromSmiles("C1CCCCC1C(=O)O"), dock.conformer_settings(3)).mol
    assert made is not None and made.GetNumConformers() > 1
    calls: list[object] = []
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(dock, "generate_conformers", lambda *a, **k: calls.append(a))
        built = dock.dockable_many([made], dock.conformer_settings(3))
        capped = dock.dockable_many([made], dock.conformer_settings(1), 1)
    assert calls == []
    assert len(built[0]) == made.GetNumConformers()
    assert len(capped[0]) == 1  # a run sends only the conformers it asked for


def test_the_conformers_asked_for_are_capped(opened) -> None:
    """Vina searches the torsions itself, so conformers past a handful only re-try the
    geometry it holds fixed, and the flexible molecules that strain to reach a high count are
    what the time is spent on."""
    dialog = dock_dialog.DockDialog(viewer_context(opened))
    assert dialog.conformers.maximum() == dock_dialog.MAX_CONFORMERS
    assert dock_dialog.MAX_CONFORMERS < 100  # it was 100, which froze the app on 1,890 rows
    assert dialog.conformers.value() == dock_dialog.DEFAULT_CONFORMERS
    dialog.close()


def test_a_run_costs_its_ligands_not_their_conformers(opened, qtbot, monkeypatch) -> None:
    """One Vina search a ligand on the dialog's own settings, however many conformers the
    ligands carry: before this, 10 ligands carrying 354 conformers between them ran 354
    searches for a result that was then narrowed back to the poses asked for."""
    from chemsuite.apps.viewer.dock.vina import Options

    made = dock.generate(Chem.MolFromSmiles("C1CCCCC1C(=O)O"), dock.conformer_settings(5)).mol
    assert made is not None and made.GetNumConformers() > 1
    ctx = viewer_context(opened)
    ctx.bridge.add_rows({"Name": ["ring"], "Ensemble": [Chem.MolToMolBlock(made)]}, "Add",
                 structures=("Ensemble",))  # fmt: skip
    dialog = dock_dialog.DockDialog(ctx)
    assert dialog.conformers.value() == 1  # Vina turns the rotatable bonds itself
    assert dialog.options().exhaustiveness == Options().exhaustiveness == 8  # Vina's own default

    sent: list[Chem.Mol] = []

    def fake(receptor, mol, box, options=None, cancel=None, cache=None, files=None):
        sent.append(mol)
        return [Pose(mol, 1, -8.5, 0.0, 0.0)]

    monkeypatch.setattr(dock_run, "dock_one", fake)
    dialog.structure.setCurrentText("Ensemble")
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=120_000)
    dialog.close()
    # the ensemble row sent one conformer; the fixture's ethanol row has no cell in this
    # column at all and was skipped
    assert len(sent) == 1
    assert sent[0].GetNumConformers() == 1 and sent[0].GetConformer().Is3D()


def test_a_ligands_conformers_come_back_as_one_ranked_set(opened, qtbot, monkeypatch) -> None:
    """Each conformer is its own Vina job, but the chemist asked for the ligand's best poses:
    they are gathered, sorted by affinity and ranked afresh, at most Poses of them."""
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    scores = iter([-9.0, -6.0, -8.0, -7.0, -5.0, -4.0, -3.0, -2.0])
    docked: list[Chem.Mol] = []

    def fake(receptor, mol, box, options=None, cancel=None, cache=None, files=None):
        docked.append(mol)
        return [Pose(mol, 1, next(scores), 0.0, 0.0)]

    monkeypatch.setattr(dock_run, "dock_one", fake)
    ctx = viewer_context(opened)
    dialog = dock_dialog.DockDialog(ctx)
    dialog.where.set_value(dock.TEXT)  # a SMILES holds no 3D: chemsuite builds the conformers
    dialog.text.setPlainText("CCCCCCOC(=O)CCCC flexible")
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog.conformers.setValue(4)
    dialog.poses.setValue(3)  # only three poses of the ligand are kept, best first
    dialog._update()
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=120_000)
    dialog.close()
    assert len(docked) > 1  # a conformer each, and every one of them in 3D
    assert all(mol.GetNumConformers() == 1 and mol.GetConformer().Is3D() for mol in docked)
    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    poses = panel.run.poses
    assert [pose.rank for pose in poses] == [1, 2, 3]
    assert [pose.affinity for pose in poses] == [-9.0, -8.0, -7.0]
    assert {pose.ligand for pose in poses} == {"flexible"}  # one ligand, not four
    assert panel.run.failed == 0


def test_a_ligand_fails_only_when_every_conformer_of_it_did() -> None:
    """One conformer Vina could not take is not a failed ligand; all of them is."""
    mol = _mol()
    usable = [(0, mol), (0, mol), (1, mol), (1, mol)]
    results = [
        dock_run.Docked(0, error="Meeko could not prepare this ligand"),
        dock_run.Docked(1, (Pose(mol, 1, -7.0),)),
        dock_run.Docked(2, error="Meeko could not prepare this ligand"),
        dock_run.Docked(3, error="Meeko could not prepare this ligand"),
    ]
    merged = dock._merged(results, usable, 9)
    assert [d.index for d in merged] == [0, 1]
    assert [len(d.poses) for d in merged] == [1, 0]
    assert not merged[0].error and merged[1].error


def test_a_gnina_runs_conformers_are_ranked_by_the_network_not_the_energy() -> None:
    """A ligand docked as several conformers has their poses gathered and ranked afresh, and
    for gnina that ranking is the network's score: the better Vina energy can sit below it."""
    from chemsuite.apps.viewer.dock import gnina

    mol = _mol()
    usable = [(0, mol), (0, mol)]
    results = [
        dock_run.Docked(0, (Pose(mol, 1, -9.30, cnn_score=0.489),)),
        dock_run.Docked(1, (Pose(mol, 1, -8.37, cnn_score=0.655),)),
    ]
    merged = dock._merged(results, usable, 9, gnina.Options())
    assert [p.cnn_score for p in merged[0].poses] == [0.655, 0.489]
    assert [p.rank for p in merged[0].poses] == [1, 2]
    # the same poses from the bundled Vina rank by the energy instead
    vina_merged = dock._merged(results, usable, 9)
    assert [p.affinity for p in vina_merged[0].poses] == [-9.30, -8.37]


def test_a_control_ligand_is_docked_with_the_run_and_measured(opened, qtbot, monkeypatch) -> None:
    """The protein's own ligand, redocked: it goes to Vina with the rest, and how far its
    best pose landed from where it started is kept with the run."""
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    crystal = _mol()
    docked = []

    def fake(receptor, mol, box, options=None, cancel=None, cache=None, files=None):
        docked.append(Chem.MolToSmiles(Chem.RemoveHs(mol)))
        moved = Chem.Mol(mol)  # every pose comes back 0.8 Å from where it went in
        conformer = moved.GetConformer()
        for i, xyz in enumerate(conformer.GetPositions() + np.array([0.8, 0.0, 0.0])):
            conformer.SetAtomPosition(i, xyz.tolist())
        return [Pose(moved, 1, -8.5, 0.0, 0.0)]

    monkeypatch.setattr(dock_run, "dock_one", fake)
    ctx = viewer_context(opened)
    dialog = dock_dialog.DockDialog(ctx)
    dialog.structure.setCurrentText("Ligand")
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    control = dock.Control("A/ATP 355", crystal)
    structure = dock_dialog.included_of(ctx, "1CRN")
    job = dock.dock_ligands(ctx, "1CRN", structure, dialog.source_of(), dialog.box(),
                            dialog.options(), control=control)  # fmt: skip
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    assert len(docked) == 2  # the row's ligand and the control
    assert control.name in {pose.ligand for pose in panel.run.poses}
    assert panel.run.control == "A/ATP 355"
    assert panel.run.control_rmsd == pytest.approx(0.8, abs=0.01)
    assert panel.run.control_pose == "A/ATP 355 redocked 0.80 Å"


def test_a_run_without_a_control_measures_none() -> None:
    mol = _mol()
    results = [dock_run.Docked(0, (Pose(mol, 1, -9.0),))]
    assert dock.control_rmsd(results, ["ethanol"], None) == -1.0
    # a control that produced no pose at all
    control = dock.Control("A/ATP 355", mol)
    assert dock.control_rmsd(results, ["ethanol"], control) == -1.0
    run = dock.docked_poses("1CRN", results, ["ethanol"], control="A/ATP 355", control_rmsd=-1.0)
    assert run.control_pose == "A/ATP 355 could not be measured"


def test_the_control_row_lists_only_the_chosen_proteins_ligands(opened) -> None:
    """Crambin has no ligand, so there is nothing to redock and the row is not shown."""
    dialog = dock_dialog.DockDialog(viewer_context(opened))
    assert dialog.control.count() == 1 and dialog.control.currentData() is None
    assert not dialog._method_section.is_row_visible(dialog.control)
    assert dialog.control_ligand() is None
    dialog.close()


def test_the_poses_of_a_run_name_their_source() -> None:
    mol = _mol()
    results = [
        dock_run.Docked(0, (Pose(mol, 1, -9.0, 0.0, 0.0),)),
        dock_run.Docked(1, error="Meeko could not prepare this ligand"),
    ]
    run_poses = dock.docked_poses("1CRN", results, ["first", "second"])
    assert run_poses.protein == "1CRN" and run_poses.failed == 1
    assert [pose.ligand for pose in run_poses.poses] == ["first"]  # the failed one keeps none
    assert run_poses.best == -9.0
    assert "V2000" in run_poses.poses[0].molblock or "V3000" in run_poses.poses[0].molblock
    rows = dock.pose_rows("1CRN", run_poses.poses)
    assert rows[PROTEIN_COLUMN] == ["1CRN"]
    assert rows[dock.PARENT_COLUMN] == ["first"]
    assert rows[dock.AFFINITY_COLUMN] == ["-9.00"]
    assert "V2000" in rows[LIGAND_COLUMN][0] or "V3000" in rows[LIGAND_COLUMN][0]


def _dock(window, qtbot):
    """Dock the ligand row and return the Poses panel."""
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    ctx = viewer_context(window)
    dialog = dock_dialog.DockDialog(ctx)
    dialog.engine.set_value(dock_dialog.VINA_ENGINE)  # the session remembers the last engine
    dialog.structure.setCurrentText("Ligand")
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    return panel


def test_the_poses_panel_docks_in_the_viewers_window(opened, qtbot, no_vina) -> None:
    from chemsuite.ui.widgets.panel_window import PanelWindow

    viewer = open_viewer(viewer_context(opened))
    panel = _dock(opened, qtbot)
    assert isinstance(viewer.window(), PanelWindow)
    assert panel.window() is viewer.window()  # beside the pocket, not beside the table
    assert panel not in [dock.widget() for dock in opened.tool_panels.docks]


def test_choosing_a_pose_shows_it_in_the_pocket(opened, qtbot, no_vina) -> None:
    open_viewer(viewer_context(opened))
    panel = _dock(opened, qtbot)
    session = macromolecule_workspace(viewer_context(opened)).session()
    assert session.pose is None
    top = panel.rows.topLevelItem(0)
    panel.rows.setCurrentItem(top.child(0))
    assert len(panel.chosen()) == 1 and panel.chosen()[0].rank == 1
    # the pose is drawn, in 1CRN's pocket
    assert session.pose is not None and session.pose.name == "1CRN"


def test_the_poses_come_back_with_the_document(opened, qtbot, no_vina, tmp_path) -> None:
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    panel = _dock(opened, qtbot)
    kept = panel.run
    assert PosesPanel.tool_id in [
        entry.get("tool") for entry in viewer_context(opened).program.panel_states()
    ]
    save_and_reopen(opened, qtbot, tmp_path)
    ctx = viewer_context(opened)
    assert macromolecule_workspace(ctx).docked("1CRN") == kept
    again = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(again, PosesPanel) and again.run == kept and kept.number == 1


def test_rescore_offers_the_docked_poses_first(opened, qtbot, no_vina) -> None:
    """A protein that has been docked into is rescored from its own poses, not the table."""
    ctx = viewer_context(opened)
    dialog = dock_dialog.RescoreDialog(ctx)
    assert dialog.source.value() == dock_dialog.TABLE  # nothing docked yet
    assert dialog.problem() == "" and dialog.verb().endswith("Rows")
    dialog.close()

    panel = _dock(opened, qtbot)
    dialog = dock_dialog.RescoreDialog(ctx)
    assert dialog.source.value() == dock_dialog.KEPT
    assert dialog.verb() == "Rescore 2 Poses"
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    # the rescore is a run of its own, beside the dock it scored; the table is untouched
    assert {pose.affinity for pose in panel.run.poses} == {-6.75}
    assert panel.run.kind == "rescored" and panel.run.scoring == "vina"
    assert panel.run.label == "Run 2 · Rescored (vina)"
    runs = macromolecule_workspace(ctx).runs("1CRN")
    assert [run.kind for run in runs] == ["docked", "rescored"]
    assert [pose.affinity for pose in runs[0].poses] == [-8.5, -7.25]  # the dock kept as it was
    assert panel.choice.count() == 2 and dock.AFFINITY_COLUMN not in opened.workspace.table


def test_rescore_scores_the_run_shown_in_the_poses_panel(opened, qtbot, no_vina) -> None:
    ctx = viewer_context(opened)
    panel = _dock(opened, qtbot)
    first = panel.run
    _dock(opened, qtbot)  # a second run, now shown
    panel.choice.setCurrentIndex(panel.choice.findData(first.number))
    assert panel.run == first
    dialog = dock_dialog.RescoreDialog(ctx)
    assert dialog.run_choice.currentData() == first.number and dialog.run_choice.count() == 2
    dialog.close()


def test_a_run_can_be_removed_and_the_last_one_closes_the_panel(opened, qtbot, no_vina) -> None:
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    ctx = viewer_context(opened)
    panel = _dock(opened, qtbot)
    _dock(opened, qtbot)
    workspace = macromolecule_workspace(ctx)
    assert [run.number for run in workspace.runs("1CRN")] == [1, 2]
    assert panel.run.number == 2 and "2 runs" in panel.title()
    assert panel.remove_run().number == 2
    assert [run.number for run in workspace.runs("1CRN")] == [1]
    assert panel.run.number == 1 and panel.choice.count() == 1
    panel.remove_run()
    assert workspace.runs("1CRN") == ()
    qtbot.waitUntil(lambda: ctx.find_panel(PosesPanel.tool_id) is None, timeout=5_000)


def test_rescore_says_so_when_a_protein_has_no_docked_poses(opened) -> None:
    dialog = dock_dialog.RescoreDialog(viewer_context(opened))
    dialog.source.set_value(dock_dialog.KEPT)
    assert dialog.problem() == (
        "This protein has no docked poses: dock into it first (Simulation ▸ Dock…)"
    )
    dialog.close()


def test_a_later_run_into_another_protein_copies_with_that_protein(opened, qtbot) -> None:
    """The panel is filled again by a run into another protein, and what it copies to the
    table must say which protein the poses are in now, not which it was first opened for."""
    from chemsuite.apps.viewer.workspace.poses import DockedPoses
    from chemsuite.apps.viewer.workspace.poses import Pose as KeptPose

    ctx = viewer_context(opened)
    block = Chem.MolToMolBlock(_mol())
    first = DockedPoses("1CRN", (KeptPose("a", 1, -7.0, 0.0, 0.0, block),))
    second = DockedPoses("2XYZ", (KeptPose("b", 1, -8.0, 0.0, 0.0, block),))
    panel = dock.show_poses(ctx, first)
    assert dock.show_poses(ctx, second) is panel  # the same panel, filled again
    panel.rows.selectAll()
    assert len(panel.send_to_table()) == 1
    table = opened.workspace.table
    copied = [oid for oid in table.oids.tolist()
              if str(table.cell(dock.AFFINITY_COLUMN, oid) or "") == "-8.00"]  # fmt: skip
    assert [str(table.cell(PROTEIN_COLUMN, oid)) for oid in copied] == ["2XYZ"]


def test_saving_the_box_alone_needs_no_prepared_protein(
    window, tmp_path, qtbot, monkeypatch
) -> None:
    """Config only wants a box, so the search box can be written before Prepare has run."""
    dialog = dock_dialog.DockDialog(viewer_context(window))
    dialog.write.set_value(dock_dialog.CONFIG)
    dialog.source.set_value(dock_dialog.TYPED)
    dialog._update()
    assert dialog.save_problem() == "" and dialog.save_button.isEnabled()
    assert dialog.problem()  # docking itself still cannot run: no protein
    monkeypatch.setattr(
        dock_dialog.QFileDialog, "getExistingDirectory", lambda *a, **k: str(tmp_path)
    )
    said: list[str] = []
    monkeypatch.setattr(ViewerHost, "show_message", lambda self, text, *a, **k: said.append(text))
    dialog._save()
    qtbot.waitUntil(lambda: bool(said), timeout=30_000)  # the job is done: the file is whole
    assert said == [f"Saved to {tmp_path}"]
    assert [p.name for p in tmp_path.iterdir()] == [export.CONFIG]
    text = (tmp_path / export.CONFIG).read_text(encoding="utf-8")
    assert "receptor" not in text and "center_x" in text
    dialog.close()


def test_saving_everything_writes_the_ligands_and_the_manifest(
    opened, tmp_path, qtbot, monkeypatch
) -> None:
    ctx = viewer_context(opened)
    dialog = dock_dialog.DockDialog(ctx)
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    assert dialog.write.value() == dock_dialog.EVERYTHING
    assert dialog.save_problem() == ""
    monkeypatch.setattr(
        dock_dialog.QFileDialog, "getExistingDirectory", lambda *a, **k: str(tmp_path)
    )
    # a protein's news is said at the workbench's own foot, not in the window's status bar
    panel = ctx.find_panel(TOOL_ID)
    panel.status.setText("")
    dialog._save()
    # the job's done() says what was saved once every file is written (the run scripts are
    # written after the manifest, so waiting on the manifest alone could read them too soon)
    qtbot.waitUntil(lambda: bool(panel.status.text()), timeout=60_000)
    assert panel.status.text().startswith("1 ligand file from 1 row saved to")
    assert (tmp_path / export.RECEPTOR).exists()
    rows = export.read_manifest(tmp_path / export.MANIFEST)
    assert [r["name"] for r in rows] == ["ethanol"]
    assert (tmp_path / export.LIGANDS / rows[0]["file"]).exists()
    for name in (export.RUN_SH, export.RUN_BAT):
        assert export.command_line() in (tmp_path / name).read_text(encoding="utf-8")
    dialog.close()


def test_a_row_keeps_its_own_conformers_and_a_bare_one_gets_them_made() -> None:
    """Both kinds of row send what the dialog asks for and no more — the first of the
    conformers it carries, or that many built for a row with none — and a blank cell is
    skipped.

    The cap is what keeps a run's cost in proportion to its ligands: every conformer sent is a
    whole Vina search of much the same torsions.
    """
    many = Chem.AddHs(Chem.MolFromSmiles("C1CCCCC1"))
    AllChem.EmbedMultipleConfs(many, numConfs=3, randomSeed=11)
    inputs, skipped = dock.ligand_inputs(
        [many, Chem.MolFromSmiles("CCO"), None], ["ring", "flat", "blank"],
        np.array([7, 8, 9]), conformers=2,
    )  # fmt: skip
    assert skipped == 1
    ring = [i for i in inputs if i.name == "ring"]  # three carried, two asked for
    assert [i.conformer for i in ring] == [1, 2] and {i.of for i in ring} == {2}
    assert all(i.row == 7 for i in ring)
    # what RDKit keeps after pruning, and `of` always says how many its row sent
    flat = [i for i in inputs if i.name == "flat"]
    assert 1 <= len(flat) <= 2 and {i.of for i in flat} == {len(flat)}
    assert all(i.row == 8 for i in flat)
    for one in inputs:  # every file written is a single 3D conformer
        assert one.mol.GetNumConformers() == 1 and one.mol.GetConformer().Is3D()


# -- ligands that are not rows: a pasted block, and a file ---------------------------------------


def test_a_pasted_block_is_read_as_named_molecules() -> None:
    """One structure a line, the name after a space; a line that is not a structure is kept
    with no molecule so the run counts it instead of losing it."""
    source = dock.LigandSource(dock.TEXT, text="CCO ethanol\n# a note\n\nc1ccccc1\nnonsense\n")
    got = dock.named_mols(None, source)  # the table is not consulted for pasted text
    assert [name for name, _mol in got] == ["ethanol", "c1ccccc1", "nonsense"]
    assert [mol is None for _name, mol in got] == [False, False, True]


def test_a_file_of_ligands_is_read_with_the_names_it_gives(tmp_path) -> None:
    """Any format chemsuite opens will do. An SD file's titles name the poses; a .smi file's
    second field does, and its cells arrive unparsed, which the reader still reads."""
    sdf = tmp_path / "ligands.sdf"
    writer = Chem.SDWriter(str(sdf))
    for smiles, name in (("CCO", "ethanol"), ("CCC", "propane")):
        mol = Chem.MolFromSmiles(smiles)
        mol.SetProp("_Name", name)
        writer.write(mol)
    writer.close()
    got = dock.named_mols(None, dock.LigandSource(dock.FILE, path=str(sdf)))
    assert [name for name, _mol in got] == ["ethanol", "propane"]
    assert all(mol is not None for _name, mol in got)

    smi = tmp_path / "ligands.smi"
    smi.write_text("CCO ethanol\nCCC propane\n", encoding="utf-8")
    got = dock.named_mols(None, dock.LigandSource(dock.FILE, path=str(smi)))
    assert [name for name, _mol in got] == ["ethanol", "propane"]
    assert all(mol is not None for _name, mol in got)


def test_a_file_record_with_no_title_is_named_after_the_file(tmp_path) -> None:
    sdf = tmp_path / "vendor.sdf"
    writer = Chem.SDWriter(str(sdf))
    writer.write(Chem.MolFromSmiles("CCO"))
    writer.close()
    got = dock.named_mols(None, dock.LigandSource(dock.FILE, path=str(sdf)))
    assert [name for name, _mol in got] == ["vendor 1"]


def test_a_ligand_from_no_row_leaves_the_manifest_row_empty(tmp_path) -> None:
    """A pasted or file ligand came from no row, so `row` is blank rather than -1, and the
    message does not claim it came from one."""
    inputs, skipped = dock.ligand_inputs(
        [Chem.MolFromSmiles("CCO")], ["ethanol"], np.empty(0, dtype=np.int64), 1
    )
    assert skipped == 0 and [one.row for one in inputs] == [-1]
    saved = export.save(tmp_path, dock_box(), dock_dialog.vina.Options(), None, inputs)
    assert saved.ligands == 1 and saved.rows == 0  # no row it could have come from
    assert [row["row"] for row in export.read_manifest(tmp_path / export.MANIFEST)] == [""]


def dock_box():
    from chemsuite.apps.viewer.dock.box import Box

    return Box((0.0, 0.0, 0.0), (20.0, 20.0, 20.0))


def test_the_dialog_shows_only_the_chosen_sources_fields(opened) -> None:
    ctx = viewer_context(opened)
    dialog = dock_dialog.DockDialog(ctx)
    inputs = dialog.inputs
    assert dialog.where.value() == dock.TABLE
    assert inputs.is_row_visible(dialog.structure) and inputs.is_row_visible(dialog.rows)
    assert not inputs.is_row_visible(dialog.text)
    assert not inputs.is_row_visible(dialog.file_field)

    dialog.where.set_value(dock.TEXT)
    assert inputs.is_row_visible(dialog.text)
    assert not inputs.is_row_visible(dialog.structure)
    assert not inputs.is_row_visible(dialog.rows)
    assert dialog.problem() == "There are no molecules to dock"
    dialog.text.setPlainText("nonsense")
    assert dialog.problem() == "None of those lines is a structure"
    dialog.text.setPlainText("CCO ethanol\nCCC propane")
    assert dialog.verb() == "Dock 2 Molecules"

    dialog.where.set_value(dock.FILE)
    assert inputs.is_row_visible(dialog.file_field)
    assert not inputs.is_row_visible(dialog.text)
    assert dialog.problem() == "There is no file to dock"
    dialog.path.setText(str(DATA / "no-such-file.sdf"))
    assert dialog.problem() == "That file was not found"
    dialog.path.setText(str(DATA / "1crn.cif.gz"))
    assert dialog.problem() == "chemsuite cannot read that kind of file"
    dialog.close()


def test_pasted_ligands_are_docked_and_named_without_becoming_rows(opened, qtbot, no_vina) -> None:
    ctx = viewer_context(opened)
    before = set(opened.workspace.table.oids.tolist())
    dialog = dock_dialog.DockDialog(ctx)
    dialog.where.set_value(dock.TEXT)
    dialog.text.setPlainText("CCO ethanol")
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    assert dialog.problem() == ""
    assert dialog.verb() == "Dock 1 Molecules"
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    assert {pose.ligand for pose in panel.run.poses} == {"ethanol"}
    assert set(opened.workspace.table.oids.tolist()) == before  # nothing added to the table


def test_a_file_of_ligands_is_docked_through_the_job(opened, qtbot, no_vina, tmp_path) -> None:
    """The file is read inside the job, so the reading takes the job's cancel token and its
    records name the poses."""
    sdf = tmp_path / "library.sdf"
    writer = Chem.SDWriter(str(sdf))
    for smiles, name in (("CCO", "ethanol"), ("CCC", "propane")):
        mol = Chem.MolFromSmiles(smiles)
        mol.SetProp("_Name", name)
        writer.write(mol)
    writer.close()

    ctx = viewer_context(opened)
    before = set(opened.workspace.table.oids.tolist())
    dialog = dock_dialog.DockDialog(ctx)
    dialog.where.set_value(dock.FILE)
    dialog.path.setText(str(sdf))
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    assert dialog.problem() == ""
    assert dialog.verb() == "Dock File"  # how many it holds is known only once it is read
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    assert {pose.ligand for pose in panel.run.poses} == {"ethanol", "propane"}
    assert set(opened.workspace.table.oids.tolist()) == before


def test_the_viewers_news_stays_in_the_viewer_and_new_rows_are_told_in_both(opened) -> None:
    """News about a protein is the viewer's alone; rows it wrote are the table's news too."""
    ctx = viewer_context(opened)
    panel = ctx.find_panel(TOOL_ID)
    before = opened.statusBar().currentMessage()

    say(ctx, "Prepared 1CRN")
    assert panel.status.text() == "Prepared 1CRN"
    assert opened.statusBar().currentMessage() == before

    from chemsuite.apps.viewer.workspace.poses import Pose as KeptPose

    molblock = Chem.MolToMolBlock(dock.dockable(Chem.MolFromSmiles("CCO"),
                                                dock.conformer_settings(1))[0])  # fmt: skip
    dock.poses_to_table(ctx, "1CRN", [KeptPose("ethanol", 1, -8.5, 0.0, 0.0, molblock)])
    assert panel.status.text() == "1 pose copied to the table"
    assert opened.statusBar().currentMessage() == "1 pose copied to the table"


def test_the_viewers_news_waits_for_it_while_it_is_closed(window) -> None:
    ctx = viewer_context(window)
    assert ctx.find_panel(TOOL_ID) is None
    say(ctx, "Removed 1CRN")
    assert window.statusBar().currentMessage() == ""
    assert open_viewer(ctx).status.text() == "Removed 1CRN"


# -- the strain column ---------------------------------------------------------------------------
def _strained_run(ctx, kcal=(12.5, 3.25)):
    """A run of two poses, the first with its strain measured (``commands.qm.strain``)."""
    from chemsuite.apps.viewer.workspace.poses import DockedPoses, PoseStrain
    from chemsuite.apps.viewer.workspace.poses import Pose as KeptPose

    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    block = Chem.MolToMolBlock(mol)
    poses = tuple(
        KeptPose("ethanol", rank, -8.0 - rank, 0.0, 0.0, block)
        for rank in (1, 2)
    )  # fmt: skip
    plain = macromolecule_workspace(ctx).add_docked(DockedPoses("1CRN", poses))
    measured = plain.with_strain(
        {0: PoseStrain(kcal[0], moved=0.42, prepared="restrained"), 1: PoseStrain(kcal[1])}
    )
    macromolecule_workspace(ctx).replace_docked(measured)
    return measured


def test_the_strain_column_is_there_only_for_a_run_that_has_one(opened, qtbot, no_vina) -> None:
    from chemsuite.apps.viewer.ui.poses import STRAIN_COLUMN, PosesPanel

    ctx = viewer_context(opened)
    panel = _dock(opened, qtbot)  # run 1: docked, never measured
    assert not panel.run.strained
    assert panel.rows.isColumnHidden(STRAIN_COLUMN), "an empty column nobody asked for"
    measured = _strained_run(ctx)
    dock.show_runs(ctx, "1CRN", measured.number)
    assert isinstance(panel, PosesPanel)
    assert panel.run.number == measured.number and panel.run.strained
    assert not panel.rows.isColumnHidden(STRAIN_COLUMN)
    assert panel.rows.headerItem().text(STRAIN_COLUMN) == "Strain"
    panel.choice.setCurrentIndex(panel.choice.findData(1))  # back to the run with no strain
    assert panel.rows.isColumnHidden(STRAIN_COLUMN)


def test_the_ligands_row_shows_its_lowest_strain(opened, qtbot, no_vina) -> None:
    """As it shows its best affinity: both say the best this ligand managed."""
    from chemsuite.apps.viewer.ui.poses import STRAIN_COLUMN

    ctx = viewer_context(opened)
    measured = _strained_run(ctx)
    panel = _dock(opened, qtbot)
    dock.show_runs(ctx, "1CRN", measured.number)
    ligand = panel.rows.topLevelItem(0)
    assert ligand.text(STRAIN_COLUMN) == "3.2"
    assert [ligand.child(i).text(STRAIN_COLUMN) for i in range(2)] == ["12.5", "3.2"]
    assert "shed by moving 0.42 Å" in ligand.child(0).toolTip(STRAIN_COLUMN)
    assert "heavy atoms restrained" in ligand.child(0).toolTip(STRAIN_COLUMN)


def test_an_unmeasured_pose_shows_nothing_rather_than_zero(opened, qtbot, no_vina) -> None:
    """Zero is the strain of a perfect pose: a pose nobody measured must not read as one."""
    from dataclasses import replace

    from chemsuite.apps.viewer.ui.poses import STRAIN_COLUMN
    from chemsuite.apps.viewer.workspace.poses import PoseStrain

    ctx = viewer_context(opened)
    run = _strained_run(ctx)
    half = replace(run, poses=(run.poses[0], replace(run.poses[1], strain=None)))
    macromolecule_workspace(ctx).replace_docked(half)
    panel = _dock(opened, qtbot)
    dock.show_runs(ctx, "1CRN", run.number)
    ligand = panel.rows.topLevelItem(0)
    assert [ligand.child(i).text(STRAIN_COLUMN) for i in range(2)] == ["12.5", ""]
    assert ligand.child(1).toolTip(STRAIN_COLUMN) == ""
    assert PoseStrain(1.0).prepared == ""


def test_the_copied_scores_carry_the_strain_only_when_there_is_one(opened, qtbot, no_vina) -> None:
    ctx = viewer_context(opened)
    panel = _dock(opened, qtbot)
    heads, first = panel.copy_text().splitlines()[:2]
    assert "Strain" not in heads and len(first.split("\t")) == len(heads.split("\t"))
    measured = _strained_run(ctx)
    dock.show_runs(ctx, "1CRN", measured.number)
    heads, first = panel.copy_text().splitlines()[:2]
    assert heads.split("\t") == ["Ligand", "Pose", "Affinity", "Strain", "RMSD l.b.", "RMSD u.b."]
    assert first.split("\t")[3] == "12.5"


# -- gnina as the engine (G4) ---------------------------------------------------------------
@pytest.fixture
def gnina_ready(monkeypatch):
    """Gnina set up, and standing in for itself: two poses a ligand, with the network's two
    numbers on them and the better energy carrying the worse CNN score, as G0 measured."""
    from chemsuite.apps.viewer.dock import gnina, gnina_config

    program = gnina.Program("/usr/local/bin/gnina")
    monkeypatch.setattr(gnina_config, "ready_problem", lambda *a, **k: "")
    monkeypatch.setattr(gnina_config, "program", lambda *a, **k: program)

    def docked(receptor, mol, box, options=None, cancel=None, program=None, files=None):
        return [
            Pose(mol, 1, -8.37, cnn_score=0.976, cnn_affinity=9.30),
            Pose(mol, 2, -9.30, cnn_score=0.489, cnn_affinity=7.10),
        ]

    def scored(receptor, mol, box=None, options=None, cancel=None, program=None, files=None):
        return Pose(mol, 1, -7.50, cnn_score=0.812, cnn_affinity=8.20)

    monkeypatch.setattr(gnina, "dock_one", docked)
    monkeypatch.setattr(gnina, "score_only", scored)
    return program


def test_the_engine_is_offered_only_where_gnina_can_run(opened, monkeypatch) -> None:
    """On this Mac it cannot: the segment is disabled and says why, which is the only place
    that is said — no helper text."""
    from chemsuite.apps.viewer.dock import gnina_config

    monkeypatch.setattr(gnina_config, "ready_problem", lambda *a, **k: "Gnina is not set up")
    dialog = dock_dialog.DockDialog(viewer_context(opened))
    button = dialog.engine.buttons[dock_dialog.GNINA_ENGINE]
    assert not button.isEnabled() and button.toolTip() == "Gnina is not set up"
    assert dialog.engine.value() == dock_dialog.VINA_ENGINE
    dialog.close()

    monkeypatch.setattr(gnina_config, "ready_problem", lambda *a, **k: "")
    dialog = dock_dialog.DockDialog(viewer_context(opened))
    assert dialog.engine.buttons[dock_dialog.GNINA_ENGINE].isEnabled()
    dialog.close()


def test_each_engine_shows_only_its_own_settings(opened, gnina_ready) -> None:
    """Gnina has no scoring function to pick and no energy range at all; Vina has no network."""
    dialog = dock_dialog.DockDialog(viewer_context(opened))
    method, more = dialog._method_section, dialog._more
    assert method.is_row_visible(dialog.scoring)
    assert not method.is_row_visible(dialog.cnn_scoring)
    assert more.is_row_visible(dialog.energy_range) and not more.is_row_visible(dialog.min_rmsd)

    dialog.engine.set_value(dock_dialog.GNINA_ENGINE)
    assert not method.is_row_visible(dialog.scoring)
    assert method.is_row_visible(dialog.cnn_scoring) and method.is_row_visible(dialog.pose_order)
    assert more.is_row_visible(dialog.min_rmsd) and more.is_row_visible(dialog.gpu)
    assert not more.is_row_visible(dialog.energy_range)
    dialog.close()


def test_the_dialog_asks_gnina_for_what_was_chosen(opened, gnina_ready) -> None:
    from chemsuite.apps.viewer.dock import gnina

    dialog = dock_dialog.DockDialog(viewer_context(opened))
    assert isinstance(dialog.options(), type(dock_dialog._last))  # Vina's, to begin with
    dialog.engine.set_value(dock_dialog.GNINA_ENGINE)
    dialog.cnn_scoring.set_value(gnina.NO_CNN)
    dialog.pose_order.set_value(gnina.BY_CNN_AFFINITY)
    dialog.exhaustiveness.setValue(16)
    dialog.poses.setValue(5)
    dialog.min_rmsd.setValue(2.0)
    dialog.gpu.setChecked(False)
    options = dialog.options()
    assert options == gnina.Options(
        cnn_scoring=gnina.NO_CNN,
        pose_sort_order=gnina.BY_CNN_AFFINITY,
        exhaustiveness=16,
        poses=5,
        min_rmsd=2.0,
        seed=options.seed,
        gpu=False,
    )
    dialog.close()


def test_only_a_vina_run_can_be_saved_as_files(opened, gnina_ready) -> None:
    dialog = dock_dialog.DockDialog(viewer_context(opened))
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    assert dialog.save_problem() == "" and dialog.save_button.isEnabled()
    dialog.engine.set_value(dock_dialog.GNINA_ENGINE)
    assert dialog.save_problem() == "Only a Vina run can be saved as files"
    assert not dialog.save_button.isEnabled()
    assert dialog.save_button.toolTip() == "Only a Vina run can be saved as files"
    assert dialog.problem() == ""  # docking itself is ready
    dialog.close()


def _dock_with_gnina(window, qtbot):
    """Dock the ligand row through gnina and return the Poses panel."""
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    ctx = viewer_context(window)
    dialog = dock_dialog.DockDialog(ctx)
    dialog.engine.set_value(dock_dialog.GNINA_ENGINE)
    dialog.structure.setCurrentText("Ligand")
    dialog.source.set_value(dock_dialog.WHOLE)
    dialog._update()
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    return panel


def test_a_gnina_run_keeps_the_networks_numbers_and_its_own_order(
    opened, qtbot, gnina_ready
) -> None:
    panel = _dock_with_gnina(opened, qtbot)
    assert panel.run.scoring == "gnina" and panel.run.label == "Run 1 · Docked (gnina)"
    assert panel.run.scored_by_cnn
    assert [pose.cnn_score for pose in panel.run.poses] == [0.976, 0.489]
    # the network's order, not the energy's: the better energy sits second
    assert [pose.affinity for pose in panel.run.poses] == [-8.37, -9.30]
    assert [pose.rank for pose in panel.run.poses] == [1, 2]


def test_the_panel_shows_the_cnn_columns_only_for_a_run_that_has_them(
    opened, qtbot, no_vina, gnina_ready
) -> None:
    from chemsuite.apps.viewer.ui.poses import CNN_AFFINITY_COLUMN, CNN_SCORE_COLUMN

    panel = _dock(opened, qtbot)  # the bundled Vina: no network behind it
    assert panel.rows.isColumnHidden(CNN_SCORE_COLUMN)
    assert panel.rows.isColumnHidden(CNN_AFFINITY_COLUMN)

    panel = _dock_with_gnina(opened, qtbot)
    assert not panel.rows.isColumnHidden(CNN_SCORE_COLUMN)
    ligand = panel.rows.topLevelItem(0)
    # the ligand's row carries its *best* (highest) numbers, as it carries its best affinity
    assert ligand.text(CNN_SCORE_COLUMN) == "0.976"
    assert ligand.text(CNN_AFFINITY_COLUMN) == "9.30"
    assert [ligand.child(i).text(CNN_SCORE_COLUMN) for i in range(2)] == ["0.976", "0.489"]
    assert "Higher is better" in ligand.child(0).toolTip(CNN_SCORE_COLUMN)
    heads, first = panel.copy_text().splitlines()[:2]
    assert heads.split("\t") == ["Ligand", "Pose", "Affinity", "CNNscore", "CNNaffinity",
                                 "RMSD l.b.", "RMSD u.b."]  # fmt: skip
    assert first.split("\t")[3:5] == ["0.976", "9.30"]


def test_the_cnn_numbers_reach_the_table_beside_the_affinity(opened, qtbot, gnina_ready) -> None:
    panel = _dock_with_gnina(opened, qtbot)
    panel.rows.selectAll()
    assert len(panel.send_to_table()) == 2
    table = opened.workspace.table
    assert dock.CNN_SCORE_COLUMN in table and dock.CNN_AFFINITY_COLUMN in table
    oids = [oid for oid in table.oids.tolist() if table.cell(dock.CNN_SCORE_COLUMN, oid)]
    scores = [str(table.cell(dock.CNN_SCORE_COLUMN, oid)) for oid in oids]
    assert scores == ["0.976", "0.489"]


def test_a_vina_runs_rows_carry_no_cnn_columns(opened, qtbot, no_vina) -> None:
    panel = _dock(opened, qtbot)
    rows = dock.pose_rows("1CRN", panel.run.poses)
    assert dock.CNN_SCORE_COLUMN not in rows and dock.CNN_AFFINITY_COLUMN not in rows


def test_rescoring_with_gnina_puts_the_network_on_poses_vina_found(
    opened, qtbot, no_vina, gnina_ready
) -> None:
    """The affordable way to use the network: a pose costs seconds to score and a minute to
    dock. The rescore is a run of its own, beside the dock it scored."""
    ctx = viewer_context(opened)
    panel = _dock(opened, qtbot)
    assert not panel.run.scored_by_cnn
    dialog = dock_dialog.RescoreDialog(ctx)
    assert dialog.scoring.buttons[dock_dialog.GNINA].isEnabled()
    dialog.scoring.set_value(dock_dialog.GNINA)
    assert dialog.problem() == ""
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    assert panel.run.kind == "rescored" and panel.run.label == "Run 2 · Rescored (gnina)"
    assert {pose.cnn_score for pose in panel.run.poses} == {0.812}
    assert {pose.affinity for pose in panel.run.poses} == {-7.50}
    assert [run.scoring for run in macromolecule_workspace(ctx).runs("1CRN")] == [
        "vina",
        "gnina",
    ]


def test_rescoring_with_gnina_is_not_offered_until_it_is_set_up(opened, monkeypatch) -> None:
    from chemsuite.apps.viewer.dock import gnina_config

    monkeypatch.setattr(gnina_config, "ready_problem", lambda *a, **k: "Gnina is not set up")
    dialog = dock_dialog.RescoreDialog(viewer_context(opened))
    button = dialog.scoring.buttons[dock_dialog.GNINA]
    assert not button.isEnabled() and button.toolTip() == "Gnina is not set up"
    dialog.close()
