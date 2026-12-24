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
"""The Ligand Strain dialog: which poses it offers, and what it refuses to start."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.commands.qm import strain as command
from chemsuite.apps.viewer.commands.qm import strain_dialog
from chemsuite.apps.viewer.commands.window import macromolecule_workspace, open_viewer
from chemsuite.apps.viewer.workspace.poses import DockedPoses, Pose
from tests.both_apps import viewer_context
from tests.gui import gui

pytestmark = gui


def posed(smiles: str, ligand: str, rank: int) -> Pose:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=5) == 0
    return Pose(ligand, rank, -8.0 - rank, 0.0, 0.0, Chem.MolToMolBlock(mol))


@pytest.fixture
def viewer(window, monkeypatch):
    """An open viewer with xtb set up, as far as the dialog can tell."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    monkeypatch.setattr(command, "problem", lambda _ctx: "")
    ctx = viewer_context(window)
    open_viewer(ctx)
    return window


def with_poses(window) -> DockedPoses:
    ctx = viewer_context(window)
    run = DockedPoses(
        "1CRN",
        (
            posed("CCO", "ethanol", 1),
            posed("CCO", "ethanol", 2),
            posed("c1ccccc1O", "phenol", 1),
        ),
    )
    return macromolecule_workspace(ctx).add_docked(run)


def test_without_poses_the_dialog_says_so_and_runs_nothing(viewer) -> None:
    dialog = strain_dialog.StrainDialog(viewer_context(viewer))
    assert dialog.problem() == "This document has no docked poses"
    assert dialog.run() is None
    dialog.close()


def test_without_xtb_the_blocking_problem_points_at_settings(viewer, monkeypatch) -> None:
    with_poses(viewer)
    monkeypatch.setattr(
        command, "problem", lambda _ctx: "No xtb is set up yet. Settings ▸ External is where it is"
    )
    dialog = strain_dialog.StrainDialog(viewer_context(viewer))
    assert "Settings ▸ External" in dialog.problem()
    dialog.close()


def test_every_pose_is_the_default_and_the_verb_counts_them(viewer) -> None:
    with_poses(viewer)
    dialog = strain_dialog.StrainDialog(viewer_context(viewer))
    assert dialog.problem() == ""
    assert dialog.which.value() == strain_dialog.EVERY
    assert dialog.poses(dialog.chosen_run()) is None, "all of them"
    assert dialog.verb() == "Measure 3 Poses"
    dialog.close()


def test_the_best_pose_of_each_ligand_can_be_chosen(viewer) -> None:
    with_poses(viewer)
    dialog = strain_dialog.StrainDialog(viewer_context(viewer))
    dialog.which.set_value(strain_dialog.BEST)
    assert dialog.poses(dialog.chosen_run()) == [0, 2]
    assert dialog.verb() == "Measure 2 Poses"
    dialog.close()


def test_with_nothing_selected_the_selected_choice_is_a_blocking_problem(viewer) -> None:
    """The Poses panel is not even open, so there is nothing to measure and Measure must not
    start a job that would do nothing."""
    with_poses(viewer)
    dialog = strain_dialog.StrainDialog(viewer_context(viewer))
    dialog.which.set_value(strain_dialog.SELECTED)
    assert dialog.problem() == "No poses of this run are selected in the Poses panel"
    dialog.close()


def test_the_poses_selected_in_the_panel_are_the_ones_measured(viewer) -> None:
    from chemsuite.apps.viewer.commands.dock import dock
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    run = with_poses(viewer)
    ctx = viewer_context(viewer)
    dock.show_runs(ctx, run.protein, run.number)
    panel = ctx.find_panel(PosesPanel.tool_id)
    assert isinstance(panel, PosesPanel)
    phenol = panel.rows.topLevelItem(1)
    panel.rows.setCurrentItem(phenol.child(0))
    dialog = strain_dialog.StrainDialog(ctx)
    dialog.which.set_value(strain_dialog.SELECTED)
    assert dialog.problem() == ""
    assert dialog.poses(dialog.chosen_run()) == [2]
    assert dialog.verb() == "Measure 1 Pose"
    dialog.close()


def test_the_method_and_the_solvent_are_not_offered(viewer) -> None:
    """One document's strains have to be comparable to each other, so GFN2 in the gas phase is
    not a choice; how hard to converge is (``docs/qm/x1-review.md``)."""
    with_poses(viewer)
    dialog = strain_dialog.StrainDialog(viewer_context(viewer))
    settings = dialog.settings()
    options = settings.options()
    assert options.method == "gfn2" and options.solvent == ""
    assert settings.prepare == command.StrainSettings().prepare
    assert [dialog.level.itemData(i) for i in range(dialog.level.count())] == [
        key for key, _name in strain_dialog.LEVELS
    ]
    dialog.close()
