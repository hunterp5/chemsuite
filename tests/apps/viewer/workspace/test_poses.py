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
"""Docked poses: their saved form, and the workspace keeping them."""

from __future__ import annotations

from dataclasses import replace

from chemsuite.apps.viewer.workspace.poses import (
    AFFINITY_SCORE,
    DOCKED,
    GNINA,
    MMGBSA,
    MMGBSA_SCORE,
    RESCORED,
    DockedPoses,
    Pose,
    PoseStrain,
    runs_from_json,
)
from chemsuite.apps.viewer.workspace.workspace import VERSION, MacromoleculeWorkspace
from chemsuite.core.assets import AssetStore

from .test_session import _add

MOLBLOCK = "ethanol\n  made\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n"
RUN = DockedPoses(
    "1ATP",
    (
        Pose("ethanol", 1, -8.5, 0.0, 0.0, MOLBLOCK),
        Pose("ethanol", 2, -7.25, 1.2, 2.4, MOLBLOCK),
        Pose("phenol", 1, -9.1, 0.0, 0.0, MOLBLOCK),
    ),
    failed=1,
    skipped=2,
)


def test_a_run_survives_its_saved_form() -> None:
    saved = RUN.to_json()
    assert DockedPoses.from_json(saved) == RUN
    assert RUN.ligands == ("ethanol", "phenol") and RUN.best == -9.1
    assert RUN.kind == DOCKED and saved["poses"][1]["affinity"] == -7.25


def test_poses_saved_as_a_list_of_six_still_open() -> None:
    """A document from before poses were saved by name: the six fields in their old order."""
    old = {
        "protein": "1ATP",
        "poses": [["ethanol", 1, -8.5, 0.0, 0.0, MOLBLOCK]],
        "failed": 1,
        "skipped": 2,
    }
    read = DockedPoses.from_json(old)
    assert read is not None
    assert read.poses == (Pose("ethanol", 1, -8.5, 0.0, 0.0, MOLBLOCK),)
    assert read.poses[0].sidechains == ""  # a rigid run, as every run was then
    assert read.flexible == ()
    # a list of any other length is damage, not an old pose
    assert DockedPoses.from_json({"protein": "1ATP", "poses": [["ethanol", 1]]}) is None


def test_a_run_remembers_its_redocking_control() -> None:
    run = DockedPoses(
        "1ATP",
        (Pose("ethanol", 1, -8.5, 0.0, 0.0, MOLBLOCK),),
        control="A/ATP 355",
        control_rmsd=1.237,
    )
    assert DockedPoses.from_json(run.to_json()) == run
    assert run.control_pose == "A/ATP 355 redocked 1.24 Å"
    # a control that produced no pose to measure, and a run without one
    assert replace(run, control_rmsd=-1.0).control_pose == "A/ATP 355 could not be measured"
    assert DockedPoses("1ATP", run.poses).control_pose == ""
    # a document saved before controls existed reads as a run without one
    old = {"protein": "1ATP", "poses": [pose.to_json() for pose in run.poses]}
    read = DockedPoses.from_json(old)
    assert read is not None and read.control == "" and read.control_rmsd == -1.0


def test_a_flexible_run_remembers_which_side_chains_could_turn() -> None:
    block = "BEGIN_RES MET A 790\nATOM      1  CB  MET A 790       1.0   2.0   3.0\nEND_RES\n"
    flexible = DockedPoses(
        "1ATP",
        (Pose("ethanol", 1, -8.5, 0.0, 0.0, MOLBLOCK, block),),
        scoring="vina",
        number=3,
        flexible=("A/MET 790", "A/CYS 797"),
    )
    assert DockedPoses.from_json(flexible.to_json()) == flexible
    assert flexible.label == "Run 3 · Docked (vina, flexible)"
    assert flexible.poses[0].sidechains == block


def test_flexible_side_chains_are_found_again_by_label() -> None:
    class Fake:
        n_residues = 3

        def residue_label(self, r: int) -> str:
            return ["A/MET 790", "A/GLY 791", "A/CYS 797"][r]

    run = DockedPoses("1ATP", RUN.poses, flexible=("A/CYS 797", "A/SER 999"))
    assert run.flexible_on(Fake()) == [2]  # the label that is gone is passed over


def test_a_rescore_keeps_what_kind_of_run_it_was_and_how_it_was_scored() -> None:
    rescored = DockedPoses("1ATP", RUN.poses, RESCORED, scoring="vinardo", number=3)
    assert DockedPoses.from_json(rescored.to_json()) == rescored
    assert rescored.label == "Run 3 · Rescored (vinardo)"


def test_an_mmgbsa_run_names_its_score_a_delta_e_and_never_an_affinity() -> None:
    scored = DockedPoses("1ATP", RUN.poses, RESCORED, scoring=MMGBSA, number=4)
    assert scored.score_name == MMGBSA_SCORE == "MM/GBSA ΔE"
    assert scored.label == "Run 4 · Rescored (MM/GBSA)"  # not the saved spelling
    assert DockedPoses("1ATP", RUN.poses).score_name == AFFINITY_SCORE
    assert DockedPoses("1ATP", RUN.poses, RESCORED, scoring="vina").score_name == AFFINITY_SCORE


def test_a_pose_keeps_the_terms_its_score_is_made_of_and_its_caveat() -> None:
    terms = (("vdW", -15.3), ("Elec", -9.6), ("GB", 11.5), ("SA", -2.9))
    pose = Pose("ethanol", 1, -16.3, 0.0, 0.0, MOLBLOCK, terms=terms, note="no parameters for Cl")
    saved = pose.to_json()
    assert Pose.from_json(saved) == pose
    assert saved["terms"] == [["vdW", -15.3], ["Elec", -9.6], ["GB", 11.5], ["SA", -2.9]]
    bare = Pose("ethanol", 1, -8.5, 0.0, 0.0, MOLBLOCK)
    assert bare.terms == () and bare.note == ""
    assert "terms" not in bare.to_json() and "note" not in bare.to_json()


def test_a_score_breakdown_nobody_can_read_is_dropped_rather_than_half_read() -> None:
    """A term read as a number that is not one would be shown as a number: all or nothing."""
    saved = Pose("ethanol", 1, -8.5, 0.0, 0.0, MOLBLOCK).to_json()
    for damaged in ([["vdW", "big"]], [["vdW"]], [["vdW", True]], [[1, 2.0]], "vdW -1"):
        read = Pose.from_json({**saved, "terms": damaged})
        assert read is not None and read.terms == ()
    read = Pose.from_json({**saved, "note": 7})
    assert read is not None and read.note == ""
    read = Pose.from_json({**saved, "terms": [["vdW", -1], ["GB", 2]]})
    assert read is not None and read.terms == (("vdW", -1.0), ("GB", 2.0))


def test_damaged_saved_poses_are_ignored_rather_than_half_read() -> None:
    assert DockedPoses.from_json({"protein": "1ATP"}) is None  # no poses
    assert DockedPoses.from_json({"poses": []}) is None  # no protein
    assert DockedPoses.from_json({"protein": "1ATP", "poses": [["a", "b"]]}) is None
    assert DockedPoses.from_json("1ATP") is None
    bare = DockedPoses.from_json({"protein": "1ATP", "poses": []})
    assert bare is not None and bare.kind == DOCKED and bare.best is None
    assert bare.failed == 0 and bare.skipped == 0
    odd = DockedPoses.from_json({"protein": "1ATP", "kind": "guessed", "poses": []})
    assert odd is not None and odd.kind == DOCKED  # an unknown kind reads as a dock


def test_the_workspace_keeps_poses_and_saves_them_with_the_document() -> None:
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    assert workspace.docked("1ATP") is None and workspace.runs("1ATP") == ()
    first = workspace.add_docked(RUN)
    assert first.number == 1 and workspace.docked("1ATP") == first and workspace.revision == 1
    saved = workspace.capture()
    assert saved["poses"] == {"1ATP": [first.to_json()]}

    again = MacromoleculeWorkspace(store, saved, deferred=False)
    assert again.docked("1ATP") == first and again.revision == 0


def test_every_run_is_kept_and_any_one_can_be_removed() -> None:
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    first = workspace.add_docked(RUN)
    second = workspace.add_docked(DockedPoses("1ATP", RUN.poses[:1], RESCORED, scoring="vina"))
    assert [run.number for run in workspace.runs("1ATP")] == [1, 2]
    assert workspace.docked("1ATP") == second and workspace.docked("1ATP", 1) == first
    assert workspace.drop_docked("1ATP", 1) and not workspace.drop_docked("1ATP", 1)
    third = workspace.add_docked(RUN)
    assert third.number == 3  # after the newest, not in the gap: a run keeps its name
    again = MacromoleculeWorkspace(store, workspace.capture(), deferred=False)
    assert again.runs("1ATP") == (second, third)
    assert again.drop_docked("1ATP") and again.runs("1ATP") == ()


def test_a_document_that_kept_one_run_reads_it_as_run_one() -> None:
    """Before runs were kept side by side a protein saved one run, not a list."""
    store = AssetStore()
    _add(store)
    saved = {"version": VERSION, "session": {}, "view": {}, "poses": {"1ATP": RUN.to_json()}}
    workspace = MacromoleculeWorkspace(store, saved, deferred=False)
    (run,) = workspace.runs("1ATP")
    assert run.number == 1 and run.poses == RUN.poses
    twins = runs_from_json([RUN.to_json(), RUN.to_json(), "damaged"])
    assert [run.number for run in twins] == [1, 2]


def test_poses_without_their_protein_are_not_saved() -> None:
    workspace = MacromoleculeWorkspace(AssetStore(), deferred=False)  # no 1ATP in this store
    workspace.add_docked(RUN)
    assert workspace.capture() is None
    assert workspace.drop_docked("1ATP") and not workspace.drop_docked("1ATP")


def test_a_document_without_poses_saves_nothing_of_them() -> None:
    store = AssetStore()
    _add(store)
    saved = {"version": VERSION, "session": {"named": {}}, "view": {}}
    workspace = MacromoleculeWorkspace(store, saved, deferred=False)
    assert workspace.poses == {} and workspace.capture() == saved


def test_damaged_poses_leave_the_rest_of_the_state_alone() -> None:
    store = AssetStore()
    _add(store)
    saved = {"version": VERSION, "session": {"named": {}}, "view": {}, "poses": {"1ATP": "no"}}
    workspace = MacromoleculeWorkspace(store, saved, deferred=False)
    assert workspace.poses == {} and workspace.session() is not None


# -- the strain a pose's geometry costs (``docs/QM_PLAN.md``, X1) ---------------------------------
def test_a_pose_without_a_strain_saves_nothing_extra() -> None:
    """Most poses have never been measured, and their documents must not grow a key for it."""
    pose = Pose("ethanol", 1, -8.5, 0.0, 0.0, "molblock")
    assert pose.strain is None and "strain" not in pose.to_json()
    assert Pose.from_json(pose.to_json()) == pose


def test_a_strain_comes_back_as_it_was_written() -> None:
    found = PoseStrain(12.5, moved=0.42, settled=0.08, prepared="restrained", force_constant=0.1)
    pose = Pose("ethanol", 1, -8.5, 0.0, 0.0, "molblock", strain=found)
    again = Pose.from_json(pose.to_json())
    assert again == pose and again.strain == found
    assert again.strain.method == "gfn2" and again.strain.solvent == ""


def test_a_strain_with_no_number_is_no_strain() -> None:
    """An unmeasured pose must not read back as one measured at zero, which is the number a
    pose with nothing wrong with it has."""
    assert PoseStrain.from_json(None) is None
    assert PoseStrain.from_json({}) is None
    assert PoseStrain.from_json({"moved": 0.4}) is None
    assert PoseStrain.from_json({"kcal": "lots"}) is None
    assert PoseStrain.from_json({"kcal": True}) is None
    assert PoseStrain.from_json({"kcal": 0.0}) == PoseStrain(0.0)


def test_a_pose_keeps_gninas_two_numbers_and_a_vina_pose_has_none() -> None:
    """Zero is the worst CNN score there is: a pose no network has seen must not read as one
    that scored zero, so nothing is written for it and it comes back as None."""
    plain = Pose("ethanol", 1, -8.5, 0.0, 0.0, "molblock")
    assert plain.cnn_score is None and plain.cnn_affinity is None
    assert "cnn_score" not in plain.to_json() and "cnn_affinity" not in plain.to_json()
    assert Pose.from_json(plain.to_json()) == plain

    scored = replace(plain, cnn_score=0.976, cnn_affinity=9.30)
    again = Pose.from_json(scored.to_json())
    assert again == scored and again is not None
    assert again.cnn_score == 0.976 and again.cnn_affinity == 9.30
    damaged = {**scored.to_json(), "cnn_score": "high", "cnn_affinity": True}
    read = Pose.from_json(damaged)
    assert read is not None and read.cnn_score is None and read.cnn_affinity is None


def test_a_run_knows_whether_a_network_scored_it() -> None:
    """What puts the two columns on the panel: gnina asked for no CNN scoring at all gives
    poses with neither number, and shows neither column."""
    poses = tuple(Pose("ethanol", rank, -8.0, 0.0, 0.0, "block") for rank in (1, 2))
    assert not DockedPoses("1CRN", poses).scored_by_cnn
    scored = (replace(poses[0], cnn_score=0.5), poses[1])
    assert DockedPoses("1CRN", scored, scoring=GNINA).scored_by_cnn


def test_a_document_saved_before_strain_still_reads() -> None:
    saved = {
        "ligand": "ethanol",
        "rank": 1,
        "affinity": -8.5,
        "rmsd_lb": 0.0,
        "rmsd_ub": 0.0,
        "molblock": "molblock",
    }
    pose = Pose.from_json(saved)
    assert pose is not None and pose.strain is None


def test_a_run_knows_whether_any_of_its_poses_was_measured() -> None:
    """Any, not all: a canceled measurement keeps the poses it finished, and the column has to
    appear for those."""
    poses = tuple(Pose("ethanol", rank, -8.0, 0.0, 0.0, "block") for rank in (1, 2))
    run = DockedPoses("1CRN", poses)
    assert not run.strained
    measured = run.with_strain({1: PoseStrain(3.0)})
    assert measured.strained
    assert measured.poses[0].strain is None and measured.poses[1].strain == PoseStrain(3.0)
    assert [p.rank for p in measured.poses] == [1, 2], "strain does not re-rank"
    assert not run.strained, "the run that went in is unchanged"


def test_a_run_can_be_put_back_where_it_was_with_more_worked_out_about_it() -> None:
    """A strain adds to a run rather than making one: it keeps its number and its place."""
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    first = workspace.add_docked(RUN)
    second = workspace.add_docked(DockedPoses("1ATP", RUN.poses[:1], RESCORED, scoring="vina"))
    measured = first.with_strain({0: PoseStrain(9.5)})
    moved = []
    workspace.runsChanged.connect(moved.append)
    assert workspace.replace_docked(measured)
    assert moved == ["1ATP"]
    assert workspace.runs("1ATP") == (measured, second), "in its own place, not at the end"
    assert workspace.docked("1ATP", 1).poses[0].strain == PoseStrain(9.5)
    assert workspace.docked("1ATP") == second, "still the newest run"


def test_a_run_that_is_gone_is_not_put_back() -> None:
    """The chemist removed it while the job was out: it is not to reappear."""
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    first = workspace.add_docked(RUN)
    assert workspace.drop_docked("1ATP", 1)
    assert not workspace.replace_docked(first.with_strain({0: PoseStrain(9.5)}))
    assert workspace.runs("1ATP") == ()
    assert not workspace.replace_docked(DockedPoses("nobody", RUN.poses, number=1))
