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
"""The pockets a document keeps: made from a search, saved as they were, and stale once the
protein has been edited under them."""

from __future__ import annotations

import json

import numpy as np
import pytest

from chemsuite.apps.viewer.pockets import Options, find_pockets
from chemsuite.apps.viewer.structure import edit as edits
from chemsuite.apps.viewer.workspace.pockets import (
    FoundPockets,
    PocketRecord,
    box_points,
    lining_atoms,
    record_of,
    stale,
)


@pytest.fixture
def record(lysozyme) -> PocketRecord:
    """3HTB searched once, as the document keeps it."""
    return record_of("3HTB", find_pockets(lysozyme, Options(samples=200)), "2026-12-24T10:00:00")


def saved_again(record: PocketRecord) -> PocketRecord:
    """*record* through the document's JSON and back."""
    return PocketRecord.from_json(json.loads(json.dumps(record.to_json())))


def test_a_search_is_kept_with_its_pockets_ranked(record) -> None:
    assert record.protein == "3HTB"
    assert len(record) == len(record.found) > 1
    assert [kept.name for kept in record.found][:2] == ["Pocket 1", "Pocket 2"]
    spheres = [kept.measures["spheres"] for kept in record.found]
    assert spheres == sorted(spheres, reverse=True), "the engine's ranking is kept"


def test_a_search_is_saved_and_read_back_as_it_was(record) -> None:
    again = saved_again(record)
    assert again.protein == record.protein
    assert again.searched == record.searched
    assert again.options == record.options
    assert [k.name for k in again.found] == [k.name for k in record.found]
    for kept, before in zip(again.found, record.found, strict=True):
        assert kept.measures == before.measures
        assert kept.pocket.score == before.pocket.score
        assert np.array_equal(kept.pocket.atom_uids, before.pocket.atom_uids)
        assert np.array_equal(kept.pocket.apolar, before.pocket.apolar)
        assert kept.pocket.sphere_xyz == pytest.approx(before.pocket.sphere_xyz, abs=5e-4)
        assert kept.pocket.sphere_radius == pytest.approx(before.pocket.sphere_radius, abs=5e-4)


def test_what_is_read_back_is_read_only(record) -> None:
    """A result is shared with whoever asks for it, as the engine's is."""
    pocket = saved_again(record).found[0].pocket
    for array in (pocket.sphere_xyz, pocket.sphere_radius, pocket.apolar, pocket.atom_uids):
        assert not array.flags.writeable


def test_options_a_newer_chemsuite_wrote_are_left_out(record) -> None:
    saved = record.to_json()
    saved["options"]["waisted_only"] = True
    assert PocketRecord.from_json(saved).options == record.options


@pytest.mark.parametrize(
    "damage",
    [
        {"protein": ""},
        {"pockets": "three"},
        {"options": {"join": "wide"}},
        {"options": {"smallest": 9.0}},  # above the largest: the engine refuses it
    ],
)
def test_a_damaged_search_is_refused(record, damage) -> None:
    with pytest.raises(ValueError):
        PocketRecord.from_json({**record.to_json(), **damage})


@pytest.mark.parametrize(
    "damage",
    [{"name": ""}, {"radius": [1.0]}, {"atoms": [-1]}, {"score": "most"}, {"apolar": [10_000]}],
)
def test_a_damaged_pocket_is_refused(record, damage) -> None:
    saved = record.to_json()
    saved["pockets"][0].update(damage)
    with pytest.raises(ValueError):
        PocketRecord.from_json(saved)


def test_a_damaged_search_is_left_out_of_what_loads(record, caplog) -> None:
    kept = FoundPockets()
    kept.load([record.to_json(), {"protein": "4XYZ", "pockets": "none"}])
    assert [r.protein for r in kept] == ["3HTB"]
    assert "damaged pocket search" in caplog.text


def test_only_the_proteins_here_are_saved(record) -> None:
    kept = FoundPockets()
    kept.put(record)
    assert [r["protein"] for r in kept.to_json({"3HTB"})] == ["3HTB"]
    assert kept.to_json({"1ATP"}) == [], "a protein that is gone takes its pockets out of the file"
    assert record.protein in kept, "but they stay until the document is saved, so undo brings them"


def test_a_second_search_takes_the_first_ones_place(record) -> None:
    kept, heard = FoundPockets(), []
    kept.changed.connect(heard.append)
    kept.put(record)
    kept.put(PocketRecord("3HTB", record.options, record.found[:1], record.searched))
    assert len(kept) == 1
    assert len(kept.of("3HTB")) == 1
    assert heard == ["3HTB", "3HTB"]
    assert kept.remove("3HTB") and not kept.remove("3HTB")
    assert kept.of("3HTB") is None


def test_a_duplicated_protein_takes_the_pockets_of_its_original(record) -> None:
    kept = FoundPockets()
    kept.put(record)
    kept.follow("3HTB", "3HTB-copy")
    copy = kept.of("3HTB-copy")
    assert copy is not None and copy.protein == "3HTB-copy"
    assert [k.name for k in copy.found] == [k.name for k in record.found]


def test_the_lining_is_found_by_uid_after_an_edit_elsewhere(record, lysozyme) -> None:
    """A pocket names its atoms by uid, so deleting something else leaves it where it was."""
    kept = record.found[0]
    before = lining_atoms(lysozyme, kept)
    waters = lysozyme.res_name[lysozyme.residue_of] == "HOH"
    gone = waters & ~before
    assert gone.any()
    edited = edits.delete(lysozyme, gone)
    after = lining_atoms(edited, kept)
    assert int(after.sum()) == int(before.sum()) == len(kept.pocket.atom_uids)
    assert set(edited.uid[after].tolist()) == set(lysozyme.uid[before].tolist())
    assert not stale(record, edited)


def test_a_search_is_stale_once_one_of_its_lining_atoms_is_gone(record, lysozyme) -> None:
    edited = edits.delete(lysozyme, lining_atoms(lysozyme, record.found[0]))
    assert stale(record, edited)


def test_a_pockets_extent_is_its_alpha_sphere_centers(record) -> None:
    """What the surface is cut near and the docking box is built around."""
    kept = record.found[0]
    points = box_points(kept)
    assert points.shape == (kept.pocket.spheres, 3)
    assert points == pytest.approx(kept.pocket.sphere_xyz)


def test_superposing_a_protein_moves_the_spheres_of_its_pockets(record) -> None:
    """The spheres are coordinates where the lining is uids, so they are moved by hand."""
    kept = FoundPockets()
    kept.put(record)
    heard: list[str] = []
    kept.changed.connect(heard.append)
    transform = np.eye(4)
    transform[:3, 3] = (10.0, -5.0, 2.5)
    kept.move("3HTB", transform)
    moved = kept.of("3HTB")
    assert moved is not None and heard == ["3HTB"]
    for after, before in zip(moved.found, record.found, strict=True):
        assert after.name == before.name
        assert box_points(after) == pytest.approx(box_points(before) + transform[:3, 3])
        assert np.array_equal(after.pocket.sphere_radius, before.pocket.sphere_radius)
        assert np.array_equal(after.pocket.atom_uids, before.pocket.atom_uids)
        assert np.array_equal(after.pocket.apolar, before.pocket.apolar)
        assert after.measures == before.measures
    kept.move("3HTB", np.linalg.inv(transform))
    back = kept.of("3HTB")
    assert back is not None
    assert box_points(back.found[0]) == pytest.approx(box_points(record.found[0]))


def test_moving_a_protein_that_has_no_pockets_changes_nothing(record) -> None:
    kept, heard = FoundPockets(), []
    kept.put(record)
    kept.changed.connect(heard.append)
    kept.move("1ATP", np.eye(4))
    assert heard == []


def test_the_druggability_score_is_saved_with_the_rest(record) -> None:
    """It is worked out at the search and never again, so the document must carry it."""
    again = saved_again(record)
    for kept in again.found:
        assert 0.0 <= kept.measures["druggability"] <= 1.0
    assert [k.measures["druggability"] for k in again.found] == [
        k.measures["druggability"] for k in record.found
    ]
