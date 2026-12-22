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
"""Pharmacophores kept with the document: their saved form and the store."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from chemsuite.apps.viewer.pharmacophore.model import (
    ACCEPTOR,
    DONOR,
    FROM_RECEPTOR,
    HYDROPHOBE,
    Exclusion,
    Feature,
    Hypothesis,
)
from chemsuite.apps.viewer.workspace.file import remap
from chemsuite.apps.viewer.workspace.pharmacophores import Kept, Pharmacophores
from chemsuite.apps.viewer.workspace.workspace import VERSION, MacromoleculeWorkspace
from chemsuite.core.assets import AssetStore

from .test_session import _add

HYPOTHESIS = Hypothesis(
    name="1ATP site",
    features=(
        Feature.make(ACCEPTOR, (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)),
        Feature.make(DONOR, (4.0, 0.0, 0.0), (1.0, 0.0, 0.0)),
        Feature.make(HYDROPHOBE, (0.0, 3.0, 0.0)),
    ),
    exclusions=(Exclusion.make((0.0, 0.0, 5.0), 1.4),),
    made=FROM_RECEPTOR,
    source="1ATP ATP",
)


def test_a_kept_pharmacophore_survives_its_saved_form() -> None:
    kept = Kept("h1", "1ATP", HYPOTHESIS, visible=False, hidden=frozenset({1}))
    assert Kept.from_json(kept.to_json()) == kept
    saved = Kept("h2", "1ATP", HYPOTHESIS).to_json()
    assert "visible" not in saved and "hidden" not in saved  # the plain case stays small
    assert Kept.from_json(saved).visible and Kept.from_json(saved).hidden == frozenset()


def test_hiding_a_feature_is_not_disabling_it() -> None:
    kept = Kept("h1", "1ATP", HYPOTHESIS)
    assert kept.drawn == HYPOTHESIS.features and kept.shows(0)
    hidden = kept.showing(0, False)
    assert not hidden.shows(0) and hidden.drawn == HYPOTHESIS.features[1:]
    # hiding changes nothing about matching: every feature is still enabled and needed
    assert hidden.hypothesis.enabled == HYPOTHESIS.features and hidden.hypothesis.needed == 3
    assert hidden.showing(0, True) == kept
    assert replace(kept, visible=False).drawn == ()


def test_a_moved_protein_takes_its_pharmacophore_with_it() -> None:
    transform = np.eye(4)
    transform[:3, 3] = [1.0, 2.0, 3.0]
    moved = Kept("h1", "1ATP", HYPOTHESIS).moved(transform)
    assert moved.hypothesis.features[0].center == pytest.approx((2.0, 2.0, 3.0))
    assert moved.hypothesis.features[0].direction == pytest.approx((0.0, 0.0, 1.0))
    assert moved.hypothesis.exclusions[0].center == pytest.approx((1.0, 2.0, 8.0))


def test_damaged_saved_pharmacophores_raise_value_error_and_nothing_else() -> None:
    for saved in ("h1", ["h1"], {}, {"protein": "1ATP"}, {"protein": 3, "pharmacophore": {}}):
        with pytest.raises(ValueError):
            Kept.from_json(saved)
    with pytest.raises(ValueError):  # a feature without a center
        Kept.from_json({"protein": "1ATP", "pharmacophore": {"features": [{"kind": "A"}]}})
    with pytest.raises(ValueError):  # a hidden list that is not a list
        Kept.from_json({"protein": "1ATP", "pharmacophore": {}, "hidden": 2})


def test_the_store_numbers_lists_and_removes_them() -> None:
    store = Pharmacophores()
    counted: list[int] = []
    store.changed.connect(lambda: counted.append(1))
    first = store.add("1ATP", HYPOTHESIS)
    second = store.add("1ATP", Hypothesis(name="second"))
    third = store.add("5GNK", Hypothesis(name="third"))
    assert [one.id for one in store] == ["h1", "h2", "h3"] and len(counted) == 3
    assert store.of("1ATP") == (first, second) and store.of("5GNK") == (third,)
    assert store.proteins() == ("1ATP", "5GNK") and store.get("h2") == second
    assert store.remove("h2") and not store.remove("h2")
    assert len(store) == 2 and store.of("1ATP") == (first,)
    fourth = store.add("1ATP", Hypothesis(name="fourth"))
    assert fourth.id == "h4"  # a free id, never one in use


def test_the_store_renames_hides_and_replaces() -> None:
    store = Pharmacophores()
    kept = store.add("1ATP", HYPOTHESIS)
    assert store.rename(kept.id, "renamed") and not store.rename(kept.id, "renamed")
    assert store.get(kept.id).name == "renamed"
    assert store.set_visible(kept.id, False) and not store.set_visible(kept.id, False)
    assert not store.get(kept.id).visible and store.get(kept.id).drawn == ()
    assert store.set_visible(kept.id, True)
    assert store.set_feature_visible(kept.id, 1, False)
    assert not store.set_feature_visible(kept.id, 1, False)
    assert store.get(kept.id).hidden == frozenset({1})
    edited = Hypothesis(name="renamed", features=HYPOTHESIS.features[:1])
    assert store.set_hypothesis(kept.id, edited) and not store.set_hypothesis(kept.id, edited)
    assert store.get(kept.id).hypothesis == edited
    assert not store.rename("nobody", "x") and not store.set_visible("nobody", True)
    assert not store.set_feature_visible("nobody", 0, True)
    assert not store.set_hypothesis("nobody", edited)
    store.clear()
    assert not store and len(store) == 0


def test_the_workspace_keeps_pharmacophores_and_saves_them_with_the_document() -> None:
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    assert not workspace.pharmacophores and workspace.revision == 0
    kept = workspace.pharmacophores.add("1ATP", HYPOTHESIS)
    assert workspace.revision == 1
    saved = workspace.capture()
    assert saved["pharmacophores"] == [kept.to_json()]

    again = MacromoleculeWorkspace(store, saved, deferred=False)
    assert again.pharmacophores.of("1ATP") == (kept,) and again.revision == 0


def test_a_pharmacophore_whose_protein_has_gone_is_not_saved_but_is_still_here() -> None:
    workspace = MacromoleculeWorkspace(AssetStore(), deferred=False)  # no 1ATP in this store
    workspace.pharmacophores.add("1ATP", HYPOTHESIS)
    assert workspace.capture() is None  # left out on the way out
    assert len(workspace.pharmacophores) == 1  # kept, so undoing the removal brings it back


def test_an_entry_from_a_newer_chemsuite_is_kept_as_it_stands() -> None:
    store = AssetStore()
    _add(store)
    future = {
        "id": "h1",
        "protein": "1ATP",
        "pharmacophore": {"version": VERSION + 7, "name": "later", "features": []},
        "surprise": True,
    }
    saved = {"version": VERSION, "session": {}, "view": {}, "pharmacophores": [future]}
    workspace = MacromoleculeWorkspace(store, saved, deferred=False)
    assert len(workspace.pharmacophores) == 0 and bool(workspace.pharmacophores)
    assert workspace.capture()["pharmacophores"] == [future]


def test_a_damaged_entry_is_left_out_and_the_rest_still_load() -> None:
    store = Pharmacophores()
    added = store.load([Kept("h1", "1ATP", HYPOTHESIS).to_json(), {"protein": "1ATP"}, "junk"])
    assert added == 1 and [one.id for one in store] == ["h1"]
    assert store.load("not a list") == 0


def test_a_session_file_remaps_the_protein_a_pharmacophore_was_built_in() -> None:
    saved = {"pharmacophores": [Kept("h1", "1ATP", HYPOTHESIS).to_json()]}
    out = remap(saved, {"1ATP": "1ATP-2"})
    assert out["pharmacophores"][0]["protein"] == "1ATP-2"
    store = Pharmacophores()
    store.load(saved["pharmacophores"], {"1ATP": "1ATP-2"})
    assert store.of("1ATP-2") and not store.of("1ATP")


def test_taking_a_session_file_brings_its_pharmacophores(tmp_path) -> None:
    store = AssetStore()
    _add(store)
    first = MacromoleculeWorkspace(store, deferred=False)
    first.pharmacophores.add("1ATP", HYPOTHESIS)
    saved = first.capture()

    added = MacromoleculeWorkspace(store, deferred=False)
    added.pharmacophores.add("1ATP", Hypothesis(name="here already"))
    added.take(saved, replace=False)
    assert [one.name for one in added.pharmacophores] == ["here already", "1ATP site"]

    stood_in = MacromoleculeWorkspace(store, deferred=False)
    stood_in.pharmacophores.add("1ATP", Hypothesis(name="here already"))
    stood_in.take(saved, replace=True)
    assert [one.name for one in stood_in.pharmacophores] == ["1ATP site"]


def test_one_feature_is_edited_in_place_and_every_index_stays() -> None:
    store = Pharmacophores()
    kept = store.add("1ATP", HYPOTHESIS)
    store.set_feature_visible(kept.id, 2, False)
    seen = []
    store.changed.connect(lambda: seen.append(len(store)))
    wider = replace(HYPOTHESIS.features[1], tolerance=2.5, weight=1.5, label="hinge")
    assert store.set_feature(kept.id, 1, wider)
    edited = store.get(kept.id)
    assert edited.hypothesis.features[1] == wider
    assert edited.hypothesis.features[0] == HYPOTHESIS.features[0]
    assert edited.hidden == frozenset({2})  # what is hidden still names the same feature
    assert seen == [1]
    assert not store.set_feature(kept.id, 1, wider)  # the same feature again changes nothing
    assert not store.set_feature(kept.id, 7, wider) and not store.set_feature("h9", 0, wider)
    assert not store.set_feature(kept.id, -1, wider)


def test_a_feature_is_added_at_the_end_so_no_index_moves() -> None:
    store = Pharmacophores()
    kept = store.add("1ATP", HYPOTHESIS)
    store.set_feature_visible(kept.id, 0, False)
    one = Feature.make(ACCEPTOR, (9.0, 9.0, 9.0))
    assert store.add_feature(kept.id, one) == one
    after = store.get(kept.id)
    assert after.hypothesis.features == (*HYPOTHESIS.features, one)
    assert after.hidden == frozenset({0})
    assert store.add_feature("h9", one) is None


def test_removing_a_feature_brings_what_is_hidden_down_with_it() -> None:
    store = Pharmacophores()
    kept = store.add("1ATP", HYPOTHESIS)
    store.set_feature_visible(kept.id, 0, False)
    store.set_feature_visible(kept.id, 2, False)
    assert store.get(kept.id).hidden == frozenset({0, 2})
    assert store.remove_feature(kept.id, 1)
    after = store.get(kept.id)
    assert after.hypothesis.features == (HYPOTHESIS.features[0], HYPOTHESIS.features[2])
    assert after.hidden == frozenset({0, 1})  # the hydrophobe was hidden and still is
    assert after.hypothesis.exclusions == HYPOTHESIS.exclusions
    assert store.remove_feature(kept.id, 0)
    assert store.get(kept.id).hidden == frozenset({0})
    assert not store.remove_feature(kept.id, 4) and not store.remove_feature("h9", 0)
