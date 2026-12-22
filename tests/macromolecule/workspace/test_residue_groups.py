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
"""Residue groups: made and edited from residues, colored on the ribbon over what is there and
taken off again, and kept through edits, copies, saving and session files."""

from __future__ import annotations

import json

import numpy as np
import pytest

from chemsuite.core.assets import Asset, AssetStore, PutAsset
from chemsuite.macromolecule.structure import edit
from chemsuite.macromolecule.workspace import file, painting
from chemsuite.macromolecule.workspace import residue_groups as kept
from chemsuite.macromolecule.workspace.residue_groups import ALL, NONE, SOME, ResidueGroups
from chemsuite.macromolecule.workspace.session import DERIVED_FROM, WorkbenchSession

from .test_session import _add

REGION = (230, 60, 60)


@pytest.fixture
def session() -> WorkbenchSession:
    store = AssetStore()
    _add(store)
    _add(store, "1CRN", "1crn.cif.gz")
    return WorkbenchSession(store)


def _span(session, first: int, last: int, protein: str = "1ATP", chain: str = "E") -> np.ndarray:
    s = session.display(protein).structure
    return np.flatnonzero((s.chain_name[s.chain_of] == chain) & (s.res_seq >= first)
                          & (s.res_seq <= last) & (s.res_kind == s.res_kind[0]))  # fmt: skip


def _make(session, first: int, last: int, name: str = "Site") -> str:
    (made,) = kept.make(session, name, {"1ATP": _span(session, first, last)})
    return made.key


def _shows(session, key: str) -> int:
    return kept.showing(session, session.residue_groups.get(key))


def _ribbon(session, first: int, last: int) -> list[int]:
    return session.display("1ATP").ribbon[_span(session, first, last)].tolist()


def test_a_group_takes_whole_residues_of_each_protein_selected(session) -> None:
    session.select_text("name CB and resi 10-12", protein="1CRN")
    chosen = kept.selected(session)
    assert len(chosen["1CRN"]) == 3 and "1ATP" not in chosen
    chosen["1ATP"] = _span(session, 50, 52)
    before = session.revision
    made = kept.make(session, "Site", chosen)
    assert {r.protein: r.name for r in made} == {"1ATP": "Site", "1CRN": "Site"}
    assert session.revision > before
    assert _shows(session, made[0].key) == NONE  # nothing is colored until asked
    (again,) = kept.make(session, "Site", {"1ATP": _span(session, 60, 61)})
    assert again.name == "Site 2"
    assert again.rgb != next(r for r in made if r.protein == "1ATP").rgb


def test_adding_and_removing_colors_with_the_group(session) -> None:
    key = _make(session, 50, 52)
    assert kept.add(session, key, _span(session, 52, 53)) == 1
    assert _shows(session, key) == NONE
    kept.show(session, key)
    kept.add(session, key, _span(session, 54, 55))
    assert _shows(session, key) == ALL and -1 not in _ribbon(session, 50, 55)
    assert kept.remove(session, key, _span(session, 50, 51)) == 2
    assert _ribbon(session, 50, 51) == [-1, -1] and _shows(session, key) == ALL
    kept.remove(session, key, _span(session, 1, 350))  # the last of them: the group goes
    assert session.residue_groups.get(key) is None
    assert set(_ribbon(session, 50, 55)) == {-1}


def test_a_color_covers_what_is_there_and_gives_it_back(session) -> None:
    painting.show(session, "1ATP", _span(session, 51, 52), REGION)
    region = _ribbon(session, 51, 52)
    key = _make(session, 50, 55)  # the region lies wholly inside it
    kept.show(session, key)
    assert _shows(session, key) == ALL
    kept.hide(session, key)
    assert _ribbon(session, 50, 53) == [-1, *region, -1]


def test_overlapping_groups_come_off_in_any_order(session) -> None:
    a, b = _make(session, 50, 54, "A"), _make(session, 53, 57, "B")
    kept.show(session, a)
    kept.show(session, b)
    assert (_shows(session, a), _shows(session, b)) == (SOME, ALL)
    kept.hide(session, b)
    assert _shows(session, a) == ALL
    kept.show(session, b)
    kept.recolor(session, a, (1, 2, 3))
    kept.hide(session, b)
    assert _shows(session, a) == ALL  # what B covered has A's new color
    kept.show(session, b)
    kept.hide(session, a)
    kept.hide(session, b)  # A was turned off meanwhile: it does not come back
    assert set(_ribbon(session, 50, 57)) == {-1}


def test_a_scheme_empties_it_and_a_new_color_turns_it_on(session) -> None:
    key = _make(session, 50, 52)
    kept.recolor(session, key, (9, 9, 9))
    assert _shows(session, key) == ALL
    session.colour_by("chain", everything=True)
    assert _shows(session, key) == NONE
    kept.show(session, key)
    kept.delete(session, key)
    assert set(_ribbon(session, 50, 52)) == {-1} and not session.residue_groups


def test_waters_have_no_ribbon_to_color(session) -> None:
    s = session.display("1ATP").structure
    waters = np.flatnonzero(s.res_name == "HOH")[:3]
    (made,) = kept.make(session, "Waters", {"1ATP": waters})
    kept.show(session, made.key)
    assert _shows(session, made.key) == NONE
    kept.add(session, made.key, _span(session, 50, 50))
    kept.show(session, made.key)
    assert _shows(session, made.key) == ALL  # the residue that has one


def test_a_group_stays_on_its_residues_through_edits_and_undo(session) -> None:
    key = _make(session, 50, 55)
    kept.show(session, key)
    s = session.display("1ATP").structure
    gone = np.isin(s.residue_of, _span(session, 1, 51))
    session.edit("Delete", {"1ATP": edit.delete(s, gone)})
    left = kept.residues_of(session.display("1ATP").structure, session.residue_groups.get(key))
    assert session.display("1ATP").structure.res_seq[left].tolist() == [52, 53, 54, 55]
    assert _shows(session, key) == ALL
    session.store.edit("Delete", [PutAsset("1ATP", session.store.assets["1ATP"], None)])
    assert kept.present(session, "1ATP") == [] and session.state()["residue_groups"] == []
    session.store.undo()
    session.store.undo()
    assert len(kept.residues_of(session.display("1ATP").structure,
                                session.residue_groups.get(key))) == 6  # fmt: skip


def test_copies_take_the_groups_with_them(session) -> None:
    key = _make(session, 50, 55)
    kept.show(session, key)
    source = session.store.assets["1ATP"]
    session.copy_look("1ATP", "copy")
    copy = Asset("copy", "protein", "copy", source.payload, {})
    session.store.edit("Duplicate", [PutAsset("copy", None, copy)])
    (copied,) = session.residue_groups.of("copy")
    assert copied.key != key and _shows(session, copied.key) == ALL
    prepared = Asset("prep", "protein", "prep", source.payload, {DERIVED_FROM: "1ATP"})
    session.store.edit("Prepare", [PutAsset("prep", None, prepared)])
    (followed,) = session.residue_groups.of("prep")
    assert _shows(session, followed.key) == NONE  # it opens with the usual look
    kept.rename(session, followed.key, "Mine")
    session.store.undo()
    session.store.redo()
    assert [r.name for r in session.residue_groups.of("prep")] == ["Mine"]


def test_groups_are_saved_merged_renamed_and_cleared(session) -> None:
    painting.show(session, "1ATP", _span(session, 51, 52), REGION)
    region = _ribbon(session, 51, 52)
    key = _make(session, 50, 55)
    kept.show(session, key)
    state = json.loads(json.dumps(session.state()))
    again = WorkbenchSession(session.store)
    again.set_state(state)
    assert again.residue_groups.get(key) == session.residue_groups.get(key)
    assert _shows(again, key) == ALL
    kept.hide(again, key)
    assert _ribbon(again, 51, 52) == region  # what it covered was saved too
    out = file.remap({"session": state}, {"1ATP": "1ATP-2"})["session"]
    assert [g["protein"] for g in out["residue_groups"]] == ["1ATP-2"]
    asset = session.store.assets["1ATP"]
    session.store.edit("Open", [PutAsset("1ATP-2", None, Asset("1ATP-2", "protein", "1ATP-2",
                                                               asset.payload, {}))])  # fmt: skip
    session.merge_state(out)
    (added,) = session.residue_groups.of("1ATP-2")
    assert added.key != key and _shows(session, added.key) == ALL
    session.clear_all()
    assert not session.residue_groups
    assert _ribbon(session, 50, 53) == [-1, *region, -1]


def test_damaged_groups_are_left_out() -> None:
    good = {"key": "g1", "protein": "A", "name": "Site", "rgb": [1, 2, 3], "uids": [4, 5]}
    groups = ResidueGroups()
    bad = [{"rgb": [1, 2, 300]}, {"uids": []}, {"uids": ["x"]}, {"under": [[1]]}, {"name": ""}]
    groups.load([good, 3, *({**good, "key": f"b{n}", **wrong} for n, wrong in enumerate(bad))])
    assert [g.key for g in groups] == ["g1"] and groups.free_key() == "g2"
