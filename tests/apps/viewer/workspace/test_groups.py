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
"""Groups of structures in the proteins list."""

from __future__ import annotations

import pytest

from chemsuite.apps.viewer.workspace import groups
from chemsuite.apps.viewer.workspace.groups import Groups
from chemsuite.apps.viewer.workspace.session import DERIVED_FROM, WorkbenchSession
from chemsuite.core.assets import Asset, AssetStore, PutAsset

from .test_session import _add, structure


@pytest.fixture
def session() -> WorkbenchSession:
    store = AssetStore()
    _add(store, "1ATP", "1atp.cif.gz")
    _add(store, "1CRN", "1crn.cif.gz")
    _add(store, "2CRN", "1crn.cif.gz")
    return WorkbenchSession(store)


def test_a_structure_is_in_one_group_and_empty_groups_go() -> None:
    g = Groups()
    assert g.make("Kinases", ["A", "B"]) == "Kinases"
    assert g.make("Kinases", ["B", "C"]) == "Kinases_2"  # the name taken; B moves
    assert g.members("Kinases") == ["A"] and g.members("Kinases_2") == ["B", "C"]
    g.add("Kinases", ["C"])
    assert g.state() == [["Kinases", ["A", "C"]], ["Kinases_2", ["B"]]]
    g.remove(["B"])
    assert g.names() == ["Kinases"] and g.group_of("B") is None
    assert not g.rename("Kinases", " ") and not g.rename("Nope", "X")
    assert g.rename("Kinases", "Mine") and g.group_of("A") == "Mine"
    g.follow("A", "A copy")
    assert g.members("Mine") == ["A", "A copy", "C"]
    g.ungroup("Mine")
    assert g.state() == []


def test_saved_groups_are_checked_and_merged_beside_others() -> None:
    g = Groups([["Kinases", ["A", "B", 3]], ["bad"], "worse", ["Empty", []]])
    assert g.state() == [["Kinases", ["A", "B"]]]
    g.merge([["Kinases", ["B", "C"]]])  # B stays where it is; the name is taken
    assert g.state() == [["Kinases", ["A", "B"]], ["Kinases_2", ["C"]]]


def test_a_group_shows_and_hides_its_structures_and_is_saved(session) -> None:
    heard = []
    session.proteinsChanged.connect(lambda: heard.append(True))
    made = groups.make(session, "Proteases", ["1CRN", "2CRN"])
    assert made == "Proteases" and heard and session.revision == 1
    heard.clear()
    groups.set_visible(session, made, False)
    assert len(heard) == 1  # once, for both
    assert [d.visible for d in session.displays] == [True, False, False]
    state = session.state()
    again = WorkbenchSession(session.store)
    again.set_state(state)
    assert again.groups.state() == [["Proteases", ["1CRN", "2CRN"]]]
    assert groups.present(again, made) == ["1CRN", "2CRN"]
    again.merge_state(state)
    assert again.groups.names() == ["Proteases"]  # its structures are in a group already
    again.clear_all()
    assert again.groups.state() == []


def test_a_deleted_structure_keeps_its_place_and_a_copy_joins_its_group(session) -> None:
    groups.make(session, "Proteases", ["1CRN", "2CRN"])
    gone = session.store.assets["2CRN"]
    session.store.edit("Delete", [PutAsset("2CRN", gone, None)])
    assert groups.present(session, "Proteases") == ["1CRN"]
    session.store.undo()
    assert groups.present(session, "Proteases") == ["1CRN", "2CRN"]
    copy = Asset("1CRN-p", "protein", "1CRN prepared", structure("1crn.cif.gz"),
                 {DERIVED_FROM: "1CRN"})  # fmt: skip
    session.store.edit("Prepare", [PutAsset("1CRN-p", None, copy)])
    assert session.groups.members("Proteases") == ["1CRN", "1CRN-p", "2CRN"]
    session.copy_look("2CRN", "2CRN-copy")
    assert session.groups.group_of("2CRN-copy") == "Proteases"


def test_a_groups_controls_act_on_every_structure_in_it(session) -> None:
    """Hiding a group hides its structures, and leaving it out is one undoable step over all
    of them."""
    from chemsuite.apps.viewer.workspace import parts, visibility

    groups.make(session, "Crambins", ["1CRN", "2CRN"])
    groups.set_visible(session, "Crambins", False)
    assert [d.visible for d in session.displays] == [True, False, False]
    groups.set_visible(session, "Crambins", True)
    assert all(d.visible for d in session.displays)

    assert groups.included_state(session, "Crambins") == parts.ALL
    assert groups.set_included(session, "Crambins", False)
    assert groups.included_state(session, "Crambins") == parts.NONE
    assert not session.display("1CRN").included.any()
    assert not session.display("2CRN").included.any()
    assert session.display("1ATP").included.any()  # not in the group
    assert visibility.structure_state(session, "1CRN") == visibility.ALL  # still drawn
    assert session.store.undo() == "Exclude group Crambins"  # one step for both
    assert groups.included_state(session, "Crambins") == parts.ALL

    parts.set_included(session, "1CRN", parts.whole(session, "1CRN"), False, "1CRN")
    assert groups.included_state(session, "Crambins") == parts.SOME
