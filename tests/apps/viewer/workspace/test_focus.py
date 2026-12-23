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
"""Focusing atoms other than a ligand: a residue, a chain, a selection."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from chemsuite.apps.viewer.ligands import interactions as contacts
from chemsuite.apps.viewer.look import scene as scenes
from chemsuite.apps.viewer.structure import io
from chemsuite.apps.viewer.workspace import focus
from chemsuite.apps.viewer.workspace.session import WorkbenchSession
from chemsuite.core.assets import Asset, AssetStore, PutAsset

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


def _add(store: AssetStore, name: str, file: str) -> None:
    asset = Asset(name, "protein", name, io.read(DATA / file), {})
    store.edit(f"Open {name}", [PutAsset(name, None, asset)])


@pytest.fixture
def store() -> AssetStore:
    store = AssetStore()
    _add(store, "1ATP", "1atp.cif.gz")
    return store


@pytest.fixture
def session(store) -> WorkbenchSession:
    return WorkbenchSession(store)


def test_a_residue_is_seen_with_the_ligand_beside_it(session) -> None:
    lysine = session.evaluate("protein and resi 72")
    assert focus.on_atoms(session, lysine)
    shown = session.display("1ATP")
    s, mask = shown.structure, lysine["1ATP"]
    atp = (s.res_name[s.residue_of] == "ATP") & shown.active
    assert (shown.styles[mask] == scenes.STICK).all()
    assert not shown.ghost[atp].any() and (shown.styles[atp] == scenes.STICK).all()
    around = ~shown.ghost & shown.active & ~mask & (s.res_kind[s.residue_of] == 0)
    assert around.any() and (shown.styles[around] == scenes.WIRE).all()
    assert shown.ghost.any() and np.array_equal(shown.query, mask)
    # nothing that works on the ligand in hand takes the residue for one
    assert session.focused_residue() is None and session.focused_ligand() is None
    assert session.focused_protein() == "1ATP"
    kept, target = focus.in_view(session)
    assert len(target) == mask.sum() < len(kept)


def test_a_chain_keeps_its_look_and_only_the_rest_fades(session) -> None:
    shown = session.display("1ATP")
    styles, query = shown.styles.copy(), shown.query.copy()
    chain = session.evaluate("chain E and protein")
    focus.on_atoms(session, chain)
    assert np.array_equal(shown.styles, styles) and np.array_equal(shown.query, query)
    assert not shown.ghost[chain["1ATP"]].any()
    s = shown.structure
    assert not shown.ghost[(s.res_name[s.residue_of] == "ATP")].any()  # bound to it
    assert shown.ghost.any()
    session.clear_focus()
    assert not session.has_focus and not shown.ghost.any() and focus.in_view(session) is None


def test_a_short_chain_is_shown_as_sticks_however_many_waters_it_has(session) -> None:
    chain = session.evaluate("chain I")["1ATP"]  # a 20-residue inhibitor and its waters
    shown = session.display("1ATP")
    s = shown.structure
    assert len(np.unique(s.residue_of[chain])) > focus.MOST_STICKS
    focus.on_atoms(session, {"1ATP": chain})
    assert (shown.styles[chain & (s.res_kind[s.residue_of] == 0)] == scenes.STICK).all()


def test_a_ligands_atoms_focus_the_ligand(session) -> None:
    assert focus.on_atoms(session, session.evaluate("resn ATP and name N6"))
    assert session.focused_residue() is not None and not session.focus_area
    focus.on_atoms(session, session.evaluate("protein and resi 72"))
    assert session.focused is None
    session.focus("1ATP", session.ligands()[0][1])
    assert not session.focus_area
    assert not focus.on_atoms(session, session.evaluate("none"))  # nothing: the focus stays
    assert session.focused is not None


def test_a_selection_over_two_proteins_is_focused_in_both(session, store) -> None:
    _add(store, "1CRN", "1crn.cif.gz")
    focus.on_atoms(session, session.evaluate("protein and resi 10-12"))
    assert set(session.focus_area) == {"1ATP", "1CRN"}
    assert all(d.ghost.any() for d in session.displays)
    store.undo()  # one of them is gone
    assert set(session.focus_area) == {"1ATP"}


def test_a_focused_area_reopens_as_it_was(session, store) -> None:
    focus.on_atoms(session, session.evaluate("protein and resi 72"))
    again = WorkbenchSession(store)
    again.set_state(session.state())
    old, new = session.display("1ATP"), again.display("1ATP")
    assert again.focus_area == session.focus_area
    assert np.array_equal(old.ghost, new.ghost) and np.array_equal(old.styles, new.styles)
    for bad in ("junk", {"1ATP": "x"}, {"1ATP": ["y"]}, {"gone": [1]}, {"1ATP": [-1]}):
        again.set_state({**session.state(), "focus_area": bad})
        assert again.focus_area == {} and not again.has_focus


def test_a_new_protein_draws_the_interaction_types_the_others_do(session, store) -> None:
    assert not session.interaction_kind_shown(contacts.HYDROPHOBIC)
    session.show_interaction_kind(contacts.HYDROPHOBIC, True)
    _add(store, "1CRN", "1crn.cif.gz")
    assert session.interaction_kind_shown(contacts.HYDROPHOBIC)


def test_a_focus_draws_only_its_surroundings_of_the_protein_s_interactions(session) -> None:
    session.show_protein_interactions()
    shown = session.display("1ATP")
    whole = len(session.scene.interactions[0])
    assert focus.on_atoms(session, session.evaluate("protein and resi 72"))
    assert session.protein_interactions_shown  # a switch of its own: a focus leaves it
    found = session.scene.interactions[0]
    assert 0 < len(found) < whole
    assert not (shown.ghost[found.a] | shown.ghost[found.b]).any()
    session.clear_focus()
    assert len(session.scene.interactions[0]) > len(found)
