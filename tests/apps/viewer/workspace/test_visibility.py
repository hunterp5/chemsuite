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

"""Showing and hiding a part of a protein, which is not the same as including it in
calculations: hiding changes the drawing alone, and what a calculation reads never follows
the view."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.look import scene as scenes
from chemsuite.apps.viewer.structure import parts as structure_parts
from chemsuite.apps.viewer.workspace import parts, visibility
from chemsuite.apps.viewer.workspace.session import WorkbenchSession
from chemsuite.core.assets import AssetStore

from .test_session import _add


@pytest.fixture
def session() -> WorkbenchSession:
    store = AssetStore()
    _add(store)
    return WorkbenchSession(store)


def _atoms(session, expression: str) -> np.ndarray:
    return parts.atoms_of(session, "1ATP", expression)


def test_hiding_a_part_draws_nothing_of_it_and_leaves_its_look_alone(session) -> None:
    shown = session.display("1ATP")
    ligand = _atoms(session, "resn ATP")
    styles = shown.styles.copy()
    session.select({"1ATP": ligand})

    assert visibility.set_shown(session, "1ATP", ligand, False)
    assert visibility.shown_state(session, "1ATP", ligand) == visibility.NONE
    assert not shown.active[ligand].any()  # neither drawn nor pickable
    assert not shown.selected.any()  # and dropped from the selection
    assert shown.included[ligand].all()  # but every calculation still reads it
    assert np.array_equal(shown.styles, styles)  # its sticks are kept for when it comes back
    assert (
        not shown.geometry().spheres.size
        or not np.isin(shown.geometry().atoms, np.flatnonzero(ligand)).any()
    )

    assert visibility.set_shown(session, "1ATP", ligand, True)
    assert visibility.shown_state(session, "1ATP", ligand) == visibility.ALL
    assert np.array_equal(shown.styles, styles)
    assert not visibility.set_shown(session, "1ATP", ligand, True)  # nothing left to change


def test_part_of_a_part_hidden_is_half_an_eye(session) -> None:
    chain = _atoms(session, "chain E and polymer")
    visibility.set_shown(session, "1ATP", _atoms(session, "chain E and resi 50-60"), False)
    assert visibility.shown_state(session, "1ATP", chain) == visibility.SOME


def test_showing_a_part_that_was_drawn_in_nothing_draws_it(session) -> None:
    """A file's waters are hidden by their style when it opens: their eye starts shut, and
    opening it has to give them a style, or nothing would appear."""
    shown = session.display("1ATP")
    waters = _atoms(session, "water")
    assert visibility.shown_state(session, "1ATP", waters) == visibility.NONE
    assert visibility.set_shown(session, "1ATP", waters, True)
    assert visibility.shown_state(session, "1ATP", waters) == visibility.ALL
    heavy = waters & (shown.structure.element != 1)
    assert (shown.styles[heavy] == scenes.BALL_AND_STICK).all()  # as a water is usually drawn


def test_hiding_a_residue_hides_the_hydrogens_on_it() -> None:
    """A selection expression names heavy atoms; a hydrogen goes with the atom it hangs off."""
    store = AssetStore()
    _add(store, "1D3Z", "1d3z_2models.cif.gz")  # an NMR model, hydrogens and all
    session = WorkbenchSession(store)
    shown = session.display("1D3Z")
    s = shown.structure
    hydrogens = np.flatnonzero(s.element == 1)
    assert len(hydrogens)
    residue = int(s.residue_of[hydrogens[0]])
    heavy = (s.residue_of == residue) & (s.element != 1)
    visibility.set_shown(session, "1D3Z", heavy, False)
    assert not shown.active[s.residue_of == residue].any()  # its hydrogens went with it


def test_leaving_a_part_out_does_not_hide_it_and_hiding_does_not_leave_it_out(session) -> None:
    shown = session.display("1ATP")
    waters = _atoms(session, "water")
    assert parts.set_included(session, "1ATP", waters, False, "waters")
    shown = session.display("1ATP")  # the asset's meta changed: the display is re-read
    assert not shown.included[waters].any()
    assert shown.active[waters].all()  # still drawn (as its own style says) and selectable
    assert session.select_text("water", protein="1ATP")

    session.clear_selection()
    ligand = _atoms(session, "resn ATP")
    visibility.set_shown(session, "1ATP", ligand, False)
    asset = session.store.assets["1ATP"]
    left_out = structure_parts.excluded(asset.meta, shown.structure)
    assert not left_out[ligand].any()  # hiding is no edit of the document
    assert session.store.undo() == "Exclude waters"  # the one step made here


def test_hiding_a_structure_hides_its_parts_and_shows_them_as_they_were(session) -> None:
    """A structure's eye is over its parts': while it is hidden every part reads NONE, and
    showing it again brings back exactly what was drawn, waters and all."""
    shown = session.display("1ATP")
    ligand, chain = _atoms(session, "resn ATP"), _atoms(session, "chain E and polymer")
    visibility.set_shown(session, "1ATP", ligand, False)  # one part hidden by hand

    assert visibility.structure_state(session, "1ATP") == visibility.SOME
    assert visibility.set_structure_shown(session, "1ATP", False)
    assert visibility.structure_state(session, "1ATP") == visibility.NONE
    assert visibility.shown_state(session, "1ATP", chain) == visibility.NONE  # its parts too
    assert visibility.shown_state(session, "1ATP", ligand) == visibility.NONE

    assert visibility.set_structure_shown(session, "1ATP", True)
    assert shown.visible
    assert visibility.shown_state(session, "1ATP", chain) == visibility.ALL
    assert visibility.shown_state(session, "1ATP", ligand) == visibility.NONE  # as it was
    assert visibility.structure_state(session, "1ATP") == visibility.SOME


def test_showing_a_half_drawn_structure_draws_the_rest(session) -> None:
    ligand = _atoms(session, "resn ATP")
    visibility.set_shown(session, "1ATP", ligand, False)
    assert visibility.set_structure_shown(session, "1ATP", True)  # half: the rest comes back
    assert visibility.structure_state(session, "1ATP") == visibility.ALL
    assert visibility.shown_state(session, "1ATP", ligand) == visibility.ALL
    assert not visibility.set_structure_shown(session, "1ATP", True)


def test_drawing_a_part_of_a_hidden_structure_brings_it_back_with_that_part_alone(session):
    shown = session.display("1ATP")
    ligand, chain = _atoms(session, "resn ATP"), _atoms(session, "chain E and polymer")
    visibility.set_structure_shown(session, "1ATP", False)

    assert visibility.set_shown(session, "1ATP", ligand, True)
    assert shown.visible
    assert visibility.shown_state(session, "1ATP", ligand) == visibility.ALL
    assert visibility.shown_state(session, "1ATP", chain) == visibility.NONE
    assert visibility.structure_state(session, "1ATP") == visibility.SOME


def test_leaving_a_structure_out_leaves_every_part_out_in_one_step(session) -> None:
    """A structure's activity mark is over its parts': all of it goes out at once, and one
    part included again leaves the rest out."""
    shown = session.display("1ATP")
    waters, ligand = _atoms(session, "water"), _atoms(session, "resn ATP")
    every = parts.whole(session, "1ATP")

    assert parts.set_included(session, "1ATP", every, False, "1ATP")
    shown = session.display("1ATP")
    assert not shown.included.any()
    assert parts.included_state(session, "1ATP", every) == parts.NONE
    assert parts.included_state(session, "1ATP", waters) == parts.NONE
    assert shown.active[ligand].all()  # left out, and still drawn and selectable

    assert parts.set_included(session, "1ATP", ligand, True, "ATP E355")
    shown = session.display("1ATP")
    assert parts.included_state(session, "1ATP", ligand) == parts.ALL
    assert parts.included_state(session, "1ATP", every) == parts.SOME
    assert parts.included_state(session, "1ATP", waters) == parts.NONE
    assert session.store.undo() == "Include ATP E355"
    assert parts.included_state(session, "1ATP", parts.whole(session, "1ATP")) == parts.NONE
    assert session.store.undo() == "Exclude 1ATP"
    assert session.display("1ATP").included.any()
