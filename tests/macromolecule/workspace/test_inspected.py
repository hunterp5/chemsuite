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
"""A report line's residue looked at: sticks, and a ghost of where it was in the source."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from chemsuite.core.assets import Asset, AssetStore, PutAsset
from chemsuite.macromolecule.look import scene as scenes
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.workspace import inspected
from chemsuite.macromolecule.workspace.session import DERIVED_FROM, WorkbenchSession

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"
RESIDUE = 10


@pytest.fixture
def session():
    """1CRN, and a copy made from it with one residue's side chain moved by 1 Å."""
    store = AssetStore()
    s = io.read(DATA / "1crn.cif.gz")
    store.edit("Open", [PutAsset("1CRN", None, Asset("1CRN", "protein", "1CRN", s, {}))])
    coords = s.coords.copy()
    moved = (s.residue_of == RESIDUE) & ~np.isin(s.name, ["N", "CA", "C", "O"])
    coords[:, moved, 0] += 1.0
    copy = Asset("1CRN-min", "protein", "1CRN-min", s.with_coords(coords), {DERIVED_FROM: "1CRN"})
    store.edit("Copy", [PutAsset("1CRN-min", None, copy)])
    session = WorkbenchSession(store, deferred=False)
    yield session
    session.close()


def test_a_residue_looked_at_is_sticks_until_put_back(session) -> None:
    shown = session.display("1CRN-min")
    atoms = shown.structure.residue_of == RESIDUE
    styles = shown.styles.copy()
    assert not (styles[atoms] == scenes.STICK).all()  # a cartoon at first
    assert inspected.look_at(session, "1CRN-min", RESIDUE)
    assert (shown.styles[atoms & shown.active] == scenes.STICK).all()
    assert len(session.all_displays()) == 2  # no source given: no ghost
    inspected.stop(session)
    assert np.array_equal(shown.styles, styles)


def test_where_it_was_is_drawn_faded(session) -> None:
    shown = session.display("1CRN-min")
    assert inspected.look_at(session, "1CRN-min", RESIDUE, "1CRN")
    ghost = session.all_displays()[-1]
    assert ghost.id == inspected.BEFORE + "1CRN-min" and ghost in session.scene.displays
    assert ghost.ghost.all() and (ghost.styles[ghost.active] == scenes.STICK).all()
    s = shown.structure
    assert ghost.structure.n_atoms == int((s.residue_of == RESIDUE).sum())
    assert np.allclose(ghost.xyz, session.display("1CRN").xyz[s.residue_of == RESIDUE])
    inspected.look_at(session, "1CRN-min", RESIDUE - 1, "1CRN")  # did not move: no ghost
    assert len(session.all_displays()) == 2
    inspected.look_at(session, "1CRN-min", RESIDUE, "1CRN")
    inspected.stop(session)
    assert len(session.all_displays()) == 2 and len(session.scene.displays) == 2


def test_a_faded_residue_is_shown_while_looked_at(session) -> None:
    shown = session.display("1CRN-min")
    atoms = shown.structure.residue_of == RESIDUE
    shown.ghost[:] = True  # as a Focus elsewhere fades it
    inspected.look_at(session, "1CRN-min", RESIDUE)
    assert not shown.ghost[atoms].any()
    inspected.stop(session)
    assert shown.ghost.all()
