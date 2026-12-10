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

"""A simulation's box and solvent over its protein: drawn while the protein is shown and each
is asked for, never selected or measured, and stepped with the protein's run."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from chemsuite.core.assets import Asset, AssetStore, PutAsset
from chemsuite.macromolecule.look import scene as scenes
from chemsuite.macromolecule.simulate import solvent as solvents
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.workspace import solvent
from chemsuite.macromolecule.workspace.session import WorkbenchSession

from ..simulate.test_solvent import DODECAHEDRON, solvated

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"


@pytest.fixture
def session():
    store = AssetStore()
    s = io.read(DATA / "1crn.cif.gz")
    store.edit("Open", [PutAsset("1CRN", None, Asset("1CRN", "protein", "1CRN", s, {}))])
    session = WorkbenchSession(store, deferred=False)
    yield session
    session.close()


def shown_of(session, frames=None, source="sys") -> solvent.Shown:
    protein = session.display("1CRN")
    system, xyz = solvated(protein.structure)
    placed = solvents.place(system, xyz, protein.structure, protein.xyz)
    display = solvent.solvent_display(protein, placed.solvent, frames, 1.0, source)
    return solvent.Shown(source, display, placed.vectors, placed.center, placed.transform)


def test_the_solvent_is_drawn_while_its_protein_is_shown_and_water_asked_for(session) -> None:
    held = shown_of(session)
    session.solvation.put("1CRN", held)
    assert held.solvent in session.all_displays()
    assert session.solvation.holds(held.solvent) and session.solvation.showing("sys") == "1CRN"
    s = held.solvent.structure
    water = s.res_kind[s.residue_of] == 3
    assert (held.solvent.styles[water] == scenes.WIRE).all()
    assert (held.solvent.styles[~water] == scenes.BALL_AND_STICK).all()
    assert len(session.solvation.cells(session.displays)) == 1
    held.water = False
    assert held.solvent not in session.all_displays()
    session.set_visible("1CRN", False)
    held.water = True
    assert held.solvent not in session.all_displays()
    assert not session.solvation.cells(session.displays)
    session.set_visible("1CRN", True)
    held.box = False
    assert not session.solvation.cells(session.displays)
    assert session.solvation.remove("1CRN") and not session.solvation.remove("1CRN")
    assert held.solvent not in session.all_displays()


def test_the_solvent_is_never_measured(session) -> None:
    session.solvation.put("1CRN", shown_of(session))
    session.built()  # as the bridge does once it has put it
    session.measure(2)
    scene = session.scene
    atoms = sum(d.structure.n_atoms for d in scene.displays)
    found = [a for a in range(atoms) if session.solvation.holds(scene.locate(a)[0])]
    assert found
    assert session.pick(found[0]) and session.picked == []


def test_a_run_s_solvent_and_box_step_with_its_protein(session) -> None:
    protein = session.display("1CRN")
    frames = np.repeat(protein.structure.coords[:1], 3, axis=0)
    protein.play(frames, 1.0, "run")
    held = shown_of(session, source="run")
    n = held.solvent.structure.n_atoms
    water = np.zeros((3, n, 3), np.float32) + np.arange(3, dtype=np.float32)[:, None, None]
    held.solvent.play(water, 1.0, "run")
    boxes = np.stack([np.array(DODECAHEDRON) * (1 + k / 10) for k in range(3)])
    held.vectors, held.center = boxes, np.zeros((3, 3)) + np.arange(3)[:, None]
    held.transform = np.repeat(np.eye(4)[None], 3, axis=0)
    session.solvation.put("1CRN", held)
    protein.set_frame(2)
    session.all_displays()
    assert held.solvent.frame == 2
    ((vectors, center, _transform),) = session.solvation.cells(session.displays)
    assert np.allclose(vectors, boxes[2]) and np.allclose(center, 2)
    protein.stop_playing()  # its own coordinates: the run's first frame of the rest
    session.all_displays()
    assert held.solvent.frame == 0


def test_a_run_s_box_and_solvent_go_when_it_stops_playing(session) -> None:
    protein = session.display("1CRN")
    protein.play(np.repeat(protein.structure.coords[:1], 2, axis=0), 1.0, "run")
    held = shown_of(session, source="run")
    held.played = True
    session.solvation.put("1CRN", held)
    assert held.solvent in session.all_displays() and session.solvation.cells(session.displays)
    protein.stop_playing()  # as the models bar's ✕ does, the bridge not asked
    assert held.solvent not in session.all_displays()
    assert not session.solvation.cells(session.displays)
