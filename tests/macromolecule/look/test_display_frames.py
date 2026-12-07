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

"""A run's frames playing over a display: beside its structure, never inside it."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.look.display import Display
from chemsuite.macromolecule.structure.model import Structure


def frames_of(s: Structure, k: int = 3) -> np.ndarray:
    """*k* frames, frame i the structure moved i Å along x."""
    return np.stack([s.xyz(0) + np.array([i, 0.0, 0.0], np.float32) for i in range(k)])


def test_frames_move_what_is_drawn_but_not_the_structure(crambin) -> None:
    shown = Display("1CRN", "1CRN", crambin)
    shown.play(frames_of(crambin), 10.0, "run")
    assert shown.playing and shown.n_frames == 3 and shown.played == "run"
    assert shown.structure is crambin and crambin.n_models == 1
    assert shown.set_frame(2) and not shown.set_frame(2) and not shown.set_frame(3)
    np.testing.assert_allclose(shown.xyz, crambin.xyz(0) + [2.0, 0.0, 0.0])
    s, model = shown.positioned()
    assert model == 0 and s is not crambin
    np.testing.assert_allclose(s.xyz(0), shown.xyz)
    assert shown.positioned()[0] is s  # the frame's structure is made once
    assert shown.stop_playing() and not shown.playing and not shown.stop_playing()
    np.testing.assert_array_equal(shown.xyz, crambin.xyz(0))
    assert shown.positioned() == (crambin, 0)


def test_the_built_parts_are_of_the_frame_shown(crambin) -> None:
    shown = Display("1CRN", "1CRN", crambin)
    centre = shown.cartoon_mesh().vertices[:, :3].mean(axis=0)
    shown.play(frames_of(crambin, 6), 10.0, "run", frame=5)
    moved = shown.cartoon_mesh().vertices[:, :3].mean(axis=0)
    np.testing.assert_allclose(moved - centre, [5.0, 0.0, 0.0], atol=1e-3)


def test_frames_grow_and_must_fit_the_structure(crambin) -> None:
    shown = Display("1CRN", "1CRN", crambin)
    assert not shown.extend(frames_of(crambin, 1))  # nothing playing
    with pytest.raises(ValueError):
        shown.play(np.zeros((2, 5, 3), np.float32), 10.0, "run")
    shown.play(frames_of(crambin, 2), 10.0, "run")
    assert shown.extend(frames_of(crambin, 3)) and shown.n_frames == 5
    assert not shown.extend(np.zeros((0, crambin.n_atoms, 3), np.float32))


def test_an_edited_structure_stops_playing(crambin) -> None:
    old = Display("1CRN", "1CRN", crambin)
    old.play(frames_of(crambin), 10.0, "run")
    new = Display("1CRN", "1CRN", crambin.subset(np.arange(crambin.n_atoms) > 0))
    new.carry(old)
    assert not new.playing and new.played == ""


def test_the_run_played_is_saved_and_asked_for_again(crambin) -> None:
    shown = Display("1CRN", "1CRN", crambin)
    assert "played" not in shown.state()
    shown.play(frames_of(crambin, 4), 10.0, "run-1", frame=3)
    state = shown.state()
    assert state["played"] == {"run": "run-1", "frame": 3}
    again = Display("1CRN", "1CRN", crambin)
    again.set_state(state)
    assert again.wanted == ("run-1", 3) and not again.playing and again.model == 0
    for damaged in ({"run": ""}, {"frame": 2}, "run-1", {"run": "a", "frame": True}):
        again.set_state({**state, "played": damaged})
        assert again.wanted in (None, ("a", 0))
