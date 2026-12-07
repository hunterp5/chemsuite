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

"""A run's frames played over a protein in the session (MD_PLAN, D2)."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from chemsuite.core.assets import Asset, AssetStore, PutAsset
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.workspace import played
from chemsuite.macromolecule.workspace.session import WorkbenchSession

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"
NEAR = "water within 4 of resn ATP"


def session_with_atp() -> tuple[WorkbenchSession, AssetStore]:
    store = AssetStore()
    s = io.read(DATA / "1atp.cif.gz")
    store.edit("Open 1ATP", [PutAsset("1ATP", None, Asset("1ATP", "protein", "1ATP", s, {}))])
    return WorkbenchSession(store), store


def test_playing_steps_frames_and_selection_follows_the_frame() -> None:
    session, _store = session_with_atp()
    shown = session.display("1ATP")
    s = shown.structure
    near = session.evaluate(NEAR)["1ATP"]
    water = np.flatnonzero((s.res_name[s.residue_of] == "HOH") & ~near)[0]
    atp = np.flatnonzero(s.res_name[s.residue_of] == "ATP")[0]
    frames = np.repeat(s.xyz(0)[None], 2, axis=0)
    frames[1, water] = s.xyz(0)[atp] + [0.0, 0.0, 2.5]  # a water comes to the ATP
    heard = []
    session.sceneChanged.connect(lambda: heard.append(True))
    assert played.play(session, "1ATP", frames, 10.0, "run")
    assert played.playing(session, "run") == "1ATP" and played.playing(session, "x") is None
    assert not session.evaluate(NEAR)["1ATP"][water]
    played.set_frame(session, "1ATP", 1)
    assert shown.frame == 1 and session.evaluate(NEAR)["1ATP"][water] and heard
    assert played.extend(session, "1ATP", frames[:1]) and shown.n_frames == 3
    assert shown.frame == 1  # growing keeps the frame shown
    assert played.stop(session, "1ATP") and not shown.playing
    assert not session.evaluate(NEAR)["1ATP"][water]
    assert not played.play(session, "gone", frames, 10.0, "run")


def test_a_saved_run_is_wanted_again_in_a_new_session() -> None:
    session, store = session_with_atp()
    s = session.display("1ATP").structure
    played.play(session, "1ATP", np.repeat(s.xyz(0)[None], 3, axis=0), 10.0, "run", frame=2)
    saved = session.state()
    again = WorkbenchSession(store)
    again.set_state(saved)
    assert played.wanted(again) == [("1ATP", "run", 2)]
    played.unwant(again, "1ATP")
    assert played.wanted(again) == []
