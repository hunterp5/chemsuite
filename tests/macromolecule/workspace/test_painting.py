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
"""Showing a region's color and taking it away: what was there comes back, nested regions
included, and a color given since is kept."""

from __future__ import annotations

import numpy as np

from chemsuite.core.assets import AssetStore
from chemsuite.macromolecule.look import colours
from chemsuite.macromolecule.workspace import painting
from chemsuite.macromolecule.workspace.session import WorkbenchSession

from .test_session import _add

HELIX, GLU = (230, 60, 60), (255, 0, 255)


def _session() -> tuple[WorkbenchSession, np.ndarray, np.ndarray]:
    store = AssetStore()
    _add(store)
    session = WorkbenchSession(store)
    s = session.display("1ATP").structure
    chain_e = s.chain_name[s.chain_of] == "E"
    helix = np.flatnonzero(chain_e & (s.res_seq >= 85) & (s.res_seq <= 97))
    glu = np.flatnonzero(chain_e & (s.res_seq == 91))
    return session, helix, glu


def test_showing_and_hiding_gives_back_what_was_there() -> None:
    session, helix, _ = _session()
    shown = session.display("1ATP")
    before = shown.colours.copy()
    heard = []
    session.lookChanged.connect(lambda *a: heard.append(a))
    session.sceneChanged.connect(lambda *a: heard.append(a))  # before a scene is built
    covered: dict[int, int] = {}
    assert painting.show(session, "1ATP", helix, HELIX, covered) > 0
    assert painting.showing(shown, helix, HELIX)
    assert len(heard) == 1  # one change for the whole region
    painting.hide(session, "1ATP", helix, HELIX, covered)
    assert not painting.showing(shown, helix, HELIX)
    assert np.allclose(shown.colours, before, atol=1 / 255)
    assert covered == {}


def test_a_region_inside_another_gives_back_the_outer_color() -> None:
    session, helix, glu = _session()
    shown = session.display("1ATP")
    outer: dict[int, int] = {}
    inner: dict[int, int] = {}
    painting.show(session, "1ATP", helix, HELIX, outer)
    painting.show(session, "1ATP", glu, GLU, inner)
    assert not painting.showing(shown, helix, HELIX)  # the Glu wears its own color
    painting.hide(session, "1ATP", glu, GLU, inner, others=[outer])
    assert painting.showing(shown, helix, HELIX)


def test_hiding_the_outer_region_first_leaves_the_inner_one_right() -> None:
    session, helix, glu = _session()
    shown = session.display("1ATP")
    before = shown.colours.copy()
    outer: dict[int, int] = {}
    inner: dict[int, int] = {}
    painting.show(session, "1ATP", helix, HELIX, outer)
    painting.show(session, "1ATP", glu, GLU, inner)
    painting.hide(session, "1ATP", helix, HELIX, outer, others=[inner])
    assert painting.showing(shown, glu, GLU)
    painting.hide(session, "1ATP", glu, GLU, inner, others=[outer])
    assert np.allclose(shown.colours, before, atol=1 / 255)


def test_a_color_given_since_is_kept() -> None:
    session, helix, _ = _session()
    shown = session.display("1ATP")
    covered: dict[int, int] = {}
    painting.show(session, "1ATP", helix, HELIX, covered)
    mine = helix[:3]
    session.paint("1ATP", mine, np.tile([0.0, 1.0, 0.0], (3, 1)))
    painting.hide(session, "1ATP", helix, HELIX, covered)
    assert np.allclose(shown.colours[mine, :3], [0.0, 1.0, 0.0])


def test_a_scheme_over_a_region_turns_it_off_and_nothing_remembered_gives_the_scheme() -> None:
    session, helix, _ = _session()
    shown = session.display("1ATP")
    covered: dict[int, int] = {}
    painting.show(session, "1ATP", helix, HELIX, covered)
    session.colour_by(colours.ELEMENT, everything=True)
    assert not painting.showing(shown, helix, HELIX)
    painting.show(session, "1ATP", helix, HELIX, {})
    painting.hide(session, "1ATP", helix, HELIX, {})  # as after reopening an old document
    scheme = colours.colour(shown.structure, shown.scheme)
    assert np.allclose(shown.colours[helix, :3], scheme[helix, :3], atol=1 / 255)


def test_paint_is_saved_as_custom_colors() -> None:
    session, helix, _ = _session()
    painting.show(session, "1ATP", helix, HELIX, {})
    saved = session.display("1ATP").state()
    assert "custom_colours" in saved and saved["custom_colours"]
