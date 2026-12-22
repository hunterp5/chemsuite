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
"""A region's color goes on the ribbon alone and comes off again, a color given since wins, it is
saved, and an older document's carbon paint moves to the ribbon."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.core.assets import AssetStore
from chemsuite.macromolecule.look import colours
from chemsuite.macromolecule.look.display import Display
from chemsuite.macromolecule.structure import edit
from chemsuite.macromolecule.workspace import painting
from chemsuite.macromolecule.workspace.regions import ident
from chemsuite.macromolecule.workspace.session import WorkbenchSession
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

from .test_regions import pka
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


def test_a_region_colors_the_ribbon_and_no_atom() -> None:
    session, helix, _ = _session()
    shown = session.display("1ATP")
    atoms, ribbon = shown.colours.copy(), shown.residue_look()[0]
    heard = []
    session.lookChanged.connect(lambda *a: heard.append(a))
    session.sceneChanged.connect(lambda *a: heard.append(a))  # before a scene is built
    painting.show(session, "1ATP", helix, HELIX)
    assert painting.showing(shown, helix, HELIX)
    assert len(heard) == 1  # one change for the whole region
    assert np.array_equal(shown.colours, atoms)
    now = shown.residue_look()[0]
    assert np.allclose(now[helix, :3], np.array(HELIX) / 255)
    others = np.setdiff1d(np.arange(len(now)), helix)
    assert np.array_equal(now[others], ribbon[others])
    painting.hide(session, "1ATP", helix, HELIX)
    assert not painting.showing(shown, helix, HELIX)
    assert np.array_equal(shown.residue_look()[0], ribbon)


def test_hiding_leaves_the_color_under_it_and_other_regions_alone() -> None:
    session, helix, glu = _session()
    shown = session.display("1ATP")
    painting.show(session, "1ATP", helix, HELIX)
    painting.show(session, "1ATP", glu, GLU)
    painting.hide(session, "1ATP", helix, HELIX)
    assert painting.showing(shown, glu, GLU)  # not the outer one's to take away
    painting.show(session, "1ATP", np.setdiff1d(helix, glu), HELIX)
    painting.hide(session, "1ATP", glu, GLU, under=HELIX)
    assert painting.showing(shown, helix, HELIX)


@pytest.mark.parametrize("how", ["scheme", "scheme on atoms", "picked", "painted"])
def test_a_color_given_since_shows_on_the_ribbon(how: str) -> None:
    session, helix, _ = _session()
    shown = session.display("1ATP")
    painting.show(session, "1ATP", helix, HELIX)
    atoms = painting.region_atoms(shown, helix[:3])
    mask = np.isin(np.arange(shown.structure.n_atoms), atoms)
    if how == "scheme":
        session.colour_by(colours.ELEMENT, everything=True)
    elif how == "scheme on atoms":
        shown.colour_by(colours.ELEMENT, mask)
    elif how == "picked":
        shown.colour(mask, (0.0, 1.0, 0.0))
    else:
        session.paint("1ATP", atoms, np.tile([0.0, 1.0, 0.0], (len(atoms), 1)))
    assert not painting.showing(shown, helix, HELIX)
    assert (shown.ribbon[helix[:3]] == -1).all()
    if how in ("picked", "painted"):
        assert np.allclose(shown.residue_look()[0][helix[:3], :3], [0.0, 1.0, 0.0])
        assert painting.showing(shown, helix[3:], HELIX)


def test_coloring_a_side_chain_leaves_the_ribbon() -> None:
    session, _, glu = _session()
    shown = session.display("1ATP")
    painting.show(session, "1ATP", glu, GLU)
    s = shown.structure
    shown.colour(np.isin(s.residue_of, glu) & (s.name == "CD"), (0.0, 1.0, 0.0))
    assert painting.showing(shown, glu, GLU)


def test_the_ribbon_is_saved_and_kept_through_an_edit() -> None:
    session, helix, _ = _session()
    painting.show(session, "1ATP", helix, HELIX)
    shown = session.display("1ATP")
    again = Display("1ATP", "1ATP", shown.structure)
    again.set_state(shown.state())
    assert np.array_equal(again.ribbon, shown.ribbon)
    s = shown.structure
    first = s.residue_of == 0  # shifts every residue after it
    session.edit("Delete", {"1ATP": edit.delete(s, first)})
    now = session.display("1ATP")
    assert now.structure is not s
    assert painting.showing(now, helix - 1, HELIX)


def test_an_older_documents_paint_moves_to_the_ribbon() -> None:
    """Its regions colored the carbons: nested ones remembered the outer one's color."""
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    session = workspace.session()
    shown = session.display("1ATP")
    before = shown.colours.copy()
    s = shown.structure
    _, (record,) = pka()
    workspace.family_regions.put("1ATP", [record])
    regions = {r.key: r for r in record.domains[0].regions}
    mine = {}
    for key in ("ac_helix", "ac_glu"):  # as the old code painted them
        region = regions[key]
        residues = s.residue_of[s.indices(np.array(region.uids))]
        atoms = painting.region_atoms(shown, residues)
        atoms = atoms[s.element[atoms] == 6]
        rgb = np.round(shown.colours[atoms, :3] * 255).astype(int)
        workspace.family_regions.painted[ident("1ATP", "E", 0, key)] = {
            int(u): int(r << 16 | g << 8 | b)
            for u, (r, g, b) in zip(s.uid[atoms], rgb, strict=True)
        }
        shown.colours[atoms, :3] = np.array(region.rgb) / 255
        mine[key] = residues
    saved = workspace.capture()
    del saved["session"]["proteins"]["1ATP"]["ribbon"]

    again = MacromoleculeWorkspace(store, saved, deferred=False)
    now = again.session().display("1ATP")
    assert again.revision == 0
    assert np.allclose(now.colours, before, atol=1 / 255)
    glu, helix = mine["ac_glu"], np.setdiff1d(mine["ac_helix"], mine["ac_glu"])
    assert painting.showing(now, glu, regions["ac_glu"].rgb)
    assert painting.showing(now, helix, regions["ac_helix"].rgb)
    assert "painted" not in again.capture()["family_regions"][0]
