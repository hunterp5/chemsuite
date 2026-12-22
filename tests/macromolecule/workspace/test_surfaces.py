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
"""The surfaces a session keeps: what they cover, how they are saved, and how they follow."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from chemsuite.core.table import Asset, PutAsset, Table
from chemsuite.macromolecule.look import colours, skin, surface
from chemsuite.macromolecule.look.display import runs
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.select import select
from chemsuite.macromolecule.workspace import superpose, surfaces
from chemsuite.macromolecule.workspace.session import WorkbenchSession
from chemsuite.macromolecule.workspace.surfaces import SurfaceRecord

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"


@pytest.fixture(scope="module")
def kinase():
    return io.read(DATA / "1atp.cif.gz")


@pytest.fixture
def table(kinase) -> Table:
    t = Table()
    t.edit("Open", [PutAsset("1ATP", None, Asset("1ATP", "protein", "1ATP", kinase, {}))])
    return t


@pytest.fixture
def session(table) -> WorkbenchSession:
    return WorkbenchSession(table, deferred=False)


def _atp(session) -> int:
    return int(np.flatnonzero(session.display("1ATP").structure.res_name == "ATP")[0])


# -- what they cover ------------------------------------------------------------------------------
def test_each_kind_covers_its_atoms_without_hydrogens(session, kinase) -> None:
    shown = session.display("1ATP")
    heavy = (kinase.element != 1) & shown.active
    whole = surfaces.of_protein(session, "1ATP")
    assert np.array_equal(whole.mask(shown), select(kinase, "polymer") & heavy)
    chains = surfaces.chains(shown)
    chain = surfaces.of_chain(session, "1ATP", chains[1])
    assert chain.name == "Chain I"
    assert np.array_equal(chain.mask(shown), select(kinase, "chain I and polymer") & heavy)
    session.select_text("resi 50-60")
    (chosen,) = surfaces.of_selection(session)
    assert np.array_equal(chosen.mask(shown), shown.selected & heavy)
    pocket = surfaces.of_pocket(session, surfaces.site_of(session, "1ATP", _atp(session)))
    assert pocket.name == "ATP Pocket" and np.array_equal(pocket.mask(shown), whole.mask(shown))
    assert 20 < pocket.covers(shown).sum() < 300
    assert [r.key for r in session.surfaces] == ["s1", "s2", "s3", "s4"]


def test_names_are_told_apart_and_new_ones_look_as_the_last(session) -> None:
    first = surfaces.of_protein(session, "1ATP")
    assert (first.name, first.scheme) == ("Protein", colours.HYDROPHOBICITY)
    session.surfaces.change(first.key, scheme=colours.CHAIN, transparency=0.8, visible=False)
    second = surfaces.of_protein(session, "1ATP")
    assert (second.name, second.scheme, second.transparency) == ("Protein 2", colours.CHAIN, 0.8)
    assert second.visible
    copy = session.surfaces.duplicate(first.key)
    assert copy.name == "Protein 3" and not copy.visible


def test_the_show_menu_shows_one_that_is_there_already(session) -> None:
    session.select_text("chain I")
    session.show_surface(True)
    session.show_surface(True)
    (kept,) = session.surfaces
    session.show_surface(False)
    assert not session.surfaces.get(kept.key).visible
    session.show_surface(True)
    assert session.surfaces.get(kept.key).visible and len(list(session.surfaces)) == 1
    session.select_text("chain E and resi 20")
    session.show_surface(False)  # not over the selection: left as it is
    assert session.surfaces.get(kept.key).visible


# -- pockets --------------------------------------------------------------------------------------
def test_focusing_adds_no_surface_and_a_pockets_stays_where_it_was_made(session) -> None:
    session.focus("1ATP", _atp(session))
    assert not list(session.surfaces)
    pocket = surfaces.of_pocket(session, surfaces.site_of(session, "1ATP", _atp(session)))
    assert pocket.source == surfaces.POCKET and pocket.scheme == colours.HYDROPHOBICITY
    session.clear_focus()
    assert session.surfaces.get(pocket.key).visible


def test_near_the_selection_is_a_piece_of_each_proteins_surface(session) -> None:
    assert surfaces.near_selection(session) == []
    session.select_text("chain I and resi 10")
    (piece,) = surfaces.near_selection(session)
    shown = session.display("1ATP")
    covered = piece.covers(shown)
    assert piece.name == "Near Selection" and 10 < covered.sum() < piece.mask(shown).sum() / 5
    assert np.unique(shown.structure.atom_chain[covered]).tolist() == [0, 1]  # both chains'


# -- saving ---------------------------------------------------------------------------------------
def test_surfaces_are_saved_with_the_session(session, table) -> None:
    session.select_text("chain I")
    session.show_surface(True)
    surfaces.of_pocket(session, surfaces.site_of(session, "1ATP", _atp(session)))
    session.surfaces.change("s1", scheme=skin.FLAT, rgb=(0.2, 0.4, 0.6), style=skin.DOTS)
    session.surfaces.change("s1", options=surface.SurfaceOptions(kind=surface.SAS, probe=1.6))
    session.surfaces.change("s2", reach=8.0, visible=False)
    again = WorkbenchSession(table, deferred=False)
    again.set_state(session.state())
    assert list(again.surfaces) == list(session.surfaces)


def test_damaged_surfaces_are_left_out_and_damaged_looks_are_defaults() -> None:
    kept = surfaces.Surfaces()
    good = {"key": "s1", "protein": "P", "source": "protein"}
    kept.load([
        good, "x", {**good, "key": ""}, {**good, "key": "a", "source": "moon"},
        {**good, "key": "b", "source": "chain"}, {**good, "key": "c", "atoms": [1, -5]},
        {**good, "key": "d", "atoms": [1, 10**12]}, {**good, "key": "e", "near": [[1, 2]]},
        {**good, "key": "f", "scheme": "nope", "rgb": [2, 0, 0], "style": 3, "transparency": 1.5,
         "reach": -1, "options": {"kind": "ses", "probe": "big"}},
    ])  # fmt: skip
    assert [r.key for r in kept] == ["s1", "f"]
    odd = kept.get("f")
    assert odd.scheme == colours.HYDROPHOBICITY and odd.rgb == skin.FLAT_RGB
    assert (odd.style, odd.transparency, odd.reach) == (skin.SOLID, 0.4, 5.0)


def test_undoing_a_removal_brings_the_surfaces_back(session, table) -> None:
    surfaces.of_protein(session, "1ATP")
    asset = table.assets["1ATP"]
    table.edit("Remove", [PutAsset("1ATP", asset, None)])
    assert session.state()["surfaces"] == []  # not saved for a protein that is gone
    table.undo()
    assert [r["key"] for r in session.state()["surfaces"]] == ["s1"]


def test_a_session_opened_beside_adds_its_surfaces(session) -> None:
    surfaces.of_protein(session, "1ATP")
    state = session.state()
    beside = {"proteins": {"1ATP-2": {}},
              "surfaces": [{**state["surfaces"][0], "protein": "1ATP-2"}]}  # fmt: skip
    session.merge_state(beside)
    assert [(r.key, r.protein) for r in session.surfaces] == [("s1", "1ATP"), ("s2", "1ATP-2")]
    session.merge_state(beside)  # opened again after an undo: what that left gives way
    assert [r.protein for r in session.surfaces] == ["1ATP", "1ATP-2"]


def test_a_copy_made_again_after_an_undo_has_one_set(session) -> None:
    surfaces.of_protein(session, "1ATP")
    session.copy_look("1ATP", "1ATP-copy")
    session.copy_look("1ATP", "1ATP-copy")
    assert [r.protein for r in session.surfaces] == ["1ATP", "1ATP-copy"]


def test_a_session_files_surfaces_follow_a_renamed_structure() -> None:
    from chemsuite.macromolecule.workspace.file import remap

    record = SurfaceRecord("s1", "1ATP", "Protein", surfaces.PROTEIN).to_json()
    out = remap({"session": {"surfaces": [record]}}, {"1ATP": "1ATP-2"})
    assert out["session"]["surfaces"][0]["protein"] == "1ATP-2"


# -- documents from before ------------------------------------------------------------------------
def test_an_older_documents_surface_and_pocket_skin_become_surfaces(session, table, kinase) -> None:
    session.focus("1ATP", _atp(session))
    state = session.state()
    del state["surfaces"]
    mask = select(kinase, "chain I and polymer") & (kinase.element != 1)
    look = state["proteins"]["1ATP"]
    look.update(surface=runs(mask.astype(np.uint8)), surface_scheme="chain", transparency=0.2,
                surface_style="mesh", pocket_style="dots", pocket_transparency=0.6)  # fmt: skip
    state["pocket_surface"] = True
    again = WorkbenchSession(table, deferred=False)
    told = []
    again.surfaces.changed.connect(told.append)
    again.set_state(state)
    assert not told and again.revision == 0  # opening a document does not change it
    old, pocket = again.surfaces
    shown = again.display("1ATP")
    assert np.array_equal(old.mask(shown), mask & shown.active)
    assert (old.scheme, old.transparency, old.style) == ("chain", 0.2, "mesh")
    assert old.options == surface.BLOB_OPTIONS  # none saved: from before they had kinds
    assert (pocket.name, pocket.style, pocket.transparency) == ("ATP Pocket", "dots", 0.6)
    assert not pocket.near and 20 < pocket.mask(shown).sum() < 400
    # saved again in the new form only, and read back the same
    assert "surface" not in again.state()["proteins"]["1ATP"]
    third = WorkbenchSession(table, deferred=False)
    third.set_state(again.state())
    assert list(third.surfaces) == list(again.surfaces)


def test_an_older_surface_of_every_chain_is_the_proteins(session, table, kinase) -> None:
    state = session.state()
    mask = select(kinase, "polymer") & (kinase.element != 1)
    state["proteins"]["1ATP"]["surface"] = runs(mask.astype(np.uint8))
    again = WorkbenchSession(table, deferred=False)
    again.set_state(state)
    (whole,) = again.surfaces
    assert (whole.source, whole.name, whole.atoms) == (surfaces.PROTEIN, "Protein", ())


# -- following their proteins ---------------------------------------------------------------------
def test_moving_a_pocket_and_back(session) -> None:
    pocket = surfaces.of_pocket(session, surfaces.site_of(session, "1ATP", _atp(session)))
    turn = np.eye(4)
    turn[:3, :3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    turn[:3, 3] = [5, 6, 7]

    class Workspace:
        def session(self):
            return session

    op = superpose.MoveSurfaces(Workspace(), "1ATP", turn)
    op.apply(None)
    x, y, z = pocket.near[0]
    assert session.surfaces.get(pocket.key).near[0] == pytest.approx((5 - y, 6 + x, 7 + z))
    later = session.surfaces.duplicate(pocket.key)  # made after the move
    op.inverse().apply(None)
    for key in (pocket.key, later.key):  # undone: both are back on the pocket
        assert np.allclose(session.surfaces.get(key).near, pocket.near, atol=2e-3)


def test_an_edit_keeps_a_surface_on_its_atoms(session, table, kinase) -> None:
    session.select_text("chain I and polymer")
    (kept,) = surfaces.of_selection(session)
    first = int(kinase.residue_of[np.flatnonzero(select(kinase, "chain E"))[0]])
    asset = table.assets["1ATP"]
    fewer = Asset("1ATP", "protein", "1ATP", kinase.subset(kinase.residue_of != first), {})
    before = kept.mask(session.display("1ATP")).sum()
    table.edit("Delete", [PutAsset("1ATP", asset, fewer)])
    assert session.surfaces.get(kept.key).mask(session.display("1ATP")).sum() == before


def test_uids_are_saved_as_runs() -> None:
    record = SurfaceRecord("s1", "P", "x", atoms=(3, 4, 5, 9, 12, 13))
    assert record.to_json()["atoms"] == [3, 3, 9, 1, 12, 2]
    assert SurfaceRecord.from_json(record.to_json()) == record


def test_chosen_colors_are_saved_and_damaged_ones_left_out() -> None:
    record = SurfaceRecord("s1", "P", "x", surfaces.PROTEIN)
    assert "palette" not in record.to_json()
    red, blue = (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    record = replace(record, palette=record.recolored(colours.CHAIN, "A", red))
    record = replace(record, palette=record.recolored(colours.HYDROPHOBICITY, "low", red))
    record = replace(record, palette=record.recolored(colours.HYDROPHOBICITY, "low", blue))
    assert record.own_colors() == {"low": blue} and len(record.palette) == 2
    saved = json.loads(json.dumps(record.to_json()))
    assert SurfaceRecord.from_json(saved) == record
    saved["palette"] += ["x", ["nope", "A", [1, 0, 0]], [[], "A", [1, 0, 0]],
                         ["chain", 3, [1, 0, 0]],
                         ["chain", "B", [2, 0, 0]], ["chain", "B"]]  # fmt: skip
    assert SurfaceRecord.from_json(saved) == record
    assert SurfaceRecord.from_json({**saved, "palette": 3}).palette == ()
