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
"""Structure ▸ Annotate on 1ATP: the search, the rows under the chain, every
region colored at once on the ribbon only, selecting, and a result dropped when its protein changed
while it was searched (FAMILY_PLAN, F2)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from chemsuite.apps.viewer.commands import structures
from chemsuite.apps.viewer.commands.regions import regions
from chemsuite.apps.viewer.commands.window import macromolecule_workspace
from chemsuite.apps.viewer.structure import edit, sequence
from chemsuite.apps.viewer.ui.regions import ALL, NONE, RESIDUES, SHOWS, Annotations, place_of
from chemsuite.apps.viewer.workspace import painting, residue_groups
from tests.both_apps import viewer_context
from tests.gui import gui

pytestmark = gui

DATA = Path(__file__).resolve().parents[4] / "data" / "protein"
DFG_RGB = np.array([255, 110, 0]) / 255
LOOP_RGB = np.array([250, 220, 60]) / 255


@pytest.fixture
def kinase(window, qtbot, monkeypatch):
    """PKA (1ATP) opened in the viewer."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = structures.open_protein(viewer_context(window), [str(DATA / "1atp.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


def _searched(window, qtbot) -> Annotations:
    ctx = viewer_context(window)
    job = regions.family_regions(ctx)
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    return ctx.find_panel("protein").tree.annotations


def _regions(rows: Annotations) -> list:
    (domain,) = rows.rows()
    return [domain.child(k) for k in range(domain.childCount())]


def _item(rows: Annotations, key: str):
    return next(i for i in _regions(rows) if place_of(i).region.key == key)


def _residues(shown, first: int, last: int) -> np.ndarray:
    s = shown.structure
    chain_e = s.chain_name[s.chain_of] == "E"
    return np.flatnonzero(chain_e & (s.res_seq >= first) & (s.res_seq <= last))


def test_annotate_is_in_the_viewers_structure_menu_and_opens_no_rows(kinase, qtbot) -> None:
    viewer = viewer_context(kinase).find_panel("protein")
    rows = viewer.tree.annotations
    assert rows.rows() == []  # nothing found yet
    viewer.structures.fold(True)
    viewer.tree.entry("1ATP").setExpanded(False)
    menu = next(a.menu() for a in viewer.menu_bar.actions() if a.text() == "Structure")
    menu.aboutToShow.emit()
    texts = [a.text() for a in menu.actions()]
    assert texts.index("Annotate") == texts.index("Superpose Proteins…") + 1
    next(a for a in menu.actions() if a.text() == "Annotate").trigger()
    qtbot.waitUntil(lambda: not viewer.structures.is_folded(), timeout=60_000)
    (domain,) = rows.rows()
    row = domain
    while row is not None:  # the domain, its chain and the protein
        assert not row.isExpanded()
        row = row.parent()
    assert domain.parent().text(0).startswith("Chain E")
    assert domain.text(0).endswith("· DFGin · BLAminus · αC-in")  # PKA's, as the atoms stand
    assert "the active conformation" in domain.toolTip(0)
    assert domain.data(0, RESIDUES) == "F43–F297"
    assert viewer.status.text() == "1 protein kinase domain found"


def test_a_search_colors_every_region_on_the_ribbon_alone(kinase, qtbot) -> None:
    session = macromolecule_workspace(viewer_context(kinase)).session()
    shown = session.display("1ATP")
    atoms, ribbon = shown.colors.copy(), shown.residue_look()[0]
    rows = _searched(kinase, qtbot)
    assert all(i.data(0, SHOWS) == ALL for i in [*rows.rows(), *_regions(rows)])
    assert np.array_equal(shown.colors, atoms)  # no side chain is colored
    now = shown.residue_look()[0]
    assert np.allclose(now[_residues(shown, 184, 186), :3], DFG_RGB)
    assert np.allclose(now[_residues(shown, 187, 205), :3], LOOP_RGB)  # DFG and loop both on
    rows.press(rows.rows()[0])
    assert np.array_equal(shown.residue_look()[0], ribbon)
    # a second search takes the first one's colors off before it colors its own
    _searched(kinase, qtbot)
    rows.press(rows.rows()[0])
    assert np.array_equal(shown.residue_look()[0], ribbon)


def test_nested_regions_stay_ticked_whichever_is_ticked_last(kinase, qtbot) -> None:
    rows = _searched(kinase, qtbot)
    session = macromolecule_workspace(viewer_context(kinase)).session()
    shown = session.display("1ATP")
    loop, ape = _item(rows, "activation_loop"), _item(rows, "ape")
    region = place_of(ape).region
    residues = _residues(shown, 206, 208)
    rows.press(ape)
    assert painting.showing(
        shown, _residues(shown, 187, 208), tuple(round(c * 255) for c in LOOP_RGB)
    )
    rows.press(ape)
    rows.press(loop)
    assert painting.showing(shown, residues, region.rgb) and ape.data(0, SHOWS) == ALL
    rows.press(loop)  # the outer one goes around the APE, not over it
    assert painting.showing(shown, residues, region.rgb)
    assert loop.data(0, SHOWS) == ape.data(0, SHOWS) == ALL


def test_a_region_is_selected_and_given_back(kinase, qtbot) -> None:
    rows = _searched(kinase, qtbot)
    session = macromolecule_workspace(viewer_context(kinase)).session()
    shown = session.display("1ATP")
    assert _item(rows, "gly_loop").data(0, RESIDUES) == "G50–G55"
    assert _item(rows, "activation_loop").data(0, RESIDUES) == "F187–E208"
    dfg = _item(rows, "dfg")
    rows.tree.itemClicked.emit(dfg, 0)
    atoms = painting.region_atoms(shown, _residues(shown, 184, 186))
    assert set(np.flatnonzero(shown.selected)) == set(atoms)
    rows.press(dfg)
    assert dfg.data(0, SHOWS) == NONE
    loop = _item(rows, "activation_loop")
    assert loop.data(0, SHOWS) == ALL  # the loop is no longer under the DFG
    assert (shown.ribbon[_residues(shown, 184, 186)] == -1).all()


def test_the_colors_and_the_regions_are_saved_with_the_document(kinase, qtbot) -> None:
    _searched(kinase, qtbot)
    workspace = macromolecule_workspace(viewer_context(kinase))
    saved = workspace.capture()
    (record,) = saved["family_regions"]
    assert record["chain"] == "E" and "painted" not in record
    assert max(saved["session"]["proteins"]["1ATP"]["ribbon"]) > 0


def test_a_result_for_a_protein_changed_meanwhile_is_not_kept(kinase, qtbot) -> None:
    ctx = viewer_context(kinase)
    session = macromolecule_workspace(ctx).session()
    shown = session.display("1ATP")
    given = {"1ATP": shown.structure}
    from chemsuite.apps.viewer.families import data, search
    from chemsuite.apps.viewer.workspace.regions import records_from

    found = {"1ATP": records_from(shown.structure, "1ATP", search.search(shown.structure),
                                  {"kinase": data.load("kinase")})}  # fmt: skip
    waters = shown.structure.res_name[shown.structure.residue_of] == "HOH"
    session.edit("Delete waters", {"1ATP": edit.delete(shown.structure, waters)})
    assert regions.keep(ctx, given, found) == "No protein family found"
    assert not macromolecule_workspace(ctx).family_regions


def test_runs_name_consecutive_residues_once(kinase) -> None:
    shown = macromolecule_workspace(viewer_context(kinase)).session().display("1ATP")
    s = shown.structure
    chain_e = s.chain_name[s.chain_of] == "E"
    residues = np.flatnonzero(chain_e & np.isin(s.res_seq, [50, 51, 52, 72]))
    assert sequence.runs(s, residues) == "G50–G52, K72"


def test_a_residue_group_stays_over_what_a_new_search_colors(kinase, qtbot) -> None:
    rows = _searched(kinase, qtbot)
    session = macromolecule_workspace(viewer_context(kinase)).session()
    shown = session.display("1ATP")
    before = shown.ribbon.copy()
    (made,) = residue_groups.make(session, "Mine", {"1ATP": _residues(shown, 183, 190)})
    residue_groups.show(session, made.key)
    _searched(kinase, qtbot)
    kept = session.residue_groups.get(made.key)
    assert residue_groups.showing(session, kept) == residue_groups.ALL
    assert rows.rows()  # the regions were searched again, the group was not lost
    residue_groups.hide(session, made.key)
    assert np.array_equal(shown.ribbon, before)


@pytest.fixture
def receptor(window, qtbot, monkeypatch):
    """The β2-adrenergic receptor (2RH1) opened in the viewer."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = structures.open_protein(viewer_context(window), [str(DATA / "2rh1.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


def test_regions_that_cross_others_show_and_give_the_ribbon_back(receptor, qtbot) -> None:
    session = macromolecule_workspace(viewer_context(receptor)).session()
    shown = session.display("2RH1")
    before = shown.ribbon.copy()
    rows = _searched(receptor, qtbot)
    assert viewer_context(receptor).find_panel("protein").status.text() == (
        "1 GPCR class A domain found")  # fmt: skip
    # the PIF triad lies over three helices, and inside none of them
    assert all(i.data(0, SHOWS) == ALL for i in [*rows.rows(), *_regions(rows)])
    pif = place_of(_item(rows, "pif")).region
    helices = [place_of(_item(rows, key)).region.rgb for key in ("tm3", "tm5", "tm6")]
    over = [painting.residues_of(shown.structure, pif)[k] for k in range(3)]
    rows.press(_item(rows, "pif"))
    for residue, rgb in zip(over, helices, strict=True):  # each back to its own helix
        assert painting.showing(shown, np.array([residue]), rgb)
    rows.press(_item(rows, "tm3"))
    rows.press(_item(rows, "pif"))
    rows.press(_item(rows, "pif"))
    assert shown.ribbon[over[0]] == -1 and shown.ribbon[over[1]] != -1
    rows.press(rows.rows()[0])  # all on, then all off
    rows.press(rows.rows()[0])
    assert np.array_equal(shown.ribbon, before)


def test_a_receptors_row_names_its_reference_and_numbering(receptor, qtbot) -> None:
    rows = _searched(receptor, qtbot)
    head = rows.rows()[0]
    assert head.text(0).startswith("GPCR class A")
    assert "identical to human β2AR; the regions follow Ballesteros–Weinstein" in head.toolTip(0)
    assert _item(rows, "dry").data(0, RESIDUES).endswith("3.49–3.51")


@pytest.mark.parametrize(
    ("file", "title", "numbering", "key", "label"),
    [
        ("5nx2.cif.gz", "GPCR class B1 (secretin)", "class B (Wootten)", "hety", "3.50"),
        ("4oo9.cif.gz", "GPCR class C", "class C (Pin)", "allosteric", "6.50"),
        ("6bd4.cif.gz", "GPCR class F", "class F (Wang)", "switch", "7.55"),
        ("3lmk_a.cif.gz", "GPCR class C Venus flytrap", "mGlu5", "pocket", None),
        ("6oim.cif.gz", "Ras-like small GTPase", "KRAS", "switch2_pocket", None),
    ],
)
def test_receptors_of_other_classes_are_listed_in_their_own_numbering(
    window, qtbot, monkeypatch, file, title, numbering, key, label
) -> None:
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = structures.open_protein(viewer_context(window), [str(DATA / file)])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    rows = _searched(window, qtbot)
    head = rows.rows()[0]
    assert head.text(0).startswith(title)
    assert f"follow {numbering} numbering" in head.toolTip(0)
    region = place_of(_item(rows, key)).region
    assert label in region.labels if label else region.labels == ()
    status = viewer_context(window).find_panel("protein").status
    assert status.text() == f"1 {title} domain found"
