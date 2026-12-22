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
"""Structure ▸ Annotate on 1ATP: the search, the section under the proteins list, every
region colored at once on the ribbon only, selecting, and a result dropped when its protein changed
while it was searched (FAMILY_PLAN, F2)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from PySide6.QtCore import Qt

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.structure import edit
from chemsuite.macromolecule.ui.regions import RegionsSection
from chemsuite.macromolecule.workspace import painting
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.regions import regions
from tests.gui import gui

pytestmark = gui

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"
DFG_RGB = np.array([255, 110, 0]) / 255
LOOP_RGB = np.array([250, 220, 60]) / 255


@pytest.fixture
def kinase(window, qtbot, monkeypatch):
    """PKA (1ATP) opened in the viewer."""
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = tool.open_protein(ToolContext(window), [str(DATA / "1atp.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


def _searched(window, qtbot) -> RegionsSection:
    ctx = ToolContext(window)
    job = regions.family_regions(ctx)
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    section = regions.section_of(ctx)
    assert section is not None
    return section


def _item(section: RegionsSection, key: str):
    return next(i for i in section.region_items()
                if i.data(0, Qt.ItemDataRole.UserRole).region.key == key)  # fmt: skip


def _residues(shown, first: int, last: int) -> np.ndarray:
    s = shown.structure
    chain_e = s.chain_name[s.chain_of] == "E"
    return np.flatnonzero(chain_e & (s.res_seq >= first) & (s.res_seq <= last))


def test_annotate_is_in_the_viewers_structure_menu_and_fills_the_section(kinase, qtbot) -> None:
    ctx = ToolContext(kinase)
    viewer = ctx.find_panel("protein")
    section = regions.section_of(ctx)
    assert section is not None and section.isHidden()  # nothing found yet: no section
    assert section.parent() is viewer.left  # at the foot of the proteins list
    menu = next(a.menu() for a in viewer.menu_bar.actions() if a.text() == "Structure")
    menu.aboutToShow.emit()
    texts = [a.text() for a in menu.actions()]
    assert texts.index("Annotate") == texts.index("Superpose Proteins…") + 1
    next(a for a in menu.actions() if a.text() == "Annotate").trigger()
    qtbot.waitUntil(lambda: section.title() == "Annotate · 1", timeout=60_000)
    assert not section.isHidden()
    domain = section.tree.topLevelItem(0).child(0)
    assert domain.text(0).endswith("· DFGin · BLAminus · αC-in")  # PKA's, as the atoms stand
    assert "the active conformation" in domain.toolTip(0)
    assert viewer.status.text() == "1 protein kinase domain found"


def test_a_search_colors_every_region_on_the_ribbon_alone(kinase, qtbot) -> None:
    session = tool.macromolecule_workspace(ToolContext(kinase)).session()
    shown = session.display("1ATP")
    atoms, ribbon = shown.colours.copy(), shown.residue_look()[0]
    section = _searched(kinase, qtbot)
    assert all(i.checkState(0) == Qt.CheckState.Checked for i in section.region_items())
    assert np.array_equal(shown.colours, atoms)  # no side chain is colored
    now = shown.residue_look()[0]
    assert np.allclose(now[_residues(shown, 184, 186), :3], DFG_RGB)
    assert np.allclose(now[_residues(shown, 187, 205), :3], LOOP_RGB)  # DFG and loop both on
    section.hide_all.click()
    assert np.array_equal(shown.residue_look()[0], ribbon)
    # a second search takes the first one's colors off before it colors its own
    _searched(kinase, qtbot)
    section.hide_all.click()
    assert np.array_equal(shown.residue_look()[0], ribbon)


def test_nested_regions_stay_ticked_whichever_is_ticked_last(kinase, qtbot) -> None:
    section = _searched(kinase, qtbot)
    session = tool.macromolecule_workspace(ToolContext(kinase)).session()
    shown = session.display("1ATP")
    loop, ape = _item(section, "activation_loop"), _item(section, "ape")
    region = ape.data(0, Qt.ItemDataRole.UserRole).region
    residues = _residues(shown, 206, 208)
    checked, unchecked = Qt.CheckState.Checked, Qt.CheckState.Unchecked
    ape.setCheckState(0, unchecked)
    assert painting.showing(
        shown, _residues(shown, 187, 208), tuple(round(c * 255) for c in LOOP_RGB)
    )
    ape.setCheckState(0, checked)
    loop.setCheckState(0, unchecked)
    assert painting.showing(shown, residues, region.rgb) and ape.checkState(0) == checked
    loop.setCheckState(0, checked)  # the outer one goes around the APE, not over it
    assert painting.showing(shown, residues, region.rgb)
    assert loop.checkState(0) == ape.checkState(0) == checked


def test_a_region_is_selected_and_given_back(kinase, qtbot) -> None:
    section = _searched(kinase, qtbot)
    session = tool.macromolecule_workspace(ToolContext(kinase)).session()
    shown = session.display("1ATP")
    assert _item(section, "gly_loop").text(1) == "G50–G55"
    assert _item(section, "activation_loop").text(1) == "F187–E208"
    dfg = _item(section, "dfg")
    section.tree.itemClicked.emit(dfg, 0)
    atoms = painting.region_atoms(shown, _residues(shown, 184, 186))
    assert set(np.flatnonzero(shown.selected)) == set(atoms)
    dfg.setCheckState(0, Qt.CheckState.Unchecked)
    loop = _item(section, "activation_loop")
    assert loop.checkState(0) == Qt.CheckState.Checked  # the loop is no longer under the DFG
    assert (shown.ribbon[_residues(shown, 184, 186)] == -1).all()


def test_the_colors_and_the_regions_are_saved_with_the_document(kinase, qtbot) -> None:
    _searched(kinase, qtbot)
    workspace = tool.macromolecule_workspace(ToolContext(kinase))
    saved = workspace.capture()
    (record,) = saved["family_regions"]
    assert record["chain"] == "E" and "painted" not in record
    assert max(saved["session"]["proteins"]["1ATP"]["ribbon"]) > 0


def test_a_result_for_a_protein_changed_meanwhile_is_not_kept(kinase, qtbot) -> None:
    ctx = ToolContext(kinase)
    session = tool.macromolecule_workspace(ctx).session()
    shown = session.display("1ATP")
    given = {"1ATP": shown.structure}
    from chemsuite.macromolecule.families import search
    from chemsuite.macromolecule.workspace.regions import records_from

    found = {"1ATP": records_from(shown.structure, "1ATP", search.search(shown.structure),
                                  {"kinase": ("Protein kinase", "PKA", "1")})}  # fmt: skip
    waters = shown.structure.res_name[shown.structure.residue_of] == "HOH"
    session.edit("Delete waters", {"1ATP": edit.delete(shown.structure, waters)})
    assert regions.keep(ctx, given, found) == "No protein family found"
    assert not tool.macromolecule_workspace(ctx).family_regions


def test_runs_name_consecutive_residues_once(kinase) -> None:
    shown = tool.macromolecule_workspace(ToolContext(kinase)).session().display("1ATP")
    s = shown.structure
    chain_e = s.chain_name[s.chain_of] == "E"
    residues = np.flatnonzero(chain_e & np.isin(s.res_seq, [50, 51, 52, 72]))
    assert regions.runs(s, residues) == "G50–G52, K72"
