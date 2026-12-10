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
"""Tools ▸ Family Regions on 1ATP: the search, the pane, coloring and selecting, and a result
dropped when its protein changed while it was searched (FAMILY_PLAN, F2)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from PySide6.QtCore import Qt

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.structure import edit
from chemsuite.macromolecule.ui.regions import TOOL_ID, RegionsPanel
from chemsuite.macromolecule.workspace import painting
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.regions import regions
from tests.gui import gui

pytestmark = gui

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


@pytest.fixture
def kinase(window, qtbot, monkeypatch):
    """PKA (1ATP) opened in the viewer."""
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = tool.open_protein(ToolContext(window), [str(DATA / "1atp.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


def _searched(window, qtbot) -> RegionsPanel:
    ctx = ToolContext(window)
    pane = regions.show_regions(ctx, search_now=False)
    job = regions.run_search(ctx)
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    return pane


def _item(pane: RegionsPanel, key: str):
    return next(
        i for i in pane.region_items() if i.data(0, Qt.ItemDataRole.UserRole).region.key == key
    )


def test_family_regions_is_in_the_viewers_tools_menu_and_searches(kinase, qtbot) -> None:
    viewer = ToolContext(kinase).find_panel("protein")
    menu = next(a.menu() for a in viewer.menu_bar.actions() if a.text() == "Tools")
    menu.aboutToShow.emit()
    texts = [a.text() for a in menu.actions()]
    assert texts.index("Family Regions") == texts.index("Superpose Proteins…") + 1
    next(a for a in menu.actions() if a.text() == "Family Regions").trigger()
    pane = ToolContext(kinase).find_panel(TOOL_ID)
    assert isinstance(pane, RegionsPanel)
    qtbot.waitUntil(lambda: pane.title() == "Family Regions · 1", timeout=60_000)
    assert tool.REGIONS_ID == TOOL_ID and any(t.id == TOOL_ID for t in tool.TOOLS)
    assert viewer.status.text() == "1 protein kinase domain found"


def test_a_region_is_colored_selected_and_given_back(kinase, qtbot) -> None:
    pane = _searched(kinase, qtbot)
    session = tool.macromolecule_workspace(ToolContext(kinase)).session()
    shown = session.display("1ATP")
    before = shown.colours.copy()
    assert _item(pane, "gly_loop").text(1) == "G50–G55"
    dfg = _item(pane, "dfg")
    dfg.setCheckState(0, Qt.CheckState.Checked)
    s = shown.structure
    atoms = painting.region_atoms(
        shown,
        np.flatnonzero((s.res_seq >= 184) & (s.res_seq <= 186) & (s.chain_name[s.chain_of] == "E")),
    )
    assert np.allclose(shown.colours[atoms, :3], np.array([255, 110, 0]) / 255, atol=1 / 255)
    pane.tree.itemClicked.emit(dfg, 0)
    assert set(np.flatnonzero(shown.selected)) == set(atoms)
    dfg.setCheckState(0, Qt.CheckState.Unchecked)
    assert np.allclose(shown.colours, before, atol=1 / 255)


def test_the_paint_and_the_regions_are_saved_with_the_document(kinase, qtbot) -> None:
    pane = _searched(kinase, qtbot)
    _item(pane, "hinge").setCheckState(0, Qt.CheckState.Checked)
    workspace = tool.macromolecule_workspace(ToolContext(kinase))
    saved = workspace.capture()
    (record,) = saved["family_regions"]
    assert record["chain"] == "E" and record["painted"]
    custom = saved["session"]["proteins"]["1ATP"]["custom_colours"]
    assert custom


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
