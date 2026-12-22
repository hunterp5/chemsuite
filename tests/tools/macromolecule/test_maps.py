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
"""File ▸ Open Map… and Fetch Map…: a map checked, then kept over a protein and drawn (no
network: the archive's fetch is replaced)."""

from __future__ import annotations

import pytest

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import VIEWER
from chemsuite.macromolecule.density import fetch as archive
from chemsuite.tools.macromolecule import maps as bridge
from chemsuite.tools.macromolecule import tool
from tests.gui import gui
from tests.macromolecule.density.maps import gaussian, write

from . import test_protein_tool

# the bridge tests' fixtures: downloads allowed (autouse), and 1ATP opened
network, opened, wait = test_protein_tool.network, test_protein_tool.opened, test_protein_tool.wait

pytestmark = gui
#: 1ATP's unit cell, so its maps agree with it
CELL = (73.58, 76.28, 80.58, 90.0, 90.0, 90.0)


@pytest.fixture
def map_file(tmp_path):
    truth, _center = gaussian(CELL, (60, 60, 64))
    return write(tmp_path / "1atp.ccp4", truth, CELL, ispg=19)


def test_open_map_keeps_and_draws_it(opened, qtbot, map_file):
    ctx = ToolContext(opened, VIEWER)
    dialog = bridge.OpenMapDialog(ctx)
    qtbot.addWidget(dialog)
    assert dialog.problem() == "Choose a map file"
    dialog.file.setText(str(map_file.with_name("nothing.ccp4")))
    assert dialog.problem() == "There is no such file"
    dialog.file.setText(str(map_file))
    assert dialog.problem() == "" and dialog.protein.currentData() == "1ATP"
    wait(qtbot, dialog.run())
    (record,) = tool.macromolecule_workspace(ctx).maps
    assert (record.protein, record.name, record.xray) == ("1ATP", "1atp.ccp4", True)
    panel = ctx.find_panel(tool.TOOL_ID)
    # offscreen the window has no 3D view to draw in (tests/macromolecule/ui draw it)
    assert panel.density is not None and panel.density.why_not(record) is None


def test_a_map_of_another_cell_is_refused(opened, qtbot, tmp_path):
    ctx = ToolContext(opened, VIEWER)
    truth, _center = gaussian((40.0, 36.0, 32.0, 90.0, 114.6, 90.0))
    other = write(tmp_path / "other.ccp4", truth, (40.0, 36.0, 32.0, 90.0, 114.6, 90.0))
    wait(qtbot, bridge.open_map(ctx, other, "1ATP"))
    assert not tool.macromolecule_workspace(ctx).maps
    panel = ctx.find_panel(tool.TOOL_ID)
    assert "is not the structure's" in panel.status.text()


def test_fetch_map_offers_the_entry_and_keeps_both_maps(opened, qtbot, monkeypatch, map_file):
    ctx = ToolContext(opened, VIEWER)
    dialog = bridge.FetchMapDialog(ctx)
    qtbot.addWidget(dialog)
    assert dialog.chosen() == archive.PDBE and dialog.code.text() == "1ATP"
    assert dialog.problem() == "" and dialog.difference.isChecked()
    asked = []

    def fetched(source, code, folder, kind=archive.MAP, **_kw):
        asked.append((source, code, kind))
        if kind == archive.DIFFERENCE:
            raise archive.NoMap("PDBe (X-ray) has no difference map for 1ATP.")
        return map_file

    monkeypatch.setattr(archive, "fetch", fetched)
    wait(qtbot, dialog.run())
    assert asked == [("pdbe", "1atp", "map"), ("pdbe", "1atp", "difference")]
    (record,) = tool.macromolecule_workspace(ctx).maps
    assert record.name == "1ATP 2Fo-Fc" and record.source == "PDBe" and "CC0" in record.credit
    assert "has no difference map" in ctx.find_panel(tool.TOOL_ID).status.text()


def test_fetch_map_checks_its_id(opened, qtbot):
    dialog = bridge.FetchMapDialog(ToolContext(opened, VIEWER))
    qtbot.addWidget(dialog)
    dialog.code.setText("12345")
    assert dialog.problem() == "A PDB ID is four characters, such as 1O08"
    dialog.source.setCurrentIndex(dialog.source.findData(archive.EMDB))
    assert not dialog.entry.is_row_visible(dialog.difference)
    dialog.code.setText("EMD-3488")
    assert dialog.problem() == ""
    dialog.code.setText("nope")
    assert dialog.problem() == "An EMDB ID is a number, such as EMD-3488"
