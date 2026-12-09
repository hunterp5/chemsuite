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

"""Analyze… on a run of 1ATP whose ATP takes two poses: the frames table, RMSF, clusters."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.simulate import frames_analysis as fa
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.follow import TableRow
from chemsuite.tools.macromolecule.md import md_analysis, played
from chemsuite.tools.macromolecule.md.md_analysis import AnalysisSettings
from chemsuite.tools.macromolecule.md.md_analysis_dialog import AnalyzeDialog
from chemsuite.tools.macromolecule.rows import FRAME_COLUMN, LIGAND_COLUMN, RUN_COLUMN
from tests.gui import gui

from .test_minimise_ui import DATA
from .test_played import SOLVENT, run_folder

pytestmark = gui
#: the ATP's shift along x in each frame: two families of poses, four and six frames
SHIFTS = [0.0, 0.1, 0.0, 0.1, 6.0, 6.1, 6.0, 5.9, 6.0, 6.1]


@pytest.fixture
def kinase(window, qtbot):
    from chemsuite.app.shell import graphics

    graphics._problem = None
    job = tool.open_protein(ToolContext(window), [str(DATA / "1atp.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


class Opened:
    """The window a frames table opens in, standing in for a real one."""

    def __init__(self, table) -> None:
        self.table, self.plots = table, []

    def open_tool(self, tool_id: str):
        plots = self.plots

        class Plot:
            def set_spec(self, **values) -> None:
                plots.append((tool_id, values))

        return Plot()


def a_run(ctx, tmp_path):
    workspace = tool.macromolecule_workspace(ctx)
    shown = workspace.session().display("1ATP")
    s = shown.structure
    (atp,) = [r for r, label in md_analysis.ligand_choices(s) if "ATP" in label]
    xyz = np.repeat(s.xyz(0)[None], len(SHIFTS), axis=0)
    xyz[:, s.residue_of == atp, 0] += np.array(SHIFTS, np.float32)[:, None]
    solvent = np.full((len(SHIFTS), SOLVENT, 3), 99.0, np.float32)
    record = run_folder(tmp_path, s, np.concatenate([xyz, solvent], axis=1))
    record = type(record)(record.key, "1ATP", record.folder, record.status, spec=record.spec)
    workspace.md_runs.add(record)
    return record, shown


def test_an_analysis_makes_a_frames_table_colors_and_cluster_rows(kinase, qtbot, tmp_path) -> None:
    ctx = ToolContext(kinase)
    record, shown = a_run(ctx, tmp_path)
    opened = []
    kinase.open_table = lambda table, message="": opened.append(Opened(table)) or opened[-1]
    before = shown.colours.copy()
    pane = tool.show_simulations(ctx)
    assert pane.analyze.isEnabled()
    dialog = AnalyzeDialog(ctx, record.key)
    assert dialog.problem() == "" and "ATP" in dialog.ligand.currentText()
    job = md_analysis.analyse_run(ctx, record.key, dialog.settings())
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    dialog.close()
    (window,) = opened
    table = window.table
    assert len(table.oids) == len(SHIFTS)
    for column in (fa.FRAME, fa.TIME, fa.RMSD_PROTEIN, fa.RMSD_POCKET, fa.RMSD_LIGAND, fa.CLUSTER):
        assert column in table, column
    assert window.plots == [("line", {"x": fa.TIME, "y": fa.RMSD_LIGAND})]
    assert not np.allclose(shown.colours, before)  # colored by RMSF
    rows = ctx.table
    assert RUN_COLUMN in rows and FRAME_COLUMN in rows and LIGAND_COLUMN in rows
    linked = [o for o in rows.oids if rows.cell(RUN_COLUMN, int(o)) == record.key]
    assert len(linked) == 2  # one row per cluster, the larger first
    first, second = (int(o) for o in linked)
    assert int(float(rows.cell(FRAME_COLUMN, first))) > 4
    assert int(float(rows.cell(FRAME_COLUMN, second))) <= 4
    # while the run plays, a cluster row shows its frame
    played.start(ctx, record.key)
    qtbot.waitUntil(lambda: shown.playing, timeout=30_000)
    assert TableRow(ctx).follow(tool.macromolecule_workspace(ctx).session(), second)
    assert shown.frame == int(float(rows.cell(FRAME_COLUMN, second))) - 1


def test_nothing_to_make_or_no_frames_is_a_problem(kinase, tmp_path) -> None:
    ctx = ToolContext(kinase)
    record, _shown = a_run(ctx, tmp_path)
    nothing = AnalysisSettings(table=False, colour=False, clusters=False)
    assert md_analysis.problem(ctx, record.key, nothing) == "Choose something to make"
    assert md_analysis.problem(ctx, "gone", AnalysisSettings()) == "Choose a run"
    assert md_analysis.written(record) == len(SHIFTS)
    late = AnalysisSettings(skip_ns=len(SHIFTS) * 0.01)
    assert md_analysis.problem(ctx, record.key, late) == "Skip First leaves no frame to analyze"
    assert md_analysis.problem(ctx, record.key, AnalysisSettings(skip_ns=0.05)) == ""
    record.trajectory.unlink()
    assert "no frames" in md_analysis.problem(ctx, record.key, AnalysisSettings())
