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

"""Trajectory Analysis on a run of 1ATP whose ATP takes two poses: the Overview's frames table,
RMSF colors and clusters, and measures of the chemist's own."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.simulate import frames_analysis as fa
from chemsuite.macromolecule.simulate.analysis import engine
from chemsuite.macromolecule.ui.md_analysis import STABILITY, AnalysisPanel
from chemsuite.macromolecule.workspace.md_measures import (
    DISTANCE,
    OVERVIEW,
    RMSD,
    RMSF,
    AtomSet,
    Measure,
)
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.follow import TableRow
from chemsuite.tools.macromolecule.md import played
from chemsuite.tools.macromolecule.md.analysis import pane, run
from chemsuite.tools.macromolecule.md.analysis.measure_dialog import MeasureDialog
from chemsuite.tools.macromolecule.rows import FRAME_COLUMN, LIGAND_COLUMN, RUN_COLUMN
from tests.gui import gui

from ..test_minimise_ui import DATA
from ..test_played import SOLVENT, run_folder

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
    """The window a results table opens in, standing in for a real one."""

    def __init__(self, table) -> None:
        self.table, self.plots = table, []

    def open_tool(self, tool_id: str):
        plots = self.plots

        class Plot:
            def set_spec(self, **values) -> None:
                plots.append((tool_id, values))

        return Plot()


def opening(window) -> list[Opened]:
    opened: list[Opened] = []
    window.open_table = lambda table, message="": opened.append(Opened(table)) or opened[-1]
    return opened


def a_run(ctx, tmp_path):
    workspace = tool.macromolecule_workspace(ctx)
    shown = workspace.session().display("1ATP")
    s = shown.structure
    (atp,) = [r for r, label in run.ligand_choices(s) if "ATP" in label]
    xyz = np.repeat(s.xyz(0)[None], len(SHIFTS), axis=0)
    xyz[:, s.residue_of == atp, 0] += np.array(SHIFTS, np.float32)[:, None]
    solvent = np.full((len(SHIFTS), SOLVENT, 3), 99.0, np.float32)
    record = run_folder(tmp_path, s, np.concatenate([xyz, solvent], axis=1))
    record = type(record)(record.key, "1ATP", record.folder, record.status, spec=record.spec)
    workspace.md_runs.add(record)
    return record, shown


def analysed(ctx, qtbot, key, skip=0.0, stride=1):
    job = run.analyse_run(ctx, key, skip, stride)
    assert job is not None
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)


def test_analyze_opens_the_pane_with_the_overview_and_it_gives_d4s_results(
    kinase, qtbot, tmp_path
) -> None:
    ctx = ToolContext(kinase)
    record, shown = a_run(ctx, tmp_path)
    opened = opening(kinase)
    before = shown.colours.copy()
    simulations = tool.show_simulations(ctx)
    assert simulations.analyze.isEnabled()
    panel = pane.show_analysis(ctx, record.key)
    assert isinstance(panel, AnalysisPanel) and panel.run_key == record.key
    (overview,) = tool.macromolecule_workspace(ctx).md_measures.of("1ATP")
    assert overview.kind == OVERVIEW and "ATP" in overview.get("ligand")
    assert panel.table.rowCount() == 1 and panel.analyze_button.isEnabled()
    assert panel.state() == {"run": record.key}
    analysed(ctx, qtbot, record.key)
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
    # reopened with the document, it adds nothing
    again = pane.restore_analysis(ctx, panel.state())
    assert again is panel and len(tool.macromolecule_workspace(ctx).md_measures) == 1


def test_measures_of_ones_own_give_series_profiles_and_a_summary(kinase, qtbot, tmp_path) -> None:
    ctx = ToolContext(kinase)
    record, shown = a_run(ctx, tmp_path)
    kept = tool.macromolecule_workspace(ctx).md_measures
    s = shown.structure
    ca = tuple(int(u) for u in s.uid[(s.name == "CA")][:1])
    kept.add(Measure("", "1ATP", DISTANCE, "ATP to Cα", (AtomSet("resn ATP"), AtomSet(uids=ca)),
                     {"cutoff": 100.0}))  # fmt: skip
    kept.add(Measure("", "1ATP", RMSD, "ATP", (AtomSet("resn ATP and not hydrogen"),
                                               AtomSet("polymer and name CA"))))  # fmt: skip
    loop = (AtomSet("resi 50-60 and name CA"), AtomSet("polymer and name CA"))
    kept.add(Measure("", "1ATP", RMSF, "Loop", loop, {"colour": True}))
    opened = opening(kinase)
    before = shown.colours.copy()
    analysed(ctx, qtbot, record.key, 0.0, 2)
    frames, profile, summary = opened
    assert float(frames.table.cell(engine.FRAME, int(frames.table.oids[1]))) == 3  # stride 2
    assert len(frames.table.oids) == len(SHIFTS) // 2
    assert "ATP to Cα (Å)" in frames.table and "ATP (Å)" in frames.table
    rmsd = [float(frames.table.cell("ATP (Å)", int(o))) for o in frames.table.oids]
    assert rmsd[0] == pytest.approx(0.0, abs=1e-3) and rmsd[-1] == pytest.approx(6.0, abs=0.01)
    assert [kind for kind, _spec in frames.plots] == ["line", "histogram", "line"]
    assert profile.plots == [("bar", {"x": "Residue", "y": "RMSF (Å)"})]
    assert len(profile.table.oids) == 11
    assert float(summary.table.cell("Frames Within Cutoff (%)", int(summary.table.oids[0]))) == 100
    assert not np.allclose(shown.colours, before)


def test_what_stops_an_analysis(kinase, tmp_path) -> None:
    ctx = ToolContext(kinase)
    record, _shown = a_run(ctx, tmp_path)
    assert run.problem(ctx, "gone") == "Choose a run"
    assert run.problem(ctx, record.key) == "Add something to measure"
    kept = tool.macromolecule_workspace(ctx).md_measures
    bad = kept.add(Measure("", "1ATP", DISTANCE, "d", (AtomSet("resi 1"), AtomSet("resi 9999"))))
    assert "no atom" in run.problem(ctx, record.key)
    kept.remove(bad.key)
    pane.add_preset(ctx, "1ATP", STABILITY)
    assert [m.kind for m in kept.of("1ATP")] == [RMSD, RMSD, RMSF]
    assert run.problem(ctx, record.key) == ""  # the pocket's selection reads
    assert run.written(record) == len(SHIFTS)
    late = len(SHIFTS) * 0.01
    assert run.problem(ctx, record.key, late) == "Skip First leaves no frame to analyze"
    assert run.problem(ctx, record.key, 0.05) == ""
    record.trajectory.unlink()
    assert "no frames" in run.problem(ctx, record.key)


def test_the_viewers_measurements_and_selection_become_measures(kinase, tmp_path) -> None:
    ctx = ToolContext(kinase)
    _record, shown = a_run(ctx, tmp_path)
    session = tool.macromolecule_workspace(ctx).session()
    s = shown.structure
    uids = [int(u) for u in s.uid[:4]]
    session.measurements = [(("1ATP", uids[0]), ("1ATP", uids[1])),
                            tuple(("1ATP", u) for u in uids)]  # fmt: skip
    made = pane.from_measurements(ctx, "1ATP")
    assert [m.kind for m in made] == [DISTANCE, "dihedral"]
    assert made[0].atoms[0].uids == (uids[0],) and made[0].name.startswith("Distance ")
    assert pane.from_measurements(ctx, "1ATP") == []  # measured already
    assert "–" in pane.describe(ctx, made[0]) and pane.settings(made[0]) == ""

    dialog = MeasureDialog(ctx, "1ATP", DISTANCE)
    assert dialog.problem() == "Choose the atoms of Point 1"
    dialog.fields[0].set_atoms(AtomSet("resn ATP"))
    session.select({"1ATP": np.isin(np.arange(s.n_atoms), [5, 6]) & shown.active})
    dialog.fields[1].use_selection()
    assert dialog.fields[1].atoms().uids == tuple(int(u) for u in s.uid[[5, 6]])
    assert dialog.problem() == ""
    dialog.cutoff.setValue(4.0)
    dialog.accept()
    added = tool.macromolecule_workspace(ctx).md_measures.of("1ATP")[-1]
    assert added.atoms[1].uids and added.get("cutoff") == 4.0
    assert pane.settings(added) == "Frames ≤ 4 Å"
    edit = MeasureDialog(ctx, "1ATP", DISTANCE, added)
    edit.name.setText("Renamed")
    edit.accept()
    assert tool.macromolecule_workspace(ctx).md_measures.get(added.key).name == "Renamed"
    assert tool.macromolecule_workspace(ctx).md_measures.get(added.key).atoms == added.atoms
