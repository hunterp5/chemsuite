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

from dataclasses import replace

import numpy as np
import pytest

from chemsuite.apps.viewer.commands import open_panes, structures
from chemsuite.apps.viewer.commands.follow import TableRow
from chemsuite.apps.viewer.commands.md import played
from chemsuite.apps.viewer.commands.md.analysis import modes, outputs, outputs_runs, pane, run
from chemsuite.apps.viewer.commands.md.analysis import outputs_ensemble as t4
from chemsuite.apps.viewer.commands.md.analysis.measure_dialog import MeasureDialog
from chemsuite.apps.viewer.commands.window import macromolecule_workspace
from chemsuite.apps.viewer.simulate import frames_analysis as fa
from chemsuite.apps.viewer.simulate.analysis import contacts, engine
from chemsuite.apps.viewer.simulate.analysis.structure_measures import Colors
from chemsuite.apps.viewer.ui.md_analysis import LIGAND_INTERACTIONS, STABILITY, AnalysisPanel
from chemsuite.apps.viewer.workspace.md_measures import (
    ALONE,
    BY_ATOM,
    CONTACTS,
    DCCM,
    DISTANCE,
    LIGAND_TORSIONS,
    MASS,
    NO_WEIGHT,
    OVERVIEW,
    PCA,
    RG,
    RMSD,
    RMSF,
    SASA,
    SECONDARY,
    TORSIONS,
    AtomSet,
    Measure,
)
from chemsuite.bridge.columns import FRAME_COLUMN, LIGAND_COLUMN, RUN_COLUMN
from tests.both_apps import viewer_context
from tests.gui import gui

from ..test_minimize_ui import DATA
from ..test_played import SOLVENT, run_folder, whole_run

pytestmark = gui
#: the ATP's shift along x in each frame: two families of poses, four and six frames
SHIFTS = [0.0, 0.1, 0.0, 0.1, 6.0, 6.1, 6.0, 5.9, 6.0, 6.1]


@pytest.fixture
def kinase(window, qtbot):
    from chemsuite.ui.shell import graphics

    graphics._problem = None
    job = structures.open_protein(viewer_context(window), [str(DATA / "1atp.cif.gz")])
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
    window.open_table = lambda table, message="", parts=None: (
        opened.append(Opened(table)) or opened[-1]
    )
    return opened


def a_run(ctx, tmp_path):
    workspace = macromolecule_workspace(ctx)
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


def a_second_run(ctx, tmp_path, s, key="second"):
    """Another run of 1ATP: the ATP moves along y, 3 Å in half its frames."""
    (atp,) = [r for r, label in run.ligand_choices(s) if "ATP" in label]
    shifts = np.array([0.0, 3.0] * 4, np.float32)
    xyz = np.repeat(s.xyz(0)[None], len(shifts), axis=0)
    xyz[:, s.residue_of == atp, 1] += shifts[:, None]
    solvent = np.full((len(shifts), SOLVENT, 3), 99.0, np.float32)
    record = run_folder(tmp_path / key, s, np.concatenate([xyz, solvent], axis=1))
    record = type(record)(key, "1ATP", record.folder, record.status, spec=record.spec,
                          started="2026-12-12T09:30:00")  # fmt: skip
    macromolecule_workspace(ctx).md_runs.add(record)
    return record


def analyzed(ctx, qtbot, key, skip=0.0, stride=1):
    job = run.analyze_run(ctx, key, skip, stride)
    assert job is not None
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)


def test_analyze_opens_the_pane_with_the_overview_and_it_gives_d4s_results(
    kinase, qtbot, tmp_path
) -> None:
    ctx = viewer_context(kinase)
    record, shown = a_run(ctx, tmp_path)
    opened = opening(kinase)
    before = shown.colors.copy()
    simulations = open_panes.show_simulations(ctx)
    assert simulations.analyze.isEnabled()
    panel = pane.show_analysis(ctx, record.key)
    assert isinstance(panel, AnalysisPanel) and panel.run_key == record.key
    (overview,) = macromolecule_workspace(ctx).md_measures.of("1ATP")
    assert overview.kind == OVERVIEW and "ATP" in overview.get("ligand")
    assert panel.table.rowCount() == 1 and panel.analyze_button.isEnabled()
    assert panel.state() == {"run": record.key, "runs": [record.key]}
    analyzed(ctx, qtbot, record.key)
    (window,) = opened
    table = window.table
    assert len(table.oids) == len(SHIFTS)
    for column in (fa.FRAME, fa.TIME, fa.RMSD_PROTEIN, fa.RMSD_POCKET, fa.RMSD_LIGAND, fa.CLUSTER):
        assert column in table, column
    assert window.plots == [("line", {"x": fa.TIME, "y": fa.RMSD_LIGAND})]
    assert not np.allclose(shown.colors, before)  # colored by RMSF
    rows = kinase.workspace.table
    assert RUN_COLUMN in rows and FRAME_COLUMN in rows and LIGAND_COLUMN in rows
    linked = [o for o in rows.oids if rows.cell(RUN_COLUMN, int(o)) == record.key]
    assert len(linked) == 2  # one row per cluster, the larger first
    first, second = (int(o) for o in linked)
    assert int(float(rows.cell(FRAME_COLUMN, first))) > 4
    assert int(float(rows.cell(FRAME_COLUMN, second))) <= 4
    # while the run plays, a cluster row shows its frame
    played.start(ctx, record.key)
    qtbot.waitUntil(lambda: shown.playing, timeout=30_000)
    assert TableRow(ctx.bridge).follow(macromolecule_workspace(ctx).session(), second)
    assert shown.frame == int(float(rows.cell(FRAME_COLUMN, second))) - 1
    # reopened with the document, it adds nothing
    again = pane.restore_analysis(ctx, panel.state())
    assert again is panel and len(macromolecule_workspace(ctx).md_measures) == 1


def test_measures_of_ones_own_give_series_profiles_and_a_summary(kinase, qtbot, tmp_path) -> None:
    ctx = viewer_context(kinase)
    record, shown = a_run(ctx, tmp_path)
    kept = macromolecule_workspace(ctx).md_measures
    s = shown.structure
    ca = tuple(int(u) for u in s.uid[(s.name == "CA")][:1])
    kept.add(Measure("", "1ATP", DISTANCE, "ATP to Cα", (AtomSet("resn ATP"), AtomSet(uids=ca)),
                     {"cutoff": 100.0}))  # fmt: skip
    kept.add(Measure("", "1ATP", RMSD, "ATP", (AtomSet("resn ATP and not hydrogen"),
                                               AtomSet("polymer and name CA"))))  # fmt: skip
    loop = (AtomSet("resi 50-60 and name CA"), AtomSet("polymer and name CA"))
    kept.add(Measure("", "1ATP", RMSF, "Loop", loop, {"color": True}))
    opened = opening(kinase)
    before = shown.colors.copy()
    analyzed(ctx, qtbot, record.key, 0.0, 2)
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
    assert not np.allclose(shown.colors, before)


def test_what_stops_an_analysis(kinase, tmp_path) -> None:
    ctx = viewer_context(kinase)
    record, _shown = a_run(ctx, tmp_path)
    assert run.problem(ctx, "gone") == "Choose a run"
    assert run.problem(ctx, record.key) == "Add something to measure"
    kept = macromolecule_workspace(ctx).md_measures
    bad = kept.add(Measure("", "1ATP", DISTANCE, "d", (AtomSet("resi 1"), AtomSet("resi 9999"))))
    assert "no atom" in run.problem(ctx, record.key)
    kept.remove(bad.key)
    pane.add_preset(ctx, "1ATP", STABILITY)
    assert [m.kind for m in kept.of("1ATP")] == [RMSD, RMSD, RMSF, RG, SASA, SECONDARY, SASA,
                                                 LIGAND_TORSIONS, CONTACTS]  # fmt: skip
    assert run.problem(ctx, record.key) == ""  # the pocket's selection reads
    assert run.written(record) == len(SHIFTS)
    late = len(SHIFTS) * 0.01
    assert run.problem(ctx, record.key, late) == "Skip First leaves no frame to analyze"
    assert run.problem(ctx, record.key, 0.05) == ""
    record.trajectory.unlink()
    assert "no frames" in run.problem(ctx, record.key)


def test_the_viewers_measurements_and_selection_become_measures(kinase, tmp_path) -> None:
    ctx = viewer_context(kinase)
    _record, shown = a_run(ctx, tmp_path)
    session = macromolecule_workspace(ctx).session()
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
    added = macromolecule_workspace(ctx).md_measures.of("1ATP")[-1]
    assert added.atoms[1].uids and added.get("cutoff") == 4.0
    assert pane.settings(added) == "Frames ≤ 4 Å"
    edit = MeasureDialog(ctx, "1ATP", DISTANCE, added)
    edit.name.setText("Renamed")
    edit.accept()
    assert macromolecule_workspace(ctx).md_measures.get(added.key).name == "Renamed"
    assert macromolecule_workspace(ctx).md_measures.get(added.key).atoms == added.atoms


def test_ligand_interactions_count_the_atps_contacts(kinase, qtbot, tmp_path) -> None:
    ctx = viewer_context(kinase)
    record, shown = a_run(ctx, tmp_path)
    kept = macromolecule_workspace(ctx).md_measures
    (contacts,) = pane.add_preset(ctx, "1ATP", LIGAND_INTERACTIONS)
    assert contacts.kind == CONTACTS and contacts.get("color")
    assert pane.settings(contacts) == "All kinds, per residue, colors"
    assert "ATP" in pane.describe(ctx, contacts) and run.problem(ctx, record.key) == ""
    assert contacts.atoms[1].text == f"not ({contacts.atoms[0].text})"
    opened = opening(kinase)
    before = shown.colors.copy()
    analyzed(ctx, qtbot, record.key)
    frames, table, summary = opened
    assert [kind for kind, _spec in frames.plots] == ["line"]  # the count, not each contact
    count = f"{contacts.name} (count)"
    counts = [float(frames.table.cell(count, int(o))) for o in frames.table.oids]
    assert counts[0] > 0 and counts[0] == counts[2]  # the same pose, the same contacts
    assert table.plots == [("bar", {"x": "Pair", "y": engine.OCCUPANCY})]
    occupancy = [float(table.table.cell(engine.OCCUPANCY, int(o))) for o in table.table.oids]
    assert max(occupancy) >= 40.0 and occupancy == sorted(occupancy, reverse=True)
    pairs = [table.table.cell("Pair", int(o)) for o in table.table.oids]
    held = [p for p, share in zip(pairs, occupancy, strict=True) if share >= 5.0]
    assert held[0] in frames.table  # a 0/1 column for each held often enough
    kinds = {table.table.cell("Kind", int(o)) for o in table.table.oids}
    assert "Metal" in kinds  # the ATP's manganese ions count, as in the Overview
    assert not np.allclose(shown.colors, before)  # colored by occupancy
    assert summary.table.cell("Measure", int(summary.table.oids[0])) == contacts.name
    kept.remove(contacts.key)
    assert pane.preset_measures(ctx, "nothing", LIGAND_INTERACTIONS) == []


def test_occupancy_grades() -> None:
    graded = outputs.rmsf_grade(np.array([0.0, 0.3, 0.6, 0.9]), outputs.OCCUPANCY_BOUNDS)
    assert graded.tolist() == [0, 1, 2, 3]
    assert len(outputs.OCCUPANCY_GRADES) == len(outputs.OCCUPANCY_BOUNDS) + 1


def test_the_contacts_dialog_keeps_the_kinds_checked(kinase, tmp_path) -> None:
    ctx = viewer_context(kinase)
    a_run(ctx, tmp_path)
    dialog = MeasureDialog(ctx, "1ATP", CONTACTS)
    assert [f.atoms().text for f in dialog.fields] == ["ligand", "polymer"]
    assert dialog.problem() == "" and dialog.made().get("kinds") == "all"
    for key, box in dialog.kinds.items():
        box.setChecked(key in ("hbond", "water"))
    dialog.per.setCurrentIndex(dialog.per.findData(BY_ATOM))
    made = dialog.made()
    assert made.get("kinds") == "hbond,water" and made.get("per") == BY_ATOM
    for box in dialog.kinds.values():
        box.setChecked(False)
    assert dialog.problem() == "Choose a kind of interaction"
    dialog.kinds["salt"].setChecked(True)
    dialog.accept()
    added = macromolecule_workspace(ctx).md_measures.of("1ATP")[-1]
    assert added.get("kinds") == "salt" and pane.settings(added) == "Salt Bridges, per atom"
    again = MeasureDialog(ctx, "1ATP", CONTACTS, added)
    assert [k for k, box in again.kinds.items() if box.isChecked()] == ["salt"]


def whole_box_contacts(window, qtbot, tmp_path):
    """1CRN, a whole-box run of three frames and a Contacts measure counting water bridges."""
    from chemsuite.ui.shell import graphics

    graphics._problem = None
    ctx = viewer_context(window)
    job = structures.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    workspace = macromolecule_workspace(ctx)
    s = workspace.session().display("1CRN").structure
    record, _xyz, _boxes = whole_run(tmp_path, s, 3)
    workspace.md_runs.add(record)
    sides = (AtomSet("resi 1-20"), AtomSet("resi 21-46"))
    workspace.md_measures.add(Measure("", "1CRN", CONTACTS, "Halves", sides, {"kinds": "water"}))
    return ctx, s, record


def test_a_whole_box_run_is_measured_with_its_own_waters(window, qtbot, tmp_path) -> None:
    ctx, s, record = whole_box_contacts(window, qtbot, tmp_path)
    assert run.wants_water(ctx, record)
    made = played.reader(record, s, solvent=True)
    oxygens = run.oxygens(made.solvent.structure)
    assert len(oxygens) == 3  # three waters, the ion left out
    chunk = made.more_chunk()
    halves = [np.flatnonzero(np.isin(s.res_seq[s.residue_of], r)) for r in
              (range(1, 21), range(21, 47))]  # fmt: skip
    water = chunk.water[::2][:, oxygens]
    expected = contacts.held(s, chunk.positions[::2], *halves, s.active(),
                             contacts.kinds_of("water"), water=water)  # fmt: skip
    opened = opening(window)
    analyzed(ctx, qtbot, record.key, 0.0, 2)
    frames = opened[0].table
    assert len(frames.oids) == 2
    counts = [float(frames.cell("Halves (count)", int(o))) for o in frames.oids]
    assert counts == expected.count().tolist()


def test_water_that_would_cost_frames_is_left_out(window, qtbot, tmp_path, monkeypatch) -> None:
    ctx, s, record = whole_box_contacts(window, qtbot, tmp_path)
    # room for every frame of the complex, not with its water as well
    monkeypatch.setattr(played, "MEMORY", 3 * s.n_atoms * 12 + 1)
    assert played.reader(record, s, solvent=True).stride == 2
    said: list[str] = []
    monkeypatch.setattr(run, "say", lambda _ctx, text: said.append(text))
    opened = opening(window)
    analyzed(ctx, qtbot, record.key)
    assert len(opened[0].table.oids) == 3  # every frame, as the player reads them
    assert "structure's own waters only" in said[-1]


def test_the_stability_preset_gives_t3s_tables_summary_and_colors(kinase, qtbot, tmp_path) -> None:
    ctx = viewer_context(kinase)
    record, shown = a_run(ctx, tmp_path)
    kept = macromolecule_workspace(ctx).md_measures
    made = pane.add_preset(ctx, "1ATP", STABILITY)
    kept.put(replace(next(m for m in made if m.kind == SECONDARY), params={"color": True}))
    kept.add(Measure("", "1ATP", TORSIONS, "Backbone", (AtomSet("polymer and resi 40-60"),)))
    opened = opening(kinase)
    before = shown.colors.copy()
    analyzed(ctx, qtbot, record.key)
    frames = opened[0].table
    assert "Radius of Gyration (Å)" in frames and "SASA Protein (Å²)" in frames
    assert "Secondary Structure Helix (residues)" in frames
    torsion = [c for c in frames.column_names if c.startswith("Torsion ")]
    assert torsion and all(c.endswith("(°)") for c in torsion)
    # the ATP leaves its first pose in frame 5: its torsions stay, being internal
    values = [float(frames.cell(torsion[0], int(o))) for o in frames.oids]
    assert np.ptp(values) < 1e-3
    tables = {}
    for window in opened[1:]:
        names = set(window.table.column_names)
        if engine.SETTLED in names:
            tables["summary"] = window
        elif "Mean SASA (Å²)" in names:
            tables["sasa"] = window
        elif "Most Often" in names:
            tables["secondary"] = window
        elif "χ1 t (%)" in names:
            tables["torsions"] = window
        elif "ψ (°)" in names:
            tables["ramachandran"] = window
    assert set(tables) >= {"summary", "sasa", "secondary", "torsions", "ramachandran"}
    assert tables["sasa"].plots == [("bar", {"x": "Residue", "y": "Mean SASA (Å²)"})]
    assert tables["ramachandran"].plots[0][0] == "scatter"
    assert tables["secondary"].plots == []
    summary = tables["summary"].table
    settled = [summary.cell(engine.SETTLED, int(o)) for o in summary.oids]
    assert any(v not in ("", None) for v in settled)
    assert len(tables["torsions"].table.oids) == 21
    assert not np.allclose(shown.colors, before)


def test_t3_settings_in_words_and_dialogs(kinase, tmp_path) -> None:
    ctx = viewer_context(kinase)
    a_run(ctx, tmp_path)
    one = (AtomSet("polymer"),)
    assert pane.settings(Measure("", "1ATP", RG, "r", one)) == "Mass-weighted"
    assert pane.settings(Measure("", "1ATP", RG, "r", one, {"weight": NO_WEIGHT})) == "Unweighted"
    sasa = Measure("", "1ATP", SASA, "s", one, {"context": ALONE, "color": True})
    assert pane.settings(sasa) == "Alone, per residue, colors"
    assert pane.settings(Measure("", "1ATP", SECONDARY, "ss", one)) == ""
    dialog = MeasureDialog(ctx, "1ATP", SASA)
    assert [f.atoms().text for f in dialog.fields] == ["polymer"]
    dialog.context.setCurrentIndex(dialog.context.findData(ALONE))
    dialog.color.setChecked(True)
    assert dialog.problem() == ""
    made = dialog.made()
    assert made.get("context") == ALONE and made.get("color") and made.name == "SASA polymer"
    for kind in (SECONDARY, TORSIONS):
        plain = MeasureDialog(ctx, "1ATP", kind)
        assert plain.problem() == "" and plain.made().atoms == (AtomSet("polymer"),)
    rg = MeasureDialog(ctx, "1ATP", RG)
    rg.weight.setCurrentIndex(rg.weight.findData(NO_WEIGHT))
    assert rg.made().get("weight") == NO_WEIGHT
    torsions = MeasureDialog(ctx, "1ATP", LIGAND_TORSIONS)
    assert torsions.problem() == "" and "ATP" in torsions.made().get("ligand")
    assert torsions.made().name.startswith("Torsions ") and "ATP" in pane.describe(
        ctx, torsions.made())  # fmt: skip


def test_a_pca_and_a_cross_correlation_open_their_tables_and_a_mode_plays(
    kinase, qtbot, tmp_path
) -> None:
    ctx = viewer_context(kinase)
    record, shown = a_run(ctx, tmp_path)
    kept = macromolecule_workspace(ctx).md_measures
    atp = AtomSet("resn ATP and not hydrogen")
    ca = AtomSet("polymer and name CA")
    kept.add(Measure("", "1ATP", PCA, "PCA", (atp, ca), {"components": 2, "color": True}))
    kept.add(Measure("", "1ATP", DCCM, "DCCM", (atp, ca)))
    panel = pane.show_analysis(ctx, record.key, seed=False)
    assert not panel.mode_button.isEnabled()
    opened = opening(kinase)
    before = shown.colors.copy()
    analyzed(ctx, qtbot, record.key)
    by_title = {}
    for window in opened:
        names = set(window.table.column_names)
        if "PCA PC1 (Å)" in names:
            by_title["frames"] = window
        elif t4.CUMULATIVE in names:
            by_title["pca"] = window
        elif "PC1 (%)" in names:
            by_title["modes"] = window
        elif any(kind == "heatmap" for kind, _spec in window.plots):
            by_title["dccm"] = window
    assert set(by_title) >= {"frames", "pca", "modes", "dccm"}
    frames = by_title["frames"]
    assert ("scatter", {"x": "PCA PC1 (Å)", "y": "PCA PC2 (Å)", "color": engine.TIME,
                        "plot_title": "PCA"}) in frames.plots  # fmt: skip
    assert (
        "density",
        {"x": "PCA PC1 (Å)", "y": "PCA PC2 (Å)", "plot_title": "PCA"},
    ) in frames.plots
    assert not any(kind == "line" and "PC" in spec["y"] for kind, spec in frames.plots)
    # the ATP moves 6 Å along x in four of ten frames: one component holds every bit of it
    scores = [float(frames.table.cell("PCA PC1 (Å)", int(o))) for o in frames.table.oids]
    assert np.ptp(scores) == pytest.approx(6.0 * np.sqrt(31), rel=0.05)
    pca_table = by_title["pca"].table
    assert float(pca_table.cell(t4.VARIANCE, int(pca_table.oids[0]))) > 99.9
    assert by_title["pca"].plots == [("bar", {"x": "PC", "y": t4.VARIANCE})]
    assert len(by_title["modes"].table.oids) == 1  # the ATP is one residue
    (heat,) = by_title["dccm"].plots
    assert heat[1]["cmap"] == "coolwarm" and heat[1]["color_range"] == (-1.0, 1.0)
    matrix = by_title["dccm"].table
    first = heat[1]["columns"][0]
    assert all(float(matrix.cell(first, int(o))) == pytest.approx(1.0) for o in matrix.oids)
    assert not np.allclose(shown.colors, before)
    # Play Mode steps the first component in the models bar, and the document does not keep it
    assert modes.titles("1ATP") == ["PC1 (100.0%)", "PC2 (0.0%)"]
    assert panel.mode_button.isEnabled()
    panel.play_mode(0)
    assert shown.playing and shown.played.startswith(modes.PREFIX)
    assert shown.n_frames == modes.FRAMES and shown.frame_ps == 0.0
    s = shown.structure
    atp_residue = int(np.flatnonzero(s.res_name == "ATP")[0])  # res_name is per residue
    moved = shown.frames[:, s.residue_of == atp_residue]
    assert np.ptp(moved[..., 0].mean(axis=1)) > 4.0
    assert "played" not in shown.state()


def test_pca_settings_in_words_and_its_dialog(kinase, tmp_path) -> None:
    ctx = viewer_context(kinase)
    a_run(ctx, tmp_path)
    two = (AtomSet("polymer and name CA"), AtomSet("polymer and name CA"))
    assert pane.settings(Measure("", "1ATP", PCA, "p", two)) == "3 components"
    weighted = Measure("", "1ATP", PCA, "p", two, {"components": 1, "weight": MASS,
                                                   "color": True})  # fmt: skip
    assert pane.settings(weighted) == "1 component, mass-weighted, colors"
    assert pane.settings(Measure("", "1ATP", DCCM, "d", two)) == ""
    assert pane.describe(ctx, Measure("", "1ATP", DCCM, "d", two)) == (
        "polymer and name CA, fitted on polymer and name CA"
    )
    dialog = MeasureDialog(ctx, "1ATP", PCA)
    assert [f.atoms() for f in dialog.fields] == list(two)
    dialog.components.setValue(4)
    dialog.weight.setCurrentIndex(dialog.weight.findData(MASS))
    dialog.color.setChecked(True)
    assert dialog.problem() == ""
    made = dialog.made()
    assert made.params == {"components": 4, "weight": MASS, "color": True}
    plain = MeasureDialog(ctx, "1ATP", DCCM)
    assert plain.problem() == "" and plain.made().params == {}


def test_two_runs_are_measured_together_with_a_run_column_and_one_pca(
    kinase, qtbot, tmp_path
) -> None:
    ctx = viewer_context(kinase)
    record, shown = a_run(ctx, tmp_path)
    (tmp_path / "second").mkdir()
    second = a_second_run(ctx, tmp_path, shown.structure)
    kept = macromolecule_workspace(ctx).md_measures
    atp = AtomSet("resn ATP and not hydrogen")
    ca = AtomSet("polymer and name CA")
    kept.add(Measure("", "1ATP", RMSD, "RMSD", (atp, ca)))
    kept.add(Measure("", "1ATP", PCA, "PCA", (atp, ca), {"components": 2}))
    keys = [record.key, second.key]
    assert run.problem_runs(ctx, keys) == "" and run.problem_runs(ctx, []) != ""
    panel = pane.show_analysis(ctx, keys, seed=False)
    assert sorted(panel.run_keys) == sorted(keys)  # the newest first
    again = pane.restore_analysis(ctx, panel.state())
    assert again is panel and sorted(panel.run_keys) == sorted(keys)
    opened = opening(kinase)
    job = run.analyze_runs(ctx, keys)
    assert job is not None
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    by_title = {}
    for window in opened:
        names = set(window.table.column_names)
        if "PCA PC1 (Å)" in names:
            by_title["frames"] = window
        elif t4.CUMULATIVE in names:
            by_title["pca"] = window
        elif "SD" in names:
            by_title["summary"] = window
    frames = by_title["frames"].table
    labels = [run.run_label(record), run.run_label(second)]
    runs_of = [frames.cell(outputs_runs.RUN, int(o)) for o in frames.oids]
    assert runs_of == [labels[0]] * len(SHIFTS) + [labels[1]] * 8
    rmsd = [kind for kind, spec in by_title["frames"].plots
            if kind == "line" and spec.get("color") == outputs_runs.RUN]  # fmt: skip
    assert rmsd and ("scatter", {"x": "PCA PC1 (Å)", "y": "PCA PC2 (Å)", "color": outputs_runs.RUN,
                                 "plot_title": "PCA"}) in by_title["frames"].plots  # fmt: skip
    # one PCA over both runs: the first run's ATP moves 6 Å along x, the second's 3 Å along y
    pca_table = by_title["pca"].table
    shares = [float(pca_table.cell(t4.VARIANCE, int(o))) for o in pca_table.oids[:2]]
    assert sum(shares) > 99.9 and min(shares) > 1.0  # two motions, both found
    scores = np.array([[float(frames.cell(f"PCA PC{j} (Å)", int(o))) for j in (1, 2)]
                       for o in frames.oids])  # fmt: skip
    first, other = scores[: len(SHIFTS)], scores[len(SHIFTS) :]
    # both runs' first frame is the structure itself: the same point on the shared axes
    np.testing.assert_allclose(first[0], other[0], atol=1e-3)
    assert np.ptp(first, axis=0).min() > 1.0 and np.ptp(other, axis=0).min() > 1.0
    summary = by_title["summary"].table
    assert [summary.cell(outputs_runs.RUN, int(o)) for o in summary.oids].count(labels[1]) >= 1
    assert modes.titles("1ATP")[0].startswith("PC1")


def test_one_run_alone_and_runs_of_two_proteins(kinase, tmp_path) -> None:
    ctx = viewer_context(kinase)
    record, _shown = a_run(ctx, tmp_path)
    other = type(record)("other", "2X", record.folder, record.status, spec=record.spec)
    macromolecule_workspace(ctx).md_runs.add(other)
    assert (
        run.problem_runs(ctx, [record.key, "other"]) == "The runs ticked are of different proteins"
    )
    assert run.problem_runs(ctx, [record.key]) == run.problem(ctx, record.key)


class _Held:
    """A Contacts measure's held interactions, as far as coloring reads them."""

    def __init__(self, shares: dict[int, float]) -> None:
        self.pairs = list(shares)
        self._shares = shares

    def by_residue(self) -> dict[int, float]:
        return dict(self._shares)


def test_several_runs_color_by_values_averaged_over_them_and_tables_join() -> None:
    def results(rmsf, held, states):
        return engine.Results(
            10.0, 0, 1, 2,
            profiles=(engine.Profile("RMSF", "Å", ("A", "B"), (0, 1), np.array(rmsf), True),),
            contacts=(engine.Contacts("Contacts", _Held(held), True),),
            colors=(Colors("SS", SECONDARY, (0, 1, 2), states),),
        )  # fmt: skip

    mean = outputs_runs.averaged([results([1.0, 2.0], {5: 0.5}, (0.0, 1.0, 2.0)),
                                  results([3.0, 4.0], {6: 1.0}, (0.0, 2.0, 2.0)),
                                  results([5.0, 6.0], {5: 0.5}, (1.0, 2.0, 0.0))])  # fmt: skip
    np.testing.assert_allclose(mean.profiles[0].values, [3.0, 4.0])
    shares = mean.contacts[0].held.by_residue()  # a run without the contact counts 0
    assert shares[5] == pytest.approx(1 / 3) and shares[6] == pytest.approx(1 / 3)
    assert mean.colors[0].values == (0.0, 2.0, 2.0)  # the state most runs found
    out = outputs_runs.joined([{"A": [1, 2]}, {"A": [3], "B": ["x"]}], ["one", "two"])
    assert out == {"Run": ["one", "one", "two"], "A": [1, 2, 3], "B": ["", "", "x"]}


def test_runs_read_together_share_the_players_memory(kinase, tmp_path, monkeypatch) -> None:
    ctx = viewer_context(kinase)
    record, shown = a_run(ctx, tmp_path)
    (tmp_path / "second").mkdir()
    second = a_second_run(ctx, tmp_path, shown.structure)
    s = shown.structure
    monkeypatch.setattr(played, "MEMORY", len(SHIFTS) * s.n_atoms * 12)  # one run fits alone
    notes: list[str] = []
    assert [made.stride for made in run._readers(ctx, [record], s, 0, notes)] == [1]
    assert notes == []
    both = run._readers(ctx, [record, second], s, 0, notes)
    assert [made.stride for made in both] == [2, 2]
    assert notes == ["every n-th frame was read so that the runs fit in memory together "
                     "(every 2, every 2)"]  # fmt: skip


def test_a_count_read_on_every_frame_finds_the_runs_own_waters(
    window, qtbot, tmp_path, monkeypatch
) -> None:
    from chemsuite.apps.viewer.workspace.md_measures import COUNT, WATERS

    ctx, s, record = whole_box_contacts(window, qtbot, tmp_path)
    kept = macromolecule_workspace(ctx).md_measures
    for measure in kept.of("1CRN"):
        kept.remove(measure.key)
    kept.add(Measure("", "1CRN", COUNT, "Waters", (AtomSet("water", dynamic=True),),
                     {"count": WATERS}))  # fmt: skip
    assert run.wants_water(ctx, record) and run.problem(ctx, record.key) == ""
    # the water costs frames: read all the same, since a count without it would be wrong
    monkeypatch.setattr(played, "MEMORY", 3 * s.n_atoms * 12 + 1)
    said: list[str] = []
    monkeypatch.setattr(run, "say", lambda _ctx, text: said.append(text))
    opened = opening(window)
    analyzed(ctx, qtbot, record.key)
    frames = opened[0].table
    counts = [float(frames.cell("Waters (waters)", int(o))) for o in frames.oids]
    assert counts == [3.0] * len(counts) and len(counts) == 2  # every second frame
    assert "one frame in 2 was read" in said[-1]


def test_count_each_frame_and_nearest_atoms_in_the_dialog_and_the_pane(kinase, tmp_path) -> None:
    from chemsuite.apps.viewer.workspace.md_measures import COUNT, NEAREST, RESIDUES

    ctx = viewer_context(kinase)
    a_run(ctx, tmp_path)
    count = MeasureDialog(ctx, "1ATP", COUNT)
    (field,) = count.fields
    assert field.each.isChecked() and not field.each.isEnabled()
    assert field.atoms() == AtomSet("water and within 3.5 of ligand", dynamic=True)
    count.count.setCurrentIndex(count.count.findData(RESIDUES))
    assert count.problem() == ""  # no water near the ATP in the structure: still measured
    made = count.made()
    assert made.params == {"count": RESIDUES}
    assert pane.settings(made) == "Counting residues"
    assert pane.describe(ctx, made) == "water and within 3.5 of ligand (each frame)"
    distance = MeasureDialog(ctx, "1ATP", DISTANCE)
    one, two = distance.fields
    one.set_atoms(AtomSet("resn ATP"))
    two.text.setText("polymer and within 5 of resn ATP")
    two.each.setChecked(True)
    distance.between.setCurrentIndex(distance.between.findData(NEAREST))
    assert distance.problem() == ""
    made = distance.made()
    assert made.atoms[1].dynamic and made.params["between"] == NEAREST
    assert pane.settings(made) == "Nearest atoms"
    two.set_atoms(AtomSet(uids=(1, 2)), "two atoms")  # taken by atom: not read on every frame
    assert not two.each.isEnabled() and not two.atoms().dynamic
    assert MeasureDialog(ctx, "1ATP", RMSD).fields[0].each is None


@pytest.mark.parametrize("runs", [1, 2])
def test_with_no_table_wanted_the_viewers_part_is_kept(
    kinase, qtbot, tmp_path, monkeypatch, runs
) -> None:
    from chemsuite.apps.viewer.commands import viewer_host

    ctx = viewer_context(kinase)
    record, shown = a_run(ctx, tmp_path)
    keys = [record.key]
    if runs == 2:
        (tmp_path / "second").mkdir()
        keys.append(a_second_run(ctx, tmp_path, shown.structure).key)
    atoms = (AtomSet("resn ATP and not hydrogen"), AtomSet("polymer and name CA"))
    macromolecule_workspace(ctx).md_measures.add(
        Measure("", "1ATP", PCA, "PCA", atoms, {"components": 2, "color": True})
    )
    ctx.bridge.detach()
    ctx.start_table = lambda _failed: None
    asked = []
    monkeypatch.setattr(viewer_host.ask, "confirm", lambda *_a, **_k: asked.append(True) and False)
    before = shown.colors.copy()
    job = run.analyze_runs(ctx, keys)
    qtbot.waitUntil(lambda: not job.running and bool(asked), timeout=60_000)
    assert not np.allclose(shown.colors, before) and modes.titles("1ATP")
    assert job.summary.startswith("Analyzed")
