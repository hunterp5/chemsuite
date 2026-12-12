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

"""Tools ▸ Simulate… and the Simulations pane, run here on the fake OpenMM worker."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pytest

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import LONG
from chemsuite.macromolecule.simulate import frames_analysis, runner
from chemsuite.macromolecule.simulate.config import Interpreter
from chemsuite.macromolecule.simulate.dynamics import MdSpec
from chemsuite.macromolecule.simulate.nonbonded import NonbondedSpec
from chemsuite.macromolecule.ui.md_runs import TOOL_ID, Live, SimulationsPanel, details
from chemsuite.macromolecule.workspace.md_runs import DONE, RUNNING, STOPPED, MdRunRecord, MdRuns
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.md import minimise, played, simulate
from chemsuite.tools.macromolecule.md.simulate import NVT, SimulateSettings
from chemsuite.tools.macromolecule.md.simulate_dialog import SimulateDialog
from chemsuite.tools.macromolecule.md.simulate_fields import SimulateFields
from tests.gui import gui
from tests.macromolecule.simulate.test_runner import FAKE

from .test_minimise_ui import fake, opened, prepare, wait  # noqa: F401 - fixtures

pytestmark = gui
SHORT = SimulateSettings(produce_ns=0.1, equilibrate_ps=100.0)


@pytest.fixture
def dedicated(monkeypatch, fake, tmp_path):  # noqa: F811 - the fixture imported above
    """Each run on a fake worker of its own, its files under *tmp_path*."""
    made: list[runner.Simulator] = []

    def worker(where):
        found = runner.Simulator(Interpreter(sys.executable))
        found.command = [sys.executable, "-I", "-c", FAKE]
        found.env = None
        made.append(found)
        return found

    monkeypatch.setattr(simulate.runner, "dedicated", worker)
    monkeypatch.setattr(simulate.config, "interpreter", lambda settings: Interpreter("py"))
    monkeypatch.setenv("CHEMSUITE_CACHE_DIR", str(tmp_path))
    yield made
    for found in made:
        found.close()


def test_simulate_and_simulations_are_in_the_viewers_tools_menu(opened) -> None:  # noqa: F811
    panel = ToolContext(opened).find_panel("protein")
    menu = next(a.menu() for a in panel.menu_bar.actions() if a.text() == "Tools")
    menu.aboutToShow.emit()
    texts = [a.text() for a in menu.actions()]
    assert texts.index("Build System…") == texts.index("Minimize…") + 1
    assert texts.index("Simulate…") == texts.index("Build System…") + 1
    assert texts.index("Systems") == texts.index("Simulate…") + 1
    assert texts.index("Simulations") == texts.index("Systems") + 1
    next(a for a in menu.actions() if a.text() == "Simulate…").trigger()
    dialog = next(d for d in panel.window().findChildren(SimulateDialog))
    assert dialog.protein.currentData() == "1CRN"
    dialog.close()


def test_the_fields_give_the_settings_they_were_given(qtbot) -> None:
    from chemsuite.app.widgets.dialogs import ToolDialog
    from tests.gui import destroy_now

    dialog = ToolDialog(None, "Test")
    try:
        settings = SimulateSettings(
            25.0, 310.0, 500.0, 2.0, 20.0, False, 7, ensemble=NVT, pressure=2.0, heat_ps=80.0,
            heat_from=100.0, held=(3.0, 1.5, 2.5, 0.5), release=((0.5, 1.0, 1.0), (0.5, 0.0, 0.5)),
            friction=2.0, barostat_every=50, minimize_iterations=2000,
            nonbonded=NonbondedSpec(cutoff=12.0, ewald_tolerance=1e-4, constraints="allbonds",
                                    rigid_water=False),
        )  # fmt: skip
        fields = SimulateFields(dialog, settings)
        assert fields.settings() == settings
        assert not fields.pressure.isEnabled()  # NVT holds no pressure
        fields.ensemble.set_value("npt")
        assert fields.pressure.isEnabled()
        fields.release.add.click()
        assert len(fields.settings().release) == 3 and fields.settings().release[-1] == (0.1, 0, 0)
        fields.release.remove.click()
        assert fields.settings().release == settings.release
    finally:  # gone now, not when pytest-qt gets to it: left, it crashed a later test's setup
        destroy_now(dialog)


def test_settings_make_the_gates_protocol() -> None:
    protocol = SimulateSettings().protocol()
    assert protocol.produce_ps == 10_000 and protocol.equilibrate_ps == 1000
    assert protocol.timestep_fs == 4 and protocol.hydrogen_mass == MdSpec().hydrogen_mass
    assert not protocol.strip and protocol.metals == MdSpec().metals
    plain = SimulateSettings(timestep_fs=2.0, keep_water=False).protocol()
    assert plain.hydrogen_mass == 0 and plain.strip
    assert "frame" in SimulateSettings(produce_ns=0.1, frame_ps=200).problem()
    # every condition reaches the protocol, the restraints in kJ/mol/nm²
    chosen = SimulateSettings(ensemble=NVT, pressure=2.0, heat_ps=80.0, heat_from=100.0,
                              held=(3.0, 1.5, 2.5, 0.5), friction=2.0, barostat_every=50,
                              minimize_iterations=2000,
                              nonbonded=NonbondedSpec(cutoff=12.0)).protocol()  # fmt: skip
    assert not chosen.barostat and chosen.pressure == 2.0 and chosen.heat_ps == 80.0
    assert chosen.heat_from == 100.0 and chosen.friction == 2.0 and chosen.barostat_every == 50
    assert chosen.minimize_iterations == 2000 and chosen.nonbonded.cutoff == 12.0
    held = chosen.restraints
    assert held.backbone == pytest.approx(3.0 * 418.4) and held.ions == pytest.approx(0.5 * 418.4)
    assert held.side_chains == pytest.approx(1.5 * 418.4)
    assert held.ligands == pytest.approx(2.5 * 418.4)
    assert SimulateSettings().protocol().restraints == MdSpec().restraints  # the gate's
    assert "release" in SimulateSettings(release=((0.5, 1.0, 1.0),)).problem().lower()


def test_a_runs_reports_leave_a_minimized_viewer_minimized(opened) -> None:  # noqa: F811
    ctx = ToolContext(opened)
    panel = simulate.show_simulations(ctx)
    window = panel.window()
    window.showMinimized()
    assert window.isMinimized()
    simulate._live(ctx, "run-1", Live("produce", 10.0, 100.0))
    tool.say(ctx, "Simulated 1CRN")
    assert window.isMinimized() and panel.live("run-1") is not None
    simulate.show_simulations(ctx)  # asked for: brought back
    assert not window.isMinimized()


def test_only_a_prepared_protein_is_simulated(opened, fake, monkeypatch) -> None:  # noqa: F811
    ctx = ToolContext(opened)
    assert simulate.problem(ctx, "1CRN", SimulateSettings()) == "Prepare 1CRN first"
    dialog = SimulateDialog(ctx)
    assert dialog.problem() == "Prepare 1CRN first" and not dialog.primary.isEnabled()
    dialog.close()
    assert simulate.simulate_protein(ctx, "1CRN", SimulateSettings()) is None
    monkeypatch.setattr(minimise, "ready", lambda: "OpenMM is not set up")
    assert simulate.problem(ctx, "1CRN", SimulateSettings()) == "OpenMM is not set up"


def test_a_run_is_kept_with_the_document_and_listed(opened, qtbot, dedicated) -> None:  # noqa: F811
    ctx = ToolContext(opened)
    prepare(opened, qtbot)
    assert simulate.problem(ctx, "1CRN", SHORT) == ""
    job = simulate.simulate_protein(ctx, "1CRN", SHORT)
    assert job is not None and job.lane == LONG
    workspace = tool.macromolecule_workspace(ctx)
    (record,) = workspace.md_runs
    assert record.status == RUNNING and record.protocol["produce_ps"] == 100.0
    panel = ctx.find_panel(TOOL_ID)
    assert isinstance(panel, SimulationsPanel) and panel.key == record.key
    assert panel.title() == "Simulations · 1 running"
    wait(qtbot, job)
    (record,) = workspace.md_runs
    assert record.status == DONE and record.ended and len(dedicated) == 1
    assert record.run["result"]["trajectory"]["protein"] == "1CRN"
    assert "uid" not in record.run["result"]["trajectory"]  # left in the folder's run.json
    assert "No frame was written" in record.warnings  # the fake writes none
    assert panel.title() == "Simulations" and panel.live(record.key) is None
    lines = dict(details(record))
    assert lines["Box"].startswith("2 waters") and lines["Frames"].endswith("the whole box")
    assert panel.state() == {"run": record.key}
    # saved with the document, and forgetting it leaves its folder
    saved = workspace.capture()
    assert [run["key"] for run in saved["md_runs"]] == [record.key]
    assert simulate.forget_run(ctx, record.key) and not list(workspace.md_runs)


def test_a_run_stopped_at_once_is_recorded_as_stopped(opened, qtbot, dedicated) -> None:  # noqa: F811
    ctx = ToolContext(opened)
    prepare(opened, qtbot)
    job = simulate.simulate_protein(ctx, "1CRN", SHORT)
    (record,) = tool.macromolecule_workspace(ctx).md_runs
    assert simulate.stop_run(record.key)
    wait(qtbot, job)
    (record,) = tool.macromolecule_workspace(ctx).md_runs
    assert record.status == STOPPED and not simulate.stop_run(record.key)


def test_the_pane_reopens_on_the_run_it_showed(opened, tmp_path) -> None:  # noqa: F811
    ctx = ToolContext(opened)
    runs = tool.macromolecule_workspace(ctx).md_runs
    for key in ("a", "b"):
        runs.add(MdRunRecord(key, "1CRN", str(tmp_path / key), DONE,
                             spec={"protocol": {"produce_ps": 1000.0}}))  # fmt: skip
    panel = simulate.restore_simulations(ctx, {"run": "a"})
    assert panel.key == "a" and panel.rows.topLevelItem(0).data(0, 0x0100) == "b"
    assert panel.rows.topLevelItem(0).text(2) == "Done (missing)"
    assert not panel.stop.isEnabled() and panel.remove.isEnabled()
    panel.set_live("a", Live("produce", 600.0, 1150.0, temperature=300.0, ns_per_day=480.0))
    assert not panel.stop.isEnabled()  # a run that is not running has nothing to stop
    assert tool.SIMULATIONS_ID == TOOL_ID and any(t.id == TOOL_ID for t in tool.TOOLS)


def test_a_run_plays_over_its_protein_and_the_models_bar_steps_it(opened, qtbot, tmp_path) -> None:  # noqa: F811
    from chemsuite.macromolecule.ui.models_bar import ModelsBar
    from chemsuite.macromolecule.workspace import played as playing

    from .test_played import run_folder, tumbled

    ctx = ToolContext(opened)
    workspace = tool.macromolecule_workspace(ctx)
    session = workspace.session()
    shown = session.display("1CRN")
    record = run_folder(tmp_path, shown.structure, tumbled(shown.structure, 4))
    workspace.md_runs.add(record)
    pane = simulate.show_simulations(ctx, record.key)
    assert pane.play.isEnabled() and pane.play.text() == "Play"
    pane.play_run()
    qtbot.waitUntil(lambda: shown.playing, timeout=30_000)
    assert shown.n_frames == 4 and pane.play.text() == "Stop Playing"
    bar = ctx.find_panel("protein").findChild(ModelsBar)
    bar.refresh()
    assert bar.current() is shown and bar.count.text() == "of 4 · 0.01 ns"
    assert bar.next.text() == "Next Frame" and bar.leave.isVisible()
    bar.step(2)
    assert shown.frame == 2 and shown.model == 0
    assert session.state()["proteins"]["1CRN"]["played"] == {"run": record.key, "frame": 2}
    bar.stop_playing()
    assert not shown.playing and pane.play.text() == "Play"
    # a reopened document plays its run again from the frame it showed, saved meanwhile
    shown.wanted = (record.key, 3)
    played.restore(ctx)
    played.restore(ctx)  # asked twice while it reads: read once
    assert session.state()["proteins"]["1CRN"]["played"] == {"run": record.key, "frame": 3}
    qtbot.waitUntil(lambda: shown.playing, timeout=30_000)
    assert shown.frame == 3 and shown.wanted is None
    bar.stop_playing()
    # a saved run whose frames have gone is let go, with a sentence
    shown.wanted = (record.key, 1)
    Path(record.trajectory).unlink()
    played.restore(ctx)
    assert playing.wanted(session) == [] and not shown.playing


def test_a_reopened_documents_run_plays(opened, qtbot, tmp_path) -> None:  # noqa: F811
    from dataclasses import replace

    from chemsuite.macromolecule.structure import store

    from .test_played import run_folder, tumbled

    ctx = ToolContext(opened)
    workspace = tool.macromolecule_workspace(ctx)
    shown = workspace.session().display("1CRN")
    # a document read from a file keeps its proteins as bytes: each unpacking a new object
    asset = ctx.table.assets.get("1CRN")
    ctx.table._asset_store.store("1CRN", replace(asset, payload=store.pack(shown.structure)))
    record = run_folder(tmp_path, shown.structure, tumbled(shown.structure, 4))
    workspace.md_runs.add(record)
    assert played.start(ctx, record.key)
    qtbot.waitUntil(lambda: shown.playing, timeout=30_000)
    assert shown.n_frames == 4 and played.is_playing(ctx, record.key)
    played.stop(ctx, record.key)


def test_a_playing_run_shows_its_box_and_then_its_solvent(opened, qtbot, tmp_path) -> None:  # noqa: F811
    from .test_played import whole_run

    ctx = ToolContext(opened)
    workspace = tool.macromolecule_workspace(ctx)
    session = workspace.session()
    shown = session.display("1CRN")
    record, _xyz, boxes = whole_run(tmp_path, shown.structure, 3)
    workspace.md_runs.add(record)
    pane = simulate.show_simulations(ctx, record.key)
    assert not pane.box.isEnabled() and not pane.water.isEnabled()  # not playing
    pane.play_run()
    qtbot.waitUntil(lambda: shown.playing, timeout=30_000)
    assert pane.box.isEnabled() and pane.water.isEnabled()
    pane.box.click()
    held = session.solvation.get("1CRN")
    assert held is not None and held.box and held.solvent is None and len(held.vectors) == 3
    shown.set_frame(2)
    ((vectors, _center, _transform),) = session.solvation.cells(session.displays)
    assert np.allclose(vectors, boxes[2], atol=1e-3)
    pane.water.click()  # the frames read again, with the water, from the frame shown
    qtbot.waitUntil(lambda: session.solvation.get("1CRN").solvent is not None, timeout=30_000)
    held = session.solvation.get("1CRN")
    assert held.box and held.water and shown.frame == 2 and pane.water.isChecked()
    assert held.solvent in session.all_displays() and held.solvent.frame == 2
    pane.box.click()
    assert played.shown_run(ctx, record.key) == (False, True)
    pane.play_run()  # stopped: the run's box and water go with it
    assert session.solvation.get("1CRN") is None and not pane.water.isEnabled()


PYTHON = os.environ.get("CHEMSUITE_OPENMM_PYTHON", "")


@pytest.mark.openmm
@pytest.mark.skipif(not PYTHON, reason="CHEMSUITE_OPENMM_PYTHON names no OpenMM interpreter")
def test_a_real_run_from_the_app_keeps_its_frames(opened, qtbot, monkeypatch, tmp_path) -> None:  # noqa: F811
    monkeypatch.setattr(minimise, "ready", lambda: "")
    monkeypatch.setattr(simulate.config, "interpreter", lambda settings: Interpreter(PYTHON))
    monkeypatch.setenv("CHEMSUITE_CACHE_DIR", str(tmp_path))
    ctx = ToolContext(opened)
    prepare(opened, qtbot)
    job = simulate.simulate_protein(
        ctx, "1CRN", SimulateSettings(produce_ns=0.004, equilibrate_ps=4.0, frame_ps=2.0)
    )
    qtbot.waitUntil(lambda: not job.running, timeout=600_000)
    (record,) = tool.macromolecule_workspace(ctx).md_runs
    assert record.status == DONE and not record.missing, record.error
    assert record.trajectory.is_relative_to(tmp_path)
    assert "No frame was written" not in record.warnings
    lines = dict(details(record))  # the record, its uids left in the folder, reads back
    assert lines["Frames"] == "2, the whole box"
    # and its frames play over the structure the run was made from
    s = tool.macromolecule_workspace(ctx).session().display("1CRN").structure
    made = played.reader(record, s)
    assert made.frame_ps == pytest.approx(2.0, rel=1e-3)
    frames = made.more()
    assert frames.shape == (2, s.n_atoms, 3)
    ca = s.name == "CA"
    assert np.sqrt(((frames[0][ca] - s.xyz(0)[ca]) ** 2).sum(axis=1).mean()) < 2.0
    measured = frames_analysis.analyse_frames(s, frames, made.frame_ps)  # and are measured
    assert measured.n_frames == 2 and measured.rmsd_protein[0] < 1e-4
    assert 0.0 < max(measured.rmsf) < 5.0


def test_the_simulations_pane_can_be_as_narrow_as_its_widest_button(qtbot) -> None:
    """Its buttons wrap, so a row of eight of them does not set the pane's minimum width."""
    panel = SimulationsPanel(MdRuns())
    qtbot.addWidget(panel)
    buttons = (panel.stop, panel.extend, panel.play, panel.box, panel.water, panel.analyze,
               panel.folder, panel.remove)  # fmt: skip
    widest = max(b.minimumSizeHint().width() for b in buttons)
    together = sum(b.sizeHint().width() for b in buttons)
    assert panel.minimumSizeHint().width() < min(together / 2, widest + 120)
