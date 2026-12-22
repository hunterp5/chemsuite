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

"""Simulation ▸ Build System…'s bridge: a built system kept with the document, then simulated,
run here on the fake OpenMM worker."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import VIEWER
from chemsuite.macromolecule.simulate import pipeline
from chemsuite.macromolecule.simulate.spec import SPCE
from chemsuite.macromolecule.workspace.md_runs import DONE
from chemsuite.macromolecule.workspace.md_systems import READY
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.md import simulate, system
from chemsuite.tools.macromolecule.md.system import BuildSettings
from tests.gui import gui

from .test_minimise_ui import fake, opened, prepare, wait  # noqa: F401 - fixtures
from .test_simulate_ui import SHORT, dedicated  # noqa: F401 - the fixture

pytestmark = gui
CHOSEN = BuildSettings(shape="octahedron", padding=12.0, positive="K+", salt_mm=100.0, water=SPCE)


def test_settings_round_trip_through_what_the_record_keeps() -> None:
    assert BuildSettings.from_json(CHOSEN.to_json()) == CHOSEN
    assert BuildSettings.from_json(None) == BuildSettings()
    assert BuildSettings.from_json({"solvation": {"shape": "sphere"}}) == BuildSettings()
    assert "Padding is positive" in BuildSettings(padding=0.0).problem()
    assert BuildSettings().problem() == ""


def test_only_a_prepared_protein_is_built(opened, fake) -> None:  # noqa: F811
    ctx = ToolContext(opened, VIEWER)
    assert system.problem(ctx, "1CRN", BuildSettings()) == "Prepare 1CRN first"
    assert system.build_system(ctx, "1CRN", BuildSettings()) is None
    assert not tool.macromolecule_workspace(ctx).md_systems


def test_a_built_system_is_kept_with_the_document_and_simulated(
    opened,  # noqa: F811
    qtbot,
    fake,  # noqa: F811
    dedicated,  # noqa: F811
    tmp_path,
    monkeypatch,
) -> None:
    ctx = ToolContext(opened, VIEWER)
    prepare(opened, qtbot)
    monkeypatch.setenv("CHEMSUITE_CACHE_DIR", str(tmp_path))
    assert system.problem(ctx, "1CRN", CHOSEN) == ""
    job = system.build_system(ctx, "1CRN", CHOSEN)
    workspace = tool.macromolecule_workspace(ctx)
    (record,) = workspace.md_systems
    assert record.status == "building" and record.source
    wait(qtbot, job)
    (record,) = workspace.md_systems
    assert record.status == READY and record.ready and not system.stale(ctx, record)
    made = system.built(record)
    assert made is not None and made == pipeline.read_built(record.folder)
    assert made.forcefield.water == SPCE and made.solvation.shape == "octahedron"
    assert BuildSettings.from_json(record.spec) == CHOSEN
    assert Path(record.folder).parent.name == "systems"
    assert system.last_settings() == CHOSEN

    # simulated: the run starts from that system, in a folder of its own
    assert simulate.system_problem(ctx, record.key, SHORT) == ""
    run_job = simulate.simulate_system(ctx, record.key, SHORT)
    wait(qtbot, run_job)
    (run,) = workspace.md_runs
    assert run.status == DONE and run.spec["system"] == record.key
    assert run.spec["forcefield"]["water"] == SPCE
    assert Path(run.folder) != Path(record.folder)
    assert (Path(run.folder) / pipeline.BUILD).read_bytes() == (
        Path(record.folder) / pipeline.BUILD
    ).read_bytes()

    # saved with the document, and forgetting it leaves its files
    saved = workspace.capture()
    assert [s["key"] for s in saved["md_systems"]] == [record.key]
    assert system.forget_system(ctx, record.key) and not workspace.md_systems
    assert Path(record.folder, pipeline.BUILD).is_file()


def test_a_system_built_from_another_version_of_its_protein_is_not_run(
    opened,  # noqa: F811
    qtbot,
    fake,  # noqa: F811
    tmp_path,
    monkeypatch,
) -> None:
    ctx = ToolContext(opened, VIEWER)
    prepare(opened, qtbot)
    monkeypatch.setenv("CHEMSUITE_CACHE_DIR", str(tmp_path))
    wait(qtbot, system.build_system(ctx, "1CRN", BuildSettings()))
    workspace = tool.macromolecule_workspace(ctx)
    (record,) = workspace.md_systems
    workspace.md_systems.put(replace(record, source="another"))
    assert system.stale(ctx, workspace.md_systems.get(record.key))
    assert "changed since" in simulate.system_problem(ctx, record.key, SHORT)
    assert simulate.simulate_system(ctx, record.key, SHORT) is None
    assert simulate.system_problem(ctx, "nothing", SHORT) == "Choose a system"


def test_a_system_of_a_protein_not_here_is_stale(opened) -> None:  # noqa: F811
    from chemsuite.macromolecule.workspace.md_systems import MdSystemRecord

    ctx = ToolContext(opened, VIEWER)
    assert system.stale(ctx, MdSystemRecord("k", "GONE", "nowhere", READY))


def test_a_built_system_s_box_and_solvent_are_drawn_from_the_systems_pane(
    opened,  # noqa: F811
    qtbot,
    fake,  # noqa: F811
    tmp_path,
    monkeypatch,
) -> None:
    from chemsuite.macromolecule.ui.md_systems import SystemsPanel

    ctx = ToolContext(opened, VIEWER)
    prepare(opened, qtbot)
    monkeypatch.setenv("CHEMSUITE_CACHE_DIR", str(tmp_path))
    wait(qtbot, system.build_system(ctx, "1CRN", BuildSettings()))
    workspace = tool.macromolecule_workspace(ctx)
    (record,) = workspace.md_systems
    session = workspace.session()

    # built: shown at once, box and water, and listed in the Systems pane
    pane = ctx.find_panel(SystemsPanel.tool_id)
    assert isinstance(pane, SystemsPanel) and pane.key == record.key
    assert system.show_systems(ctx) is pane
    assert pane.box.isChecked() and pane.water.isChecked()
    assert "2 waters" in pane.rows.topLevelItem(0).text(2)
    pane.box.click()
    pane.water.click()
    assert session.solvation.get("1CRN") is None and not pane.box.isChecked()

    pane.box.click()  # the box alone
    assert system.shown_system(ctx, record.key) == (True, False)
    held = session.solvation.get("1CRN")
    assert held is not None and held.source == record.key
    assert held.solvent is not None and held.solvent.structure.n_atoms == 6  # the fake's waters
    assert held.solvent not in session.all_displays()

    pane.water.click()  # and its water
    assert pane.box.isChecked() and pane.water.isChecked()
    assert held.solvent in session.scene.displays
    shown = session.display("1CRN")
    assert held.solvent.id not in {d.id for d in session.displays}  # not a protein of the tree
    assert shown is not None

    pane.box.click()
    pane.water.click()  # neither: no longer drawn
    assert session.solvation.get("1CRN") is None

    system.show_system(ctx, record.key, box=True, water=True)
    assert system.forget_system(ctx, record.key)  # forgotten: no longer drawn either
    assert session.solvation.get("1CRN") is None and pane.rows.topLevelItemCount() == 0
    assert system.restore_systems(ctx, {"system": "gone"}) is pane
