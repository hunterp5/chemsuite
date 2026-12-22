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
"""Minimising in the workbench: Prepare's Minimise and Structure ▸ Minimise…, each result kept
as a new protein, run here on the fake OpenMM worker."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from chemsuite.macromolecule.prepare import pipeline
from chemsuite.macromolecule.simulate import runner
from chemsuite.macromolecule.simulate.config import Interpreter
from chemsuite.macromolecule.simulate.spec import FF19SB, VACUUM, MinimiseSettings
from chemsuite.macromolecule.structure import edit, store
from chemsuite.macromolecule.ui.report import TOOL_ID as REPORT_ID
from chemsuite.macromolecule.ui.report import PrepareReportPanel
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.md import minimise
from chemsuite.tools.macromolecule.md.minimise_dialog import MinimiseDialog
from chemsuite.tools.macromolecule.md.minimise_options import MinimiseFields
from chemsuite.tools.macromolecule.prepare import prepare_dialog
from tests.gui import gui, viewer_context
from tests.macromolecule.simulate.test_runner import FAKE

pytestmark = gui
DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


@pytest.fixture
def fake(monkeypatch):
    """OpenMM 'set up', its worker the fake one."""
    worker = runner.Simulator(Interpreter(sys.executable))
    worker.command = [sys.executable, "-I", "-c", FAKE]
    worker.env = None
    monkeypatch.setattr(minimise, "ready", lambda: "")
    monkeypatch.setattr(minimise, "simulator", lambda: worker)
    yield worker
    worker.close()


@pytest.fixture
def opened(window, qtbot, monkeypatch):
    """Crambin opened from a file (small, and prepared in a second)."""
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = tool.open_protein(viewer_context(window), [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


def wait(qtbot, job) -> None:
    assert job is not None
    qtbot.waitUntil(lambda: not job.running, timeout=120_000)


def prepare(window, qtbot, minimising: MinimiseSettings | None = None) -> None:
    ctx = viewer_context(window)
    wait(qtbot, prepare_dialog.prepare_protein(ctx, "1CRN", pipeline.Options(), minimising))


def shown(window, protein: str) -> bool:
    display = tool.macromolecule_workspace(viewer_context(window)).session().display(protein)
    assert display is not None
    return display.visible


def test_minimise_is_in_the_viewers_structure_menu(opened) -> None:
    panel = viewer_context(opened).find_panel("protein")
    menu = next(a.menu() for a in panel.menu_bar.actions() if a.text() == "Structure")
    menu.aboutToShow.emit()
    action = next(a for a in menu.actions() if a.text() == "Minimize…")
    assert action.isEnabled()
    action.trigger()
    dialog = next(d for d in panel.window().findChildren(MinimiseDialog))
    assert dialog.protein.currentData() == "1CRN"
    dialog.close()


def test_without_openmm_minimise_cannot_be_ticked_or_run(opened, monkeypatch) -> None:
    monkeypatch.setattr(minimise, "ready", lambda: "OpenMM is not set up")
    ctx = viewer_context(opened)
    dialog = prepare_dialog.PrepareDialog(ctx)
    assert not dialog.minimise.isEnabled() and not dialog.minimise.isChecked()
    assert dialog.minimise_settings() is None
    assert minimise.problem(ctx, "1CRN", MinimiseSettings()) == "OpenMM is not set up"
    dialog.close()


def test_minimise_is_ticked_by_default_when_openmm_is_set_up(opened, fake) -> None:
    dialog = prepare_dialog.PrepareDialog(viewer_context(opened))
    assert dialog.minimise.isEnabled() and dialog.minimise.isChecked()
    assert dialog.minimise_settings() == minimise.last_settings()
    dialog.close()


def test_minimise_needs_a_full_repair(opened, fake) -> None:
    dialog = prepare_dialog.PrepareDialog(viewer_context(opened))
    assert dialog.minimise.isEnabled()
    dialog.minimise.setChecked(True)
    assert dialog.minimise_settings() == minimise.last_settings()
    dialog.fields.caps.setChecked(False)
    assert not dialog.minimise.isEnabled() and dialog.minimise_settings() is None
    assert "Cap Ends" in dialog.minimise.toolTip()
    dialog.close()


def test_the_fields_give_the_settings_they_were_given(qtbot) -> None:
    from chemsuite.app.widgets.dialogs import ToolDialog

    dialog = ToolDialog(None, "Test")
    qtbot.addWidget(dialog)
    settings = MinimiseSettings(FF19SB, VACUUM, 2.0, 0.45)
    fields = MinimiseFields(dialog.section("Method"), settings)
    assert fields.settings() == settings
    assert MinimiseFields(dialog.section("Other")).settings() == MinimiseSettings()


def test_only_a_prepared_protein_is_minimised(opened, fake) -> None:
    ctx = viewer_context(opened)
    assert minimise.problem(ctx, "1CRN", MinimiseSettings()) == "Prepare 1CRN first"
    dialog = MinimiseDialog(ctx)
    assert dialog.problem() == "Prepare 1CRN first"
    assert minimise.minimise_protein(ctx, "1CRN", MinimiseSettings()) is None
    dialog.close()


def test_prepare_and_minimise_adds_two_proteins_in_one_step(opened, qtbot, fake) -> None:
    table = viewer_context(opened).store
    before = store.as_structure(table.assets["1CRN"].payload)
    prepare(opened, qtbot, MinimiseSettings())
    assert list(table.assets) == ["1CRN", "1CRN-prep", "1CRN-min"]
    assert store.as_structure(table.assets["1CRN"].payload).n_atoms == before.n_atoms
    assert minimise.stage_of(viewer_context(opened), "1CRN-min") == minimise.MINIMISED
    assert table.assets["1CRN-min"].meta[minimise.DERIVED_FROM] == "1CRN-prep"
    # the newest copy is shown in place of the protein it came from
    assert not shown(opened, "1CRN") and not shown(opened, "1CRN-prep")
    assert shown(opened, "1CRN-min")
    workspace = tool.macromolecule_workspace(viewer_context(opened))
    record = workspace.prepared("1CRN-min")
    assert record is not None and record.minimised is not None
    assert record.minimised.source == "1CRN-prep"
    assert workspace.prepared("1CRN-prep") is not None
    panel = viewer_context(opened).find_panel(REPORT_ID)
    assert isinstance(panel, PrepareReportPanel) and panel.report.protein == "1CRN-min"
    assert any(row.label == "RMSD" for row in panel.report.rows)
    moved = [row.text for row in panel.report.rows if row.text.startswith("Moved")]
    assert moved and all(text.endswith(" Å") for text in moved)  # the distance alone
    assert table.history.undo_label == "Prepare and minimize 1CRN"
    table.undo()
    assert list(table.assets) == ["1CRN"] and shown(opened, "1CRN")


def test_a_report_line_of_a_minimised_copy_shows_where_its_residue_was(opened, qtbot, fake) -> None:
    from chemsuite.macromolecule.workspace.inspected import BEFORE

    ctx = viewer_context(opened)
    prepare(opened, qtbot, MinimiseSettings())
    session = tool.macromolecule_workspace(ctx).session()
    prep, made = session.display("1CRN-prep"), session.display("1CRN-min")
    s = made.structure
    moved = np.linalg.norm(made.xyz - prep.xyz[prep.structure.indices(s.uid)], axis=1) > 0.1
    residue = int(s.residue_of[np.flatnonzero(moved)[0]])
    prepare_dialog.look_at(ctx, "1CRN-min", residue)
    ghost = session.all_displays()[-1]
    assert ghost.id == BEFORE + "1CRN-min" and ghost in session.scene.displays
    assert np.allclose(ghost.xyz, prep.xyz[prep.structure.indices(ghost.structure.uid)])


def test_a_minimisation_that_cannot_run_still_adds_the_prepared_protein(
    opened, qtbot, fake, monkeypatch
) -> None:
    def broken(*_a, **_k):
        raise runner.SimulateError("ff14SB has no template for A/TYR 29\nmore")

    monkeypatch.setattr(minimise, "relax", broken)
    prepare(opened, qtbot, MinimiseSettings())
    assert list(viewer_context(opened).store.assets) == ["1CRN", "1CRN-prep"]
    report = tool.macromolecule_workspace(viewer_context(opened)).report("1CRN-prep")
    assert report is not None
    first = report.rows[0]
    assert first.warn and first.text == "Not minimized: ff14SB has no template for A/TYR 29"


def test_minimise_adds_the_minimised_protein_beside_the_prepared_one(opened, qtbot, fake) -> None:
    ctx = viewer_context(opened)
    prepare(opened, qtbot)
    assert minimise.problem(ctx, "1CRN", MinimiseSettings()) == ""
    wait(qtbot, minimise.minimise_protein(ctx, "1CRN", MinimiseSettings()))
    table = viewer_context(opened).store
    assert list(table.assets) == ["1CRN", "1CRN-min"]
    assert table.history.undo_label == "Minimize 1CRN"
    s = store.as_structure(table.assets["1CRN-min"].payload)
    workspace = tool.macromolecule_workspace(ctx)
    record = workspace.prepared("1CRN-min")
    assert record is not None and record.matches(s) and record.minimised is not None
    report = workspace.report("1CRN-min")
    assert report is not None and report.rows[0].label == "Energy"
    # never minimised twice: the restraints would hold it to the first result, not the deposit
    assert minimise.problem(ctx, "1CRN-min", MinimiseSettings()) == (
        "1CRN-min is minimized already: minimize 1CRN instead"
    )
    dialog = prepare_dialog.PrepareDialog(ctx)
    dialog.protein.setCurrentIndex(dialog.protein.findData("1CRN-min"))
    assert dialog.problem() == "1CRN-min is minimized already: prepare 1CRN instead"
    dialog.close()
    # a second minimisation of the prepared protein is a new copy
    wait(qtbot, minimise.minimise_protein(ctx, "1CRN", MinimiseSettings()))
    assert list(table.assets) == ["1CRN", "1CRN-min", "1CRN-min-2"]


def test_an_edit_after_preparing_asks_for_a_new_preparation(opened, qtbot, fake) -> None:
    ctx = viewer_context(opened)
    prepare(opened, qtbot)
    s = prepare_dialog.structure_of(ctx, "1CRN")
    assert s is not None
    tool.macromolecule_workspace(ctx).session().edit(
        "Cut", {"1CRN": edit.delete(s, s.name == "OXT")}
    )
    assert minimise.problem(ctx, "1CRN", MinimiseSettings()) == (
        "1CRN was edited after it was prepared: prepare it again"
    )
