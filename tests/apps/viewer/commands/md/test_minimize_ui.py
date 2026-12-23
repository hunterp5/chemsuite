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
"""Minimizing in the workbench: Prepare's Minimize and Structure ▸ Minimize…, each result kept
as a new protein, run here on the fake OpenMM worker."""

from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from chemsuite.apps.viewer.commands import structures
from chemsuite.apps.viewer.commands.md import minimize
from chemsuite.apps.viewer.commands.md.minimize_dialog import MinimizeDialog
from chemsuite.apps.viewer.commands.md.minimize_options import MinimizeFields
from chemsuite.apps.viewer.commands.prepare import prepare_dialog
from chemsuite.apps.viewer.commands.window import macromolecule_workspace
from chemsuite.apps.viewer.prepare import pipeline
from chemsuite.apps.viewer.simulate import runner
from chemsuite.apps.viewer.simulate.config import Interpreter
from chemsuite.apps.viewer.simulate.spec import FF19SB, VACUUM, MinimizeSettings
from chemsuite.apps.viewer.structure import edit, groups, store
from chemsuite.apps.viewer.ui.report import TOOL_ID as REPORT_ID
from chemsuite.apps.viewer.ui.report import PrepareReportPanel
from chemsuite.apps.viewer.workspace.prepared import PreparedRecord
from tests.apps.viewer.simulate.test_runner import FAKE
from tests.both_apps import viewer_context
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[4] / "data" / "protein"


@pytest.fixture
def prepared_lysozyme():
    """T4 lysozyme prepared, as :mod:`tests.apps.viewer.simulate.conftest` prepares it."""
    from tests.apps.viewer.simulate.conftest import _prepared

    return _prepared("3htb.cif.gz", pipeline.NONE, keep_additives=True)


@pytest.fixture
def fake(monkeypatch):
    """OpenMM 'set up', its worker the fake one."""
    worker = runner.Simulator(Interpreter(sys.executable))
    worker.command = [sys.executable, "-I", "-c", FAKE]
    worker.env = None
    monkeypatch.setattr(minimize, "ready", lambda: "")
    monkeypatch.setattr(minimize, "simulator", lambda: worker)
    yield worker
    worker.close()


@pytest.fixture
def opened(window, qtbot, monkeypatch):
    """Crambin opened from a file (small, and prepared in a second)."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = structures.open_protein(viewer_context(window), [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


def wait(qtbot, job) -> None:
    assert job is not None
    qtbot.waitUntil(lambda: not job.running, timeout=120_000)


def prepare(window, qtbot, minimizing: MinimizeSettings | None = None) -> None:
    ctx = viewer_context(window)
    wait(qtbot, prepare_dialog.prepare_protein(ctx, "1CRN", pipeline.Options(), minimizing))


def shown(window, protein: str) -> bool:
    display = macromolecule_workspace(viewer_context(window)).session().display(protein)
    assert display is not None
    return display.visible


def test_minimize_is_in_the_viewers_structure_menu(opened) -> None:
    panel = viewer_context(opened).find_panel("protein")
    menu = next(a.menu() for a in panel.menu_bar.actions() if a.text() == "Structure")
    menu.aboutToShow.emit()
    action = next(a for a in menu.actions() if a.text() == "Minimize…")
    assert action.isEnabled()
    action.trigger()
    dialog = next(d for d in panel.window().findChildren(MinimizeDialog))
    assert dialog.protein.currentData() == "1CRN"
    dialog.close()


def test_without_openmm_minimize_cannot_be_ticked_or_run(opened, monkeypatch) -> None:
    monkeypatch.setattr(minimize, "ready", lambda: "OpenMM is not set up")
    ctx = viewer_context(opened)
    dialog = prepare_dialog.PrepareDialog(ctx)
    assert not dialog.minimize.isEnabled() and not dialog.minimize.isChecked()
    assert dialog.minimize_settings() is None
    assert minimize.problem(ctx, "1CRN", MinimizeSettings()) == "OpenMM is not set up"
    dialog.close()


def test_minimize_is_ticked_by_default_when_openmm_is_set_up(opened, fake) -> None:
    dialog = prepare_dialog.PrepareDialog(viewer_context(opened))
    assert dialog.minimize.isEnabled() and dialog.minimize.isChecked()
    assert dialog.minimize_settings() == minimize.last_settings()
    dialog.close()


def test_minimize_needs_a_full_repair(opened, fake) -> None:
    dialog = prepare_dialog.PrepareDialog(viewer_context(opened))
    assert dialog.minimize.isEnabled()
    dialog.minimize.setChecked(True)
    assert dialog.minimize_settings() == minimize.last_settings()
    dialog.fields.caps.setChecked(False)
    assert not dialog.minimize.isEnabled() and dialog.minimize_settings() is None
    assert "Cap Ends" in dialog.minimize.toolTip()
    dialog.close()


def test_the_fields_give_the_settings_they_were_given(qtbot) -> None:
    from chemsuite.ui.widgets.dialogs import ToolDialog

    dialog = ToolDialog(None, "Test")
    qtbot.addWidget(dialog)
    settings = MinimizeSettings(FF19SB, VACUUM, 2.0, 0.45)
    fields = MinimizeFields(dialog.section("Method"), settings)
    assert fields.settings() == settings
    assert MinimizeFields(dialog.section("Other")).settings() == MinimizeSettings()


def test_only_a_prepared_protein_is_minimized(opened, fake) -> None:
    ctx = viewer_context(opened)
    assert minimize.problem(ctx, "1CRN", MinimizeSettings()) == "Prepare 1CRN first"
    dialog = MinimizeDialog(ctx)
    assert dialog.problem() == "Prepare 1CRN first"
    assert minimize.minimize_protein(ctx, "1CRN", MinimizeSettings()) is None
    dialog.close()


def test_prepare_and_minimize_adds_two_proteins_in_one_step(opened, qtbot, fake) -> None:
    table = viewer_context(opened).store
    before = store.as_structure(table.assets["1CRN"].payload)
    prepare(opened, qtbot, MinimizeSettings())
    assert list(table.assets) == ["1CRN", "1CRN-prep", "1CRN-min"]
    assert store.as_structure(table.assets["1CRN"].payload).n_atoms == before.n_atoms
    assert minimize.stage_of(viewer_context(opened), "1CRN-min") == minimize.MINIMIZED
    assert table.assets["1CRN-min"].meta[minimize.DERIVED_FROM] == "1CRN-prep"
    # the newest copy is shown in place of the protein it came from
    assert not shown(opened, "1CRN") and not shown(opened, "1CRN-prep")
    assert shown(opened, "1CRN-min")
    workspace = macromolecule_workspace(viewer_context(opened))
    record = workspace.prepared("1CRN-min")
    assert record is not None and record.minimized is not None
    assert record.minimized.source == "1CRN-prep"
    assert workspace.prepared("1CRN-prep") is not None
    panel = viewer_context(opened).find_panel(REPORT_ID)
    assert isinstance(panel, PrepareReportPanel) and panel.report.protein == "1CRN-min"
    assert any(row.label == "RMSD" for row in panel.report.rows)
    moved = [row.text for row in panel.report.rows if row.text.startswith("Moved")]
    assert moved and all(text.endswith(" Å") for text in moved)  # the distance alone
    assert table.history.undo_label == "Prepare and minimize 1CRN"
    table.undo()
    assert list(table.assets) == ["1CRN"] and shown(opened, "1CRN")


def test_a_report_line_of_a_minimized_copy_shows_where_its_residue_was(opened, qtbot, fake) -> None:
    from chemsuite.apps.viewer.workspace.inspected import BEFORE

    ctx = viewer_context(opened)
    prepare(opened, qtbot, MinimizeSettings())
    session = macromolecule_workspace(ctx).session()
    prep, made = session.display("1CRN-prep"), session.display("1CRN-min")
    s = made.structure
    moved = np.linalg.norm(made.xyz - prep.xyz[prep.structure.indices(s.uid)], axis=1) > 0.1
    residue = int(s.residue_of[np.flatnonzero(moved)[0]])
    prepare_dialog.look_at(ctx, "1CRN-min", residue)
    ghost = session.all_displays()[-1]
    assert ghost.id == BEFORE + "1CRN-min" and ghost in session.scene.displays
    assert np.allclose(ghost.xyz, prep.xyz[prep.structure.indices(ghost.structure.uid)])


def test_a_minimization_that_cannot_run_still_adds_the_prepared_protein(
    opened, qtbot, fake, monkeypatch
) -> None:
    def broken(*_a, **_k):
        raise runner.SimulateError("ff14SB has no template for A/TYR 29\nmore")

    monkeypatch.setattr(minimize, "relax", broken)
    prepare(opened, qtbot, MinimizeSettings())
    assert list(viewer_context(opened).store.assets) == ["1CRN", "1CRN-prep"]
    report = macromolecule_workspace(viewer_context(opened)).report("1CRN-prep")
    assert report is not None
    first = report.rows[0]
    assert first.warn and first.text == "Not minimized: ff14SB has no template for A/TYR 29"


def test_minimize_relaxes_the_protein_in_place(opened, qtbot, fake) -> None:
    ctx = viewer_context(opened)
    prepare(opened, qtbot)
    assert minimize.problem(ctx, "1CRN", MinimizeSettings()) == ""
    before = store.as_structure(ctx.store.assets["1CRN"].payload).xyz()
    wait(qtbot, minimize.minimize_protein(ctx, "1CRN", MinimizeSettings()))
    table = viewer_context(opened).store
    assert list(table.assets) == ["1CRN"]  # the protein itself, relaxed
    assert table.history.undo_label == "Minimize 1CRN"
    s = store.as_structure(table.assets["1CRN"].payload)
    assert not np.array_equal(s.xyz(), before)
    workspace = macromolecule_workspace(ctx)
    record = workspace.prepared("1CRN")
    assert record is not None and record.matches(s) and record.minimized is not None
    report = workspace.report("1CRN")
    assert report is not None and report.rows[0].label == "Energy"
    assert "RMSD" in [row.label for row in report.rows]  # the first run: its own movement
    assert table.undo() == "Minimize 1CRN"
    assert np.array_equal(store.as_structure(table.assets["1CRN"].payload).xyz(), before)


def test_a_minimized_protein_is_minimized_again_and_says_what_moved(opened, qtbot, fake) -> None:
    """The chemist's loop: relax, change the pocket, relax again."""
    ctx = viewer_context(opened)
    prepare(opened, qtbot)
    wait(qtbot, minimize.minimize_protein(ctx, "1CRN", MinimizeSettings()))
    assert minimize.problem(ctx, "1CRN", MinimizeSettings()) == ""  # no longer refused
    wait(qtbot, minimize.minimize_protein(ctx, "1CRN", MinimizeSettings()))
    assert list(ctx.store.assets) == ["1CRN"]
    workspace = macromolecule_workspace(ctx)
    report = workspace.report("1CRN")
    assert report is not None
    labels = [row.label for row in report.rows]
    assert "Moved this run" in labels and "RMSD" not in labels
    # prepared and minimized as two copies: the second run measures the drift from X-prep too
    prepare(opened, qtbot, MinimizeSettings())
    wait(qtbot, minimize.minimize_protein(ctx, "1CRN-min", MinimizeSettings()))
    again = workspace.report("1CRN-min")
    assert again is not None
    assert "Moved from 1CRN-prep" in [row.label for row in again.rows]
    record = workspace.prepared("1CRN-min")
    assert record is not None and record.minimized is not None
    assert record.minimized.source == "1CRN-prep"  # not overwritten by the second run


def test_a_minimized_protein_can_be_prepared_again(opened, qtbot, fake) -> None:
    ctx = viewer_context(opened)
    prepare(opened, qtbot, MinimizeSettings())
    dialog = prepare_dialog.PrepareDialog(ctx)
    dialog.protein.setCurrentIndex(dialog.protein.findData("1CRN-min"))
    assert dialog.problem() == ""
    dialog.close()


def test_an_edit_after_preparing_is_minimized_with_its_new_atoms_free(opened, qtbot, fake) -> None:
    """Minimize is the tool an edit is settled with, so an edited structure is no longer
    refused out of hand; what stops a run now is the force field's own reason for that edit.
    The atoms the edit added are free, since nothing deposited says where they belong."""
    ctx = viewer_context(opened)
    prepare(opened, qtbot)
    s = prepare_dialog.structure_of(ctx, "1CRN")
    assert s is not None
    macromolecule_workspace(ctx).session().edit("Cut", {"1CRN": edit.delete(s, s.name == "OXT")})
    assert minimize.problem(ctx, "1CRN", MinimizeSettings()) == ""  # no blanket refusal
    record = macromolecule_workspace(ctx).prepared("1CRN")
    assert record is not None and not record.matches(prepare_dialog.structure_of(ctx, "1CRN"))
    # what stops this particular edit is the force field's own reason, residue by residue:
    # a chain end without its OXT has no template, and nothing in the document changes
    before = store.as_structure(ctx.store.assets["1CRN"].payload).xyz()
    wait(qtbot, minimize.minimize_protein(ctx, "1CRN", MinimizeSettings()))
    assert list(ctx.store.assets) == ["1CRN"]
    assert np.array_equal(store.as_structure(ctx.store.assets["1CRN"].payload).xyz(), before)

    # a group grown on a residue is new since the preparation, so a minimization leaves it free
    grown = prepare_dialog.structure_of(ctx, "1CRN")
    assert grown is not None and not record.new_in(grown)
    terminal = int(np.flatnonzero(grown.name == "HG1")[0])
    macromolecule_workspace(ctx).session().edit(
        "Group", {"1CRN": groups.place(grown, terminal, "Methyl")}
    )
    after = prepare_dialog.structure_of(ctx, "1CRN")
    assert after is not None
    assert len(record.new_in(after)) == 4  # the carbon and its three hydrogens


def test_a_form_the_hydrogens_no_longer_bear_out_is_read_from_them(prepared_lysozyme) -> None:
    """A residue edited since the preparation can carry hydrogens that disagree with the form
    Prepare recorded. The hydrogens are the truth then, so the form is dropped, the system is
    built from them, and the residue is named for the report."""
    s = prepared_lysozyme.structure
    kept = ~np.isin(s.res_name[s.residue_of], ("PO4", "BME"))  # bond orders only guessed
    s = s.subset(kept)
    states = {s.residue_label(r): form
              for r, form in prepared_lysozyme.states.items()
              if prepared_lysozyme.structure.residue_label(r) in
              {s.residue_label(k) for k in range(s.n_residues)}}  # fmt: skip
    record = PreparedRecord("3HTB", "", states=states)
    his = next(r for r in range(s.n_residues) if s.res_name[r] == "HIS")
    agreed, reread = minimize.spec_of(s, record)
    assert not reread  # the forms as recorded, which the hydrogens bear out
    form = agreed.residues[[r.label for r in agreed.residues].index(s.residue_label(his))].name

    wrong = replace(
        record, states={**states, s.residue_label(his): "HIP" if form != "HIP" else "HID"}
    )
    built, reread = minimize.spec_of(s, wrong)
    assert reread == (s.residue_label(his),)
    again = built.residues[[r.label for r in built.residues].index(s.residue_label(his))].name
    assert again == form  # read from the hydrogens, not from what the record claimed
