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

"""Simulation ▸ Restraints on 1CRN: restraints from the selection and a measurement, the pane, the
marks in the view, and Simulate holding a run with them (MD_PLAN D3)."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import VIEWER
from chemsuite.macromolecule.simulate.restraints import FREEZE_K, HOLD_K
from chemsuite.macromolecule.ui.md_runs import details
from chemsuite.macromolecule.ui.restraints import K_COLUMN, TOOL_ID, RestraintsPanel
from chemsuite.macromolecule.workspace.md_restraints import DISTANCE, FREEZE, HOLD, Restraint
from chemsuite.macromolecule.workspace.session import SET
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.md import restraints, simulate
from tests.gui import gui

from .test_minimise_ui import fake, opened, prepare, wait  # noqa: F401 - fixtures
from .test_simulate_ui import SHORT, dedicated  # noqa: F401 - fixtures

pytestmark = gui


def _residue(shown, number: int) -> np.ndarray:
    s = shown.structure
    return np.isin(s.residue_of, np.flatnonzero(s.res_seq == number))


def test_restraints_is_in_the_viewers_simulation_menu_and_opens_its_pane(opened) -> None:  # noqa: F811
    panel = ToolContext(opened, VIEWER).find_panel("protein")
    menu = next(a.menu() for a in panel.menu_bar.actions() if a.text() == "Simulation")
    menu.aboutToShow.emit()
    texts = [a.text() for a in menu.actions()]
    assert texts.index("Restraints") == texts.index("Build System…") + 1
    next(a for a in menu.actions() if a.text() == "Restraints").trigger()
    pane = ToolContext(opened, VIEWER).find_panel(TOOL_ID)
    assert isinstance(pane, RestraintsPanel) and pane.title() == "Restraints"
    assert tool.RESTRAINTS_ID == TOOL_ID
    assert any(entry.id == TOOL_ID for entry in tool.TOOLS)


def test_holds_freezes_and_distances_come_from_the_viewer(opened) -> None:  # noqa: F811
    ctx = ToolContext(opened, VIEWER)
    session = tool.macromolecule_workspace(ctx).session()
    shown = session.display("1CRN")
    s = shown.structure
    pane = restraints.show_restraints(ctx)
    pane.hold.click()  # nothing selected: nothing added
    assert not len(pane.restraints)

    session.select({"1CRN": _residue(shown, 2)}, SET)
    pane.hold.click()
    pane.freeze.click()
    hold, freeze = pane.restraints
    heavy = _residue(shown, 2) & (s.element != 1)
    assert hold.kind == HOLD and hold.k == HOLD_K and hold.uids == tuple(s.uid[heavy])
    assert freeze.kind == FREEZE and freeze.k == FREEZE_K
    assert pane.table.rowCount() == 2 and pane.title() == "Restraints · 2"
    assert pane.table.item(0, 2).text() == f"{int(heavy.sum())} atoms of A/THR 2"
    assert not pane.table.cellWidget(1, K_COLUMN).isEnabled()  # a freeze's constant is fixed

    # two atoms selected: held at the distance between them now
    ca = np.flatnonzero(s.name == "CA")[[0, 9]]
    two = np.zeros(s.n_atoms, bool)
    two[ca] = True
    session.select({"1CRN": two}, SET)
    pane.distance.click()
    distance = pane.restraints.of("1CRN")[-1]
    now = float(np.linalg.norm(s.xyz(0)[ca[0]] - s.xyz(0)[ca[1]]))
    assert distance.kind == DISTANCE and distance.target == pytest.approx(round(now, 1))
    assert pane.table.item(2, 2).text() == "A/THR 1/CA – A/ARG 10/CA"

    # nothing selected: the last distance measured
    session.select({}, SET)
    pair = (("1CRN", int(s.uid[ca[1]])), ("1CRN", int(s.uid[ca[0]])))
    session.measurements.append(pair)
    measured = restraints.add_distance(ctx)
    assert measured is not None and measured.uids == (int(s.uid[ca[1]]), int(s.uid[ca[0]]))


def test_a_constant_changed_in_the_pane_is_kept_and_the_marks_follow(opened) -> None:  # noqa: F811
    ctx = ToolContext(opened, VIEWER)
    workspace = tool.macromolecule_workspace(ctx)
    s = workspace.session().display("1CRN").structure
    ca = np.flatnonzero(s.name == "CA")
    kept = workspace.md_restraints
    held = kept.add(Restraint("", "1CRN", HOLD, (int(s.uid[ca[3]]),), HOLD_K))
    kept.add(Restraint("", "1CRN", DISTANCE, (int(s.uid[ca[0]]), int(s.uid[ca[5]])), 10.0, 7.5))
    pane = restraints.show_restraints(ctx)
    spin = pane.table.cellWidget(0, K_COLUMN)
    spin.setValue(25.0)
    assert kept.get(held.key).k == 25.0
    assert pane.table.cellWidget(0, K_COLUMN) is spin  # not rebuilt under the hand typing
    overlay = ctx.find_panel("protein").overlay
    marks = overlay.marks()
    assert [(m.kind, len(m.points)) for m in marks] == [(HOLD, 1), (DISTANCE, 2)]
    assert marks[1].text == "→ 7.5 Å"
    pane.table.selectRow(0)
    pane.remove.click()
    assert [r.kind for r in kept] == [DISTANCE] and pane.table.rowCount() == 1


def test_simulate_refuses_atoms_the_run_lacks_and_records_what_held_it(
    opened,  # noqa: F811
    qtbot,
    dedicated,  # noqa: F811
) -> None:
    ctx = ToolContext(opened, VIEWER)
    prepare(opened, qtbot)
    workspace = tool.macromolecule_workspace(ctx)
    s = workspace.session().display("1CRN").structure
    kept = workspace.md_restraints
    gone = kept.add(Restraint("", "1CRN", HOLD, (int(s.uid[0]), 10_000_000), HOLD_K))
    why = simulate.problem(ctx, "1CRN", SHORT)
    assert why == "Hold A/THR 1/N (1 missing): 1 atom not in the run"
    kept.remove(gone.key)
    ca = np.flatnonzero(s.name == "CA")
    kept.add(Restraint("", "1CRN", DISTANCE, (int(s.uid[ca[0]]), int(s.uid[ca[5]])), 10.0, 7.5,
                       0.5))  # fmt: skip
    assert simulate.problem(ctx, "1CRN", SHORT) == ""
    job = simulate.simulate_protein(ctx, "1CRN", SHORT)
    wait(qtbot, job)
    (record,) = workspace.md_runs
    assert record.spec["restraints"][0]["kind"] == DISTANCE
    assert dict(details(record))["Restraint"] == (
        "Distance A/THR 1/CA – A/SER 6/CA, 10 kcal/mol/Å² at 7.5 ± 0.5 Å"
    )
