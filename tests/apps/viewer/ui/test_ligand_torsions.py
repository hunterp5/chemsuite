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

"""The viewer's torsion mode: collars on each shown ligand, hover, a click for the details."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QMouseEvent

from chemsuite.apps.viewer.ui.torsions import TORSIONS
from chemsuite.apps.viewer.workspace.events import Event
from chemsuite.core.assets import AssetStore
from chemsuite.core.jobs import CancelToken

from .test_protein_ui import action_in, add_protein, menu_of


@pytest.fixture
def panel(qtbot, monkeypatch):
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    table = AssetStore()
    add_protein(table, "3BE2", "3be2.cif.gz")  # VEGFR2 with a type II inhibitor
    widget = MacromoleculePanel(table)
    qtbot.addWidget(widget)
    widget.resize(900, 600)
    widget.view.resize(600, 400)
    return widget


class _Lane:
    """A runner that holds each job until the test lets it finish, as the quick lane would."""

    def __init__(self) -> None:
        self.waiting: list[tuple] = []
        self.options: list[dict] = []  # what each job asked its lane for

    def run(self, _label, work, done, **options):
        self.waiting.append((work, done))
        self.options.append(options)
        self.last = SimpleNamespace(done=Event())
        return self.last

    def finish(self, canceled: bool = False) -> int:
        """Run every job waiting and deliver its result, as the window's thread would; with
        *canceled*, end each without one, as a cancel or a refusal does."""
        waiting, self.waiting = self.waiting, []
        for work, done in waiting:
            job = SimpleNamespace(cancel_token=CancelToken(), report=lambda *_a: None)
            result = work(job)
            if not canceled:
                done(result)
        self.last.done.emit()
        return len(waiting)


@pytest.fixture
def scans(monkeypatch):
    """Every scan asked for, with the engine itself stubbed: it has its own tests
    (tests/chem/torsions/test_energy.py) and a real scan costs seconds a bond."""
    from chemsuite.apps.viewer.ui import torsions as mode
    from chemsuite.chem.torsions import histogram
    from chemsuite.chem.torsions.energy import Profile

    asked: list[tuple] = []

    def fake(mol, torsion, library, conf_id=-1, **kwargs):
        asked.append((mol, torsion.bond))
        return Profile(torsion.bond, np.linspace(0.0, 4.0, histogram.BINS), "MMFF94")

    monkeypatch.setattr(mode, "for_torsion", fake)
    return asked


@pytest.fixture
def scanning(qtbot, monkeypatch, scans):
    """A panel whose torsion scans wait in a held lane, and that lane."""
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    table = AssetStore()
    add_protein(table, "3BE2", "3be2.cif.gz")
    lane = _Lane()
    widget = MacromoleculePanel(table, run=lane.run)
    qtbot.addWidget(widget)
    widget.resize(900, 600)
    widget.view.resize(600, 400)
    widget.torsions.set_on(True)
    return widget, lane


def _release(x: float, y: float, modifiers=Qt.KeyboardModifier.NoModifier) -> QMouseEvent:
    return QMouseEvent(QEvent.Type.MouseButtonRelease, QPointF(x, y), QPointF(x, y),
                       Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton, modifiers)  # fmt: skip


def test_view_torsions_draws_a_collar_on_each_rotatable_bond_of_the_ligand(panel) -> None:
    assert TORSIONS not in panel.view.mesh_names
    action_in(menu_of(panel, "Ligand"), "Torsions").trigger()
    assert panel.torsions.on and len(panel.torsions.drawn) >= 5
    assert TORSIONS in panel.view.mesh_names
    assert action_in(menu_of(panel, "Ligand"), "Torsions").isChecked()
    assert not panel.torsions.pane.isVisibleTo(panel)  # nothing picked yet
    action_in(menu_of(panel, "Ligand"), "Torsions").trigger()
    assert TORSIONS not in panel.view.mesh_names and not panel.torsions.drawn


def test_a_click_on_a_collar_shows_the_bond_and_its_histogram(panel) -> None:
    panel.torsions.set_on(True)
    view = panel.view
    view.reset_view()
    centers = view._collars[0]
    xy, depth = view.camera.project(centers, view.width(), view.height())
    front = int(np.argmin(depth))
    assert view.collar_at(*xy[front]) == front
    picked = []
    view.collarClicked.connect(picked.append)
    assert view.claim_click(_release(*xy[front]), False) and picked == [front]
    shifted = _release(*xy[front], Qt.KeyboardModifier.ShiftModifier)
    assert not view.claim_click(shifted, False)  # Shift still selects through it
    collar = panel.torsions.drawn[front]
    assert panel.torsions.picked == collar.key
    assert panel.torsions.pane.isVisibleTo(panel)
    b, c = (str(collar.structure.name[a]) for a in collar.grades.bonds[collar.k])
    assert f"{b}–{c}" in panel.torsions.plot.label[0]
    assert "Total strain" in panel.torsions.summary.text()
    panel._escape()  # Escape puts the pick down before it clears a selection
    assert panel.torsions.picked is None and not panel.torsions.pane.isVisibleTo(panel)


def test_hovering_a_collar_names_its_bond_before_the_atom_under_it(panel) -> None:
    panel.torsions.set_on(True)
    panel.view.collarHovered.emit(0)
    bond = panel.status.detail.text()
    assert bond.startswith("A/") and "Strain" in bond
    atom = int(panel.torsions.drawn[0].grades.bonds[0][0])  # the pointer reaches an atom too
    panel.session.hover(atom)
    assert panel.status.detail.text() == bond
    panel.view.collarHovered.emit(-1)  # off the collar: the atom's line comes back
    assert panel.status.detail.text() == panel.atom_detail and "3BE2" in panel.atom_detail
    panel.session.hover(-1)
    assert panel.status.detail.text() == ""


def test_the_mode_and_the_bond_picked_are_kept_with_the_view(panel, qtbot) -> None:
    panel.torsions.set_on(True)
    panel.torsions.clicked(1)
    saved = panel.view_state()
    assert saved["torsions"] is True and saved["torsion_bond"] == list(panel.torsions.picked)
    panel.torsions.set_on(False)
    panel.set_view_state(saved)
    assert panel.torsions.on and list(panel.torsions.picked) == saved["torsion_bond"]
    assert panel.torsions.pane.isVisibleTo(panel)
    panel.set_view_state({**saved, "torsion_bond": ["3BE2", "x", 2]})  # not a bond: none picked
    assert panel.torsions.on and panel.torsions.picked is None


def test_a_pose_gets_collars_and_the_ligand_faded_behind_it_none(panel) -> None:
    from rdkit import Chem

    from chemsuite.apps.viewer.ligands import molecules

    s = panel.session.display("3BE2").structure
    (residue,) = molecules.ligand_residues(s)
    mol = Chem.AddHs(molecules.to_mol(s, int(residue)).mol, addCoords=True)
    panel.torsions.set_on(True)
    crystal = len(panel.torsions.drawn)
    assert panel.session.show_pose("3BE2", mol)
    shown = {c.protein for c in panel.torsions.drawn}
    assert shown == {panel.session.pose.id} and len(panel.torsions.drawn) == crystal
    assert not any(c.grades.guessed for c in panel.torsions.drawn)  # read with its SMILES


def test_picking_a_bond_scans_its_strain_profile_onto_the_plot(scanning, scans) -> None:
    """The curve is drawn over the picked bond's histogram once its scan lands, and the scan
    reads the molecule the grades were read from."""
    panel, lane = scanning
    panel.torsions.clicked(0)
    assert panel.torsions.plot.profile is None  # nothing until the scan comes back
    collar = panel.torsions.picked_collar()
    assert lane.finish() == 1
    assert scans and scans[0][1] == collar.grades.graded[collar.k].torsion.bond
    assert panel.torsions.plot.profile is not None
    assert panel.torsions.profile_of(collar) is panel.torsions.plot.profile


def test_a_scanned_profile_survives_a_redraw_and_is_not_scanned_twice(scanning, scans) -> None:
    panel, lane = scanning
    panel.torsions.clicked(0)
    lane.finish()
    first = panel.torsions.plot.profile
    panel.torsions.draw()  # as any scene change does
    assert panel.torsions.plot.profile is first
    panel.torsions.scan_picked()
    assert lane.waiting == [] and len(scans) == 1  # the one it has is the one it needs


def test_a_regraded_ligand_drops_its_curve_and_a_late_scan_is_thrown_away(scanning, scans) -> None:
    """A playing run regrades every frame, so a curve scanned on the frame before is gone: its
    geometry is. A scan that lands after the regrade is dropped rather than drawn on it."""
    panel, lane = scanning
    panel.torsions.clicked(0)
    collar = panel.torsions.picked_collar()
    panel.torsions._grades = {}  # as another frame's structure does
    panel.torsions.draw()
    assert lane.finish() == 1  # the scan started before the regrade lands now
    assert panel.torsions.plot.profile is None
    assert panel.torsions.profile_of(panel.torsions.picked_collar()) is None
    assert panel.torsions._profiles == {}  # and nothing is kept against the old grades
    assert collar.grades is not panel.torsions.picked_collar().grades


def test_a_canceled_scan_lets_the_next_pick_scan(scanning, scans) -> None:
    panel, lane = scanning
    panel.torsions.clicked(0)
    lane.waiting.clear()
    lane.last.done.emit()  # canceled from the Log: it ends with no result
    panel.torsions.scan_picked()
    assert len(lane.waiting) == 1


def test_a_redraw_never_starts_a_scan(scanning, scans) -> None:
    """Only a pick scans: a scan a frame would finish none of them."""
    panel, lane = scanning
    panel.torsions.draw()
    panel.torsions.draw()
    assert lane.waiting == [] and scans == []
    panel.torsions.clicked(0)
    assert len(lane.waiting) == 1
    panel.torsions.draw()
    assert len(lane.waiting) == 1  # still the one the pick started


def test_a_panel_with_no_runner_shows_the_histogram_and_no_curve(panel, scans) -> None:
    """A scan takes seconds, so a panel built without a runner never blocks on one."""
    panel.torsions.set_on(True)
    panel.torsions.clicked(0)
    assert panel.torsions.pane.isVisibleTo(panel)
    assert panel.torsions.plot.hist is not None
    assert panel.torsions.plot.profile is None and scans == []


# -- Scan with GFN2 (docs/QM_PLAN.md X4b) ------------------------------------------------------
@pytest.fixture
def gfn2(monkeypatch):
    """A stand-in for the GFN2 scan and for finding xtb: the walk itself has its own tests
    (tests/chem/torsions/test_gfn2.py), and a real one is 24 s a bond."""
    from chemsuite.apps.viewer.ui import torsions as mode
    from chemsuite.chem.torsions import histogram
    from chemsuite.chem.torsions.energy import Profile

    asked: list[dict] = []

    def fake(mol, torsion, program, library=None, conf_id=-1, **kwargs):
        asked.append({"bond": torsion.bond, **kwargs})
        energies = np.linspace(4.0, 0.0, histogram.BINS)  # the mirror of MMFF94's, to tell apart
        return Profile(torsion.bond, energies, mode.gfn2.labeled(kwargs["options"].solvent))

    monkeypatch.setattr(mode.gfn2, "for_torsion", fake)
    monkeypatch.setattr(mode.xtb, "program", lambda threads=1: object())
    return asked


def test_gfn2_is_offered_on_a_picked_bond_and_draws_over_the_force_field_s_curve(
    scanning, scans, gfn2
) -> None:
    """Both curves: what the two methods disagree about is the reason for having asked
    (docs/qm/x4-review.md gate 3)."""
    from chemsuite.ui.shell.jobs import QUEUE

    panel, lane = scanning
    assert panel.torsions.gfn2.button.isHidden()  # nothing picked
    panel.torsions.clicked(0)
    lane.finish()
    force_field = panel.torsions.plot.profile
    assert not panel.torsions.gfn2.button.isHidden()
    panel.torsions.gfn2.actions[""].trigger()
    assert lane.options[-1]["lane"] == QUEUE  # a minute of xtb is queued, counted and cancellable
    assert lane.options[-1]["background"] is False and lane.options[-1]["counted"] is True
    assert lane.finish() == 1
    assert gfn2 and gfn2[-1]["cancel"] is not None and gfn2[-1]["progress"] is not None
    assert panel.torsions.plot.profile.method == "GFN2-xTB"
    assert panel.torsions.plot.beside is force_field
    assert "GFN2-xTB" in panel.torsions.plot.toolTip()


def test_a_curve_in_water_is_drawn_over_the_gas_phase_one(scanning, scans, gfn2) -> None:
    """In water first it goes over the force field's; once the gas phase is scanned too, over
    that, whichever was asked for last. With both, there is nothing left to offer."""
    panel, lane = scanning
    panel.torsions.clicked(0)
    lane.finish()
    offer, plot = panel.torsions.gfn2, panel.torsions.plot
    force_field = plot.profile
    offer.actions["water"].trigger()
    assert not offer.actions["water"].isVisible()  # being scanned
    assert offer.actions[""].isVisible()
    lane.finish()
    assert gfn2[-1]["options"].solvent == "water"
    assert plot.profile.method == "GFN2-xTB in water (ALPB)"
    assert plot.beside is force_field
    offer.actions[""].trigger()
    lane.finish()
    assert gfn2[-1]["options"].solvent == ""
    assert (plot.profile.method, plot.beside.method) == ("GFN2-xTB in water (ALPB)", "GFN2-xTB")
    assert offer.button.isHidden()
    panel.torsions._grades = {}  # another frame: both belong to geometry that is gone
    panel.torsions.draw()
    assert not any(panel.torsions._gfn2.values())


def test_gfn2_is_not_offered_where_there_is_no_xtb(scanning, scans, gfn2, monkeypatch) -> None:
    """The button is hidden rather than offered and failed: xtb is set up in Settings."""
    from chemsuite.apps.viewer.ui import torsions as mode
    from chemsuite.chem.qm.errors import NotInstalled

    def absent(threads=1):
        raise NotInstalled("xtb was not found.")

    monkeypatch.setattr(mode.xtb, "program", absent)
    panel, lane = scanning
    panel.torsions.clicked(0)
    lane.finish()
    assert panel.torsions.plot.profile is not None
    assert panel.torsions.gfn2.button.isHidden()


def test_a_cancelled_gfn2_scan_leaves_the_force_field_s_curve_and_offers_it_again(
    scanning, scans, gfn2
) -> None:
    panel, lane = scanning
    panel.torsions.clicked(0)
    lane.finish()
    force_field = panel.torsions.plot.profile
    panel.torsions.gfn2.actions[""].trigger()
    assert lane.finish(canceled=True) == 1  # the job ends with no result, as a cancel does
    assert panel.torsions.plot.profile is force_field
    assert panel.torsions.plot.beside is None
    assert not panel.torsions.gfn2.button.isHidden()  # offered again


def test_a_regraded_ligand_drops_its_gfn2_curve_with_the_force_field_s(
    scanning, scans, gfn2
) -> None:
    """A curve belongs to the geometry it was scanned on, whichever method drew it."""
    panel, lane = scanning
    panel.torsions.clicked(0)
    lane.finish()
    panel.torsions.gfn2.actions[""].trigger()
    lane.finish()
    assert panel.torsions.plot.profile.method == "GFN2-xTB"
    panel.torsions._grades = {}  # as another frame's structure does
    panel.torsions.draw()
    assert not any(
        panel.torsions._gfn2.values()
    )  # dropped for the same reason
    assert panel.torsions._profiles == {}
    assert panel.torsions.plot.profile is None
