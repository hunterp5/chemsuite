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
"""The Browser's torsion mode: collars graded on the structure; the picked bond's details and
histogram under the view."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import Qt
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from tests.gui import gui

pytestmark = gui

ATOMS = {1: 14, 2: 14, 3: 12, 4: 14}  # each row's atoms, with every hydrogen


@pytest.fixture(autouse=True)
def gpu(monkeypatch):
    """The offscreen platform cannot draw 3D; the scene is built all the same."""
    from chemsuite.apps.table.browser.panel import StructureViewer

    monkeypatch.setattr(StructureViewer, "_failed", lambda self, *_: None)


def _posed(smiles: str, quad: tuple[int, int, int, int], *angles: float) -> Chem.Mol:
    """*smiles* with one conformer per angle of the dihedral *quad*."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, len(angles), randomSeed=5)
    for conformer, angle in zip(mol.GetConformers(), angles, strict=True):
        rdMolTransforms.SetDihedralDeg(conformer, *quad, angle)
    return mol


@pytest.fixture
def poses(window):
    """Rows: anti butane, eclipsed butane, trans N-methylacetamide, and butane in three
    conformers (anti, gauche, eclipsed), all in 3D."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.core.mols import mol_to_blob

    smiles = ["CCCC", "CCCC", "CC(=O)NC", "CCCC"]
    mols = [
        _posed("CCCC", (0, 1, 2, 3), 180.0),
        _posed("CCCC", (0, 1, 2, 3), 0.0),
        _posed("CC(=O)NC", (2, 1, 3, 4), 0.0),
        _posed("CCCC", (0, 1, 2, 3), 180.0, 60.0, 0.0),
    ]
    table = Table()
    table.add_rows({"ID": ["anti", "eclipsed", "amide", "three"], "SMILES": smiles}, undoable=False)
    column = StructureColumn.from_parsed([mol_to_blob(m) for m in mols], smiles)
    table.add_column("Pose", column)
    table.history.mark_clean()
    window._install(Workspace(table))
    window.resize(1000, 700)
    window.show()
    return window


def _open(host, qtbot, oid: int = 1):
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.browser.tool import open_viewer

    panel = open_viewer(ToolContext(host), "3d", at=oid, column="Pose")
    qtbot.waitUntil(lambda: panel.oid == oid and len(panel.renderer.scene) == ATOMS[oid])
    return panel


def _grades(panel) -> list[str]:
    from chemsuite.chem.torsions.graded import GRADE_NAMES

    return [GRADE_NAMES[g.score.grade] for g in panel.torsions.graded]


def _pick(panel, index: int = 0) -> None:
    """Pick the bond graded *index*-th (worst first), as a click on it does."""
    panel.torsions.set_picked(panel.torsions.graded[index].torsion.bond)
    panel.refresh()


def _collars(panel) -> np.ndarray:
    """The last cylinders drawn: one collar per graded bond."""
    return panel.renderer.scene.cylinders[-len(panel.torsions.graded) :]


def test_the_mode_is_off_until_asked_for(poses, qtbot) -> None:
    panel = _open(poses, qtbot)
    assert not panel.torsions.on
    assert not panel.torsions.pane.isVisible()
    assert panel.torsions.graded == []


@pytest.mark.parametrize(("oid", "grade"), [(1, "Green"), (2, "Red"), (3, "Green")])
def test_each_bond_is_graded_and_its_collar_colored(poses, qtbot, oid: int, grade: str) -> None:
    from chemsuite.chem.torsions.graded import COLORS

    panel = _open(poses, qtbot, oid)
    before = len(panel.renderer.scene.cylinders)
    panel.torsions.action.setChecked(True)
    assert panel.torsions.pane.isVisible()
    assert _grades(panel) == [grade]
    assert len(panel.renderer.scene.cylinders) == before + 1  # one collar, no atoms added
    assert len(panel.renderer.scene) == ATOMS[oid]
    expected = COLORS[panel.torsions.graded[0].score.grade]
    assert np.allclose(_collars(panel)[0, 8:11], expected)


def test_picking_a_bond_widens_its_collar_and_shows_its_histogram(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 2)
    panel.torsions.action.setChecked(True)
    plain = float(_collars(panel)[0, 3])
    assert panel.torsions.plot.hist is None
    assert not panel.torsions.plot.isVisible()  # the total alone until a bond is picked
    strain = panel.torsions.graded[0].score.strain
    assert panel.torsions.summary.text() == f"Total strain <b>{strain:.1f}</b>"
    _pick(panel)
    assert panel.torsions.plot.isVisible() and not panel.torsions.bond.isVisible()
    assert panel.torsions.plot.label[1] == f"Strain {strain:.2f}"
    assert panel.torsions.plot.toolTip().startswith("Red\n")  # the rest is in the tooltip
    assert " seen\n" in panel.torsions.plot.toolTip()
    assert panel.torsions.picked_bond() == panel.torsions.graded[0].torsion.bond
    assert float(_collars(panel)[0, 3]) > plain
    assert panel.torsions.plot.hist is not None
    assert panel.torsions.plot.angle == pytest.approx(panel.torsions.graded[0].score.angle)


def test_the_bond_picked_is_dropped_on_another_row(poses, qtbot) -> None:
    """Rows 1 and 2 are both butane: the same atom indices are another molecule's bond."""
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    plain = float(_collars(panel)[0, 3])
    assert panel.torsions.picked_bond() is not None
    panel.go_by(1)
    qtbot.waitUntil(lambda: panel.oid == 2)
    panel.refresh()
    assert panel.torsions.picked_bond() is None
    assert panel.torsions.bond.text() == ""
    assert float(_collars(panel)[0, 3]) < plain  # not widened
    assert panel.torsions.plot.hist is None


def test_collars_only_on_a_single_conformer(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    assert panel.torsions.graded
    panel.overlay_action.setChecked(True)
    panel.refresh()
    assert panel.torsions.graded == []
    assert panel.torsions.summary.text() == ""


def test_the_tooltip_names_atoms_as_the_pane_does(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 3)
    panel.torsions.action.setChecked(True)
    scene = panel.renderer.scene
    first = next(i for i in range(len(scene.atom_index)) if int(scene.atom_index[i]) == 1)
    assert panel.describe_atom(first) == "C1"  # atom 1 of the amide, counted from zero
    _pick(panel)
    assert panel.torsions.plot.label[0].startswith("C1–N3  ")


def test_clicking_an_atom_picks_the_bond_through_it(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    scene = panel.renderer.scene
    atom = int(np.flatnonzero(scene.atom_index == 1)[0])  # butane's C1
    panel._clicked(atom, Qt.KeyboardModifier.NoModifier)
    assert set(panel.torsions.picked_bond()) == {1, 2}
    assert panel.torsions.plot.hist is not None


def test_2d_hides_the_pane(poses, qtbot) -> None:
    panel = _open(poses, qtbot)
    panel.torsions.action.setChecked(True)
    panel.set_mode("2d")
    assert not panel.torsions.pane.isVisible()
    panel.set_mode("3d")
    assert panel.torsions.pane.isVisible()


def test_state_round_trip(poses, qtbot) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.browser.tool import open_viewer

    panel = _open(poses, qtbot, 3)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    state = panel.state()
    assert state["torsions"] is True and state["torsion_bond"] is not None
    bond = tuple(state["torsion_bond"])

    reopened = open_viewer(ToolContext(poses), "3d", state={**state, "torsion_bond": list(bond)})
    qtbot.waitUntil(lambda: len(reopened.renderer.scene) == ATOMS[3])
    reopened.refresh()
    assert reopened.torsions.on and reopened.torsions.pane.isVisible()
    assert reopened.torsions.picked_bond() == bond


def _angle(panel) -> float:
    from chemsuite.chem.torsions.graded import signed

    return round(signed(panel.torsions.picked().score.angle))


def test_dragging_the_plot_turns_the_bond_on_a_copy(poses, qtbot) -> None:
    from chemsuite.chem.torsions.graded import COLORS

    table = poses.workspace.table
    stored = table.cell("Pose", 2)
    panel = _open(poses, qtbot, 2)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    assert _grades(panel) == ["Red"] and not panel.torsions.reset.isVisible()
    panel.torsions.plot.dragged.emit(180.0)  # eclipsed turned anti
    assert _grades(panel) == ["Green"] and _angle(panel) == 180
    assert np.allclose(_collars(panel)[0, 8:11], COLORS["green"])
    assert panel.torsions.reset.isVisible()
    assert panel.torsions.plot.angle == pytest.approx(180.0)
    assert table.cell("Pose", 2) == stored  # the table is untouched
    panel.torsions.reset.click()
    assert _grades(panel) == ["Red"] and not panel.torsions.reset.isVisible()


def test_the_plot_maps_its_width_to_angles(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 1)
    plot = panel.torsions.plot
    plot.resize(376, 140)  # 8 px margins: 360 px across
    assert plot.angle_at(8 + 180) == pytest.approx(0.0)
    assert plot.angle_at(8 + 270) == pytest.approx(90.0)
    assert plot.angle_at(8 + 90) == pytest.approx(270.0)  # -90°
    assert plot.angle_at(-50) == pytest.approx(180.0)  # clamped at the left end


def test_a_turn_is_dropped_on_another_bond_conformer_or_row(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 4)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    panel.torsions.plot.dragged.emit(100.0)
    assert panel.torsions.turn() is not None
    panel.step(1)  # another conformer
    assert panel.torsions.turn() is None and _angle(panel) == 60
    panel.torsions.plot.dragged.emit(100.0)
    panel.go_by(-1)  # another row
    qtbot.waitUntil(lambda: panel.oid == 3)
    panel.refresh()
    assert panel.torsions.turn() is None


def test_the_row_s_conformers_are_ticks_on_the_plot(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 4)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    plot = panel.torsions.plot
    assert sorted(round(float(a)) % 360 for a in plot.ticks) == [0, 60, 180]
    assert (
        "1 / 3 conformers green" in panel.torsions.plot.toolTip()
    )  # gauche is amber, eclipsed red
    panel2 = _open(poses, qtbot, 1)  # one conformer: no ticks
    panel2.torsions.action.setChecked(True)
    _pick(panel2)
    assert (
        len(panel2.torsions.plot.ticks) == 0
        and "conformers green" not in panel2.torsions.plot.toolTip()
    )


def test_a_turn_is_saved_with_the_document(poses, qtbot) -> None:
    import json

    panel = _open(poses, qtbot, 2)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    panel.torsions.plot.dragged.emit(170.0)
    state = json.loads(json.dumps(panel.state()))
    assert state["torsion_turn"][1] == pytest.approx(170.0)
    panel.torsions.reset.click()
    panel.set_state(state)
    panel.refresh()
    assert _grades(panel) == ["Green"] and _angle(panel) == 170
    panel.torsions.set_turn(["junk", None])  # anything else is no turn
    assert panel.torsions.turn() is None


def _ray_at(panel, bond: tuple[int, int], away: float = 0.0):
    """A ray straight at *bond*'s middle (offset *away* Å sideways), from 20 Å off."""
    xyz = panel.torsions._xyz
    b, c = xyz[bond[0]], xyz[bond[1]]
    axis = (c - b) / np.linalg.norm(c - b)
    normal = np.cross(axis, [0.0, 0.0, 1.0] if abs(axis[2]) < 0.9 else [1.0, 0.0, 0.0])
    normal /= np.linalg.norm(normal)
    side = np.cross(axis, normal)
    target = (b + c) / 2 + away * side
    return target + 20 * normal, -normal


def test_clicking_a_bond_picks_it(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 2)
    panel.torsions.action.setChecked(True)
    bond = panel.torsions.graded[0].torsion.bond
    origin, direction = _ray_at(panel, bond)
    assert not panel.torsions.claim(origin, direction, 5.0)  # an atom is nearer: not taken
    assert panel.torsions.picked_bond() is None
    assert not panel.torsions.claim(*_ray_at(panel, bond, away=1.0), np.inf)  # a miss
    assert panel.torsions.claim(origin, direction, np.inf)
    assert panel.torsions.picked_bond() == bond
    assert panel.torsions.plot.toolTip().startswith("Red") and panel.torsions.plot.hist is not None
    panel.measure_action.setChecked(True)  # measuring keeps its clicks
    assert not panel.renderer.click_claimer(origin, direction, np.inf)


# -- Fix Bad Torsions ---------------------------------------------------------------------------
def test_fix_turns_the_red_bonds_on_a_copy_and_reset_puts_them_back(poses, qtbot) -> None:
    from chemsuite.chem.torsions.graded import COLORS

    table = poses.workspace.table
    stored = table.cell("Pose", 2)
    panel = _open(poses, qtbot, 2)  # eclipsed butane
    panel.torsions.action.setChecked(True)
    _pick(panel)
    assert _grades(panel) == ["Red"]
    assert panel.torsions.fix.isVisible() and not panel.torsions.reset.isVisible()

    panel.torsions.fix.click()
    assert _grades(panel) == ["Green"]
    assert abs(_angle(panel)) > 100  # eclipsed turned to anti
    assert np.allclose(_collars(panel)[0, 8:11], COLORS["green"])
    assert table.cell("Pose", 2) == stored  # the table is untouched
    assert not panel.torsions.fix.isVisible()  # nothing left to fix
    assert panel.torsions.reset.isVisible()

    panel.torsions.reset.click()
    assert _grades(panel) == ["Red"] and panel.torsions.fix.isVisible()
    assert not panel.torsions.reset.isVisible()


def test_fix_is_offered_only_where_a_bond_is_red(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 1)  # anti butane: green
    panel.torsions.action.setChecked(True)
    _pick(panel)
    assert _grades(panel) == ["Green"]
    assert not panel.torsions.fix.isVisible()


def test_a_fix_is_dropped_on_another_conformer_or_row(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 4)  # anti, gauche, eclipsed
    panel.torsions.action.setChecked(True)
    _pick(panel)
    panel.step(2)  # the eclipsed conformer
    assert _grades(panel) == ["Red"]
    panel.torsions.fix.click()
    assert panel.torsions.fixed() and _grades(panel) == ["Green"]
    panel.step(-1)  # another conformer
    assert not panel.torsions.fixed()
    panel.go_by(-1)  # another row
    qtbot.waitUntil(lambda: panel.oid == 3)
    panel.refresh()
    assert not panel.torsions.fixed()


def test_dragging_puts_a_fixed_conformer_back(poses, qtbot) -> None:
    panel = _open(poses, qtbot, 2)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    panel.torsions.fix.click()
    assert panel.torsions.fixed()
    panel.torsions.plot.dragged.emit(60.0)  # one what-if at a time
    assert not panel.torsions.fixed()
    assert _angle(panel) == 60 and panel.torsions.turn() is not None


def test_a_fix_is_saved_with_the_document(poses, qtbot) -> None:
    import json

    panel = _open(poses, qtbot, 2)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    panel.torsions.fix.click()
    state = json.loads(json.dumps(panel.state()))
    assert state["torsion_fixed"] is True
    panel.torsions.reset.click()
    assert _grades(panel) == ["Red"]
    panel.set_state(state)
    panel.refresh()
    assert _grades(panel) == ["Green"] and panel.torsions.fixed()
    panel.torsions.set_fixed("junk")  # anything but True is no fix
    assert not panel.torsions.fixed()


def _scanned(panel, qtbot):
    """Wait for the picked bond's scan, which runs off the window's thread."""
    qtbot.waitUntil(lambda: panel.torsions.plot.profile is not None, timeout=60_000)
    return panel.torsions.plot.profile


def test_picking_a_bond_scans_its_strain_profile(poses, qtbot) -> None:
    """Butane's bond picked: the plot is given the molecule's own energy at each angle, anti
    lowest and eclipsed well above it."""
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    assert panel.torsions.plot.profile is None
    _pick(panel)
    profile = _scanned(panel, qtbot)
    assert profile.method == "MMFF94"
    assert profile.at(180.0) < profile.at(0.0)


def test_another_conformer_is_scanned_while_the_last_one_s_scan_still_runs(poses, qtbot) -> None:
    """A scan belongs to the conformer it started on. Stepping to another conformer while one is
    still running must start that conformer's own scan: keyed on the bond alone, the new
    conformer was left with no profile at all, since the stale scan's result is thrown away."""
    import threading

    from chemsuite.apps.table.browser import torsions as mode

    held, real = threading.Event(), mode.for_torsion
    calls = []

    def slow(*args, **kwargs):
        calls.append(args)
        if len(calls) == 1:  # the first conformer's scan waits until the test lets it finish
            held.wait(30.0)
        return real(*args, **kwargs)

    monkey = pytest.MonkeyPatch()
    monkey.setattr(mode, "for_torsion", slow)
    try:
        panel = _open(poses, qtbot, 4)  # butane in three conformers
        panel.torsions.action.setChecked(True)
        _pick(panel)
        qtbot.waitUntil(lambda: len(calls) == 1)  # the first scan is in flight and held
        panel.step(1)  # another conformer, while it runs
        qtbot.waitUntil(lambda: len(calls) == 2)  # the new conformer is scanned on its own
        held.set()
        assert _scanned(panel, qtbot) is not None
    finally:
        held.set()
        monkey.undo()


def test_a_scanned_profile_is_kept_until_the_row_changes(poses, qtbot) -> None:
    """The scan costs a second or two, so picking the same bond again must not run it again."""
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    first = _scanned(panel, qtbot)
    panel.torsions.fill()
    assert panel.torsions.plot.profile is first
    panel.torsions._profiles.clear()  # as another row does
    panel.torsions.fill()
    assert panel.torsions.plot.profile is None  # scanned again, and not shown until it lands
    assert _scanned(panel, qtbot) is not first


# -- Scan with GFN2 (docs/QM_PLAN.md X4b) ------------------------------------------------------
@pytest.fixture
def gfn2(monkeypatch):
    """A stand-in for the GFN2 scan and for finding xtb: the walk itself has its own tests
    (tests/chem/torsions/test_gfn2.py), and a real one is 24 s a bond."""
    from chemsuite.apps.table.browser import torsions as mode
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


def _offered(panel) -> list[str]:
    return [s for s, action in panel.torsions.gfn2.actions.items() if action.isVisible()]


def test_gfn2_is_offered_only_on_a_picked_bond_and_only_once_it_is_scanned(
    poses, qtbot, gfn2
) -> None:
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    assert not panel.torsions.gfn2.button.isVisible()  # nothing picked
    _pick(panel)
    _scanned(panel, qtbot)  # MMFF94's own curve, as always
    assert panel.torsions.gfn2.button.isVisible()
    panel.torsions.gfn2.actions[""].trigger()
    qtbot.waitUntil(lambda: panel.torsions.plot.profile.method == "GFN2-xTB", timeout=60_000)
    assert _offered(panel) == ["water"]  # the gas-phase curve is there; the other is left to ask
    panel.torsions.gfn2.actions["water"].trigger()
    qtbot.waitUntil(lambda: "water" in panel.torsions.plot.profile.method, timeout=60_000)
    assert not panel.torsions.gfn2.button.isVisible()  # this bond has both; nothing left to do


def test_gfn2_is_not_offered_where_there_is_no_xtb(poses, qtbot, gfn2, monkeypatch) -> None:
    """The button is hidden rather than offered and failed: xtb is set up in Settings."""
    from chemsuite.apps.table.browser import torsions as mode
    from chemsuite.chem.qm.errors import NotInstalled

    def absent(threads=1):
        raise NotInstalled("xtb was not found.")

    monkeypatch.setattr(mode.xtb, "program", absent)
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    _scanned(panel, qtbot)
    assert not panel.torsions.gfn2.button.isVisible()


def test_a_gfn2_curve_is_drawn_over_the_force_field_s_own(poses, qtbot, gfn2) -> None:
    """Both curves: what the two methods disagree about is the reason for having asked
    (docs/qm/x4-review.md gate 3)."""
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    force_field = _scanned(panel, qtbot)
    panel.torsions.gfn2.actions[""].trigger()
    qtbot.waitUntil(lambda: panel.torsions.plot.profile.method == "GFN2-xTB", timeout=60_000)
    assert panel.torsions.plot.beside is force_field
    assert "GFN2-xTB" in panel.torsions.plot.toolTip()
    assert force_field.method in panel.torsions.plot.toolTip()


def test_a_curve_in_water_is_drawn_over_the_gas_phase_one(poses, qtbot, gfn2) -> None:
    """In water first it goes over the force field's; once the gas phase is scanned too, over
    that, whichever was asked for last, and the tooltip says which is in water."""
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    force_field = _scanned(panel, qtbot)
    plot = panel.torsions.plot
    panel.torsions.gfn2.actions["water"].trigger()
    qtbot.waitUntil(lambda: plot.profile.method == "GFN2-xTB in water (ALPB)", timeout=60_000)
    assert gfn2[-1]["options"].solvent == "water"
    assert plot.beside is force_field
    assert _offered(panel) == [""]
    panel.torsions.gfn2.actions[""].trigger()
    qtbot.waitUntil(lambda: plot.beside is not force_field, timeout=60_000)
    assert gfn2[-1]["options"].solvent == ""
    assert (plot.profile.method, plot.beside.method) == ("GFN2-xTB in water (ALPB)", "GFN2-xTB")
    assert "in water" in plot.toolTip()


def test_the_gfn2_scan_is_a_queued_counted_job_of_its_own(poses, qtbot, gfn2) -> None:
    """A minute of xtb is owed the status bar, the Log and a Cancel, so it goes in the queue and
    not the quick background lane the view's own work uses."""
    from chemsuite.ui.shell.jobs import QUEUE

    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    _scanned(panel, qtbot)
    asked: dict = {}
    real = panel.torsions._run

    def spy(label, work, done, **options):
        asked.update({"label": label, **options})
        return real(label, work, done, **options)

    panel.torsions._run = spy
    panel.torsions.gfn2.actions[""].trigger()
    assert asked == {
        "label": "Scan torsion (GFN2)",
        "lane": QUEUE,
        "background": False,
        "counted": True,
    }
    qtbot.waitUntil(lambda: bool(gfn2), timeout=60_000)
    assert gfn2[-1]["cancel"] is not None  # the walk is handed the job's token
    assert gfn2[-1]["progress"] is not None  # and counts its points for the status bar


def test_a_cancelled_gfn2_scan_leaves_the_force_field_s_curve_and_offers_it_again(
    poses, qtbot, monkeypatch
) -> None:
    from chemsuite.apps.table.browser import torsions as mode
    from chemsuite.core.jobs import Canceled

    def canceled(mol, torsion, program, library=None, conf_id=-1, **kwargs):
        raise Canceled

    monkeypatch.setattr(mode.gfn2, "for_torsion", canceled)
    monkeypatch.setattr(mode.xtb, "program", lambda threads=1: object())
    panel = _open(poses, qtbot, 1)
    panel.torsions.action.setChecked(True)
    _pick(panel)
    force_field = _scanned(panel, qtbot)
    panel.torsions.gfn2.actions[""].trigger()
    qtbot.waitUntil(lambda: panel.torsions.gfn2.button.isVisible(), timeout=60_000)
    assert panel.torsions.plot.profile is force_field  # MMFF94's curve is still the one drawn
    assert panel.torsions.plot.beside is None


def test_another_conformer_drops_the_gfn2_curve_with_the_force_field_s(poses, qtbot, gfn2) -> None:
    """A curve belongs to the geometry it was scanned on, whichever method drew it."""
    panel = _open(poses, qtbot, 4)  # butane in three conformers
    panel.torsions.action.setChecked(True)
    _pick(panel)
    _scanned(panel, qtbot)
    panel.torsions.gfn2.actions[""].trigger()
    qtbot.waitUntil(lambda: panel.torsions.plot.profile.method == "GFN2-xTB", timeout=60_000)
    panel.step(1)
    assert panel.torsions._gfn2 == {}
