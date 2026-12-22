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
"""Density maps in the viewer: a layer of their own, hidden while a simulation plays, gone with
their map, redrawn from Display ▸ Density, the newest drawing winning."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.density import contour
from chemsuite.macromolecule.look import density as looks
from chemsuite.macromolecule.workspace import played
from chemsuite.macromolecule.workspace.maps import FOLLOW, PROTEIN, MapRecord, Maps

from ..density.maps import MONOCLINIC, gaussian, write
from .test_protein_ui import _Runner, action_in, add_protein, menu_of


@pytest.fixture
def map_file(tmp_path):
    truth, _center = gaussian(MONOCLINIC)
    return write(tmp_path / "m.ccp4", truth, MONOCLINIC)


def _panel(qtbot, monkeypatch, run=None):
    from chemsuite.app.shell import graphics
    from chemsuite.core.table import Table
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    monkeypatch.setattr(graphics, "_problem", None)
    table = Table()
    add_protein(table, "1ATP", "1atp.cif.gz")
    maps = Maps()
    widget = MacromoleculePanel(table, maps=maps, run=run)
    qtbot.addWidget(widget)
    widget.resize(900, 600)
    return widget, maps


def _record(path, **changes) -> MapRecord:
    return MapRecord(
        "m1", "1ATP", str(path), True, **({"name": "Test Map", "around": PROTEIN} | changes)
    )


def test_a_map_is_a_layer_owning_no_atom(qtbot, monkeypatch, map_file):
    panel, maps = _panel(qtbot, monkeypatch)
    maps.add(_record(map_file))
    assert panel.density.drawn() == {"m1"}
    layer = panel.view._layers["density m1"]
    assert len(layer.mesh) and (layer.mesh.owner == contour.NO_OWNER).all()
    assert layer.lines and layer.transparent  # the mesh style
    maps.change("m1", style=looks.SOLID)
    layer = panel.view._layers["density m1"]
    assert not layer.lines and not layer.transparent
    maps.forget("m1")
    assert "density m1" not in panel.view._layers and not panel.density.drawn()


def test_hidden_while_a_simulation_plays_and_with_its_protein(qtbot, monkeypatch, map_file):
    from chemsuite.macromolecule.ui.density import PLAYING

    panel, maps = _panel(qtbot, monkeypatch)
    maps.add(_record(map_file))
    session = panel.session
    xyz = session.display("1ATP").xyz
    played.play(session, "1ATP", np.stack([xyz, xyz + 0.5]), 10.0, "run1")
    assert not panel.density.drawn() and panel.status.text() == PLAYING


def test_a_missing_file_is_said_not_drawn(qtbot, monkeypatch, tmp_path):
    panel, maps = _panel(qtbot, monkeypatch)
    maps.add(_record(tmp_path / "gone.ccp4"))
    assert not panel.density.drawn()
    assert "is not on this computer" in panel.status.text()


def test_a_refused_map_is_said(qtbot, monkeypatch, tmp_path, map_file):
    bad = tmp_path / "bad.ccp4"
    bad.write_bytes(map_file.read_bytes()[:2000])
    panel, maps = _panel(qtbot, monkeypatch)
    maps.add(_record(bad))
    assert not panel.density.drawn() and "is damaged" in panel.status.text()


def test_too_large_a_block_asks_for_a_carve(qtbot, monkeypatch, map_file):
    monkeypatch.setattr(contour, "MAX_NODES", 1000)
    panel, maps = _panel(qtbot, monkeypatch)
    maps.add(_record(map_file))
    assert not panel.density.drawn() and "carve it around the selection" in panel.status.text()


def test_the_density_menu_changes_the_record(qtbot, monkeypatch, map_file):
    panel, maps = _panel(qtbot, monkeypatch)
    maps.add(_record(map_file))
    menu = action_in(menu_of(panel, "Display"), "Density").menu()
    titles = [a.text() for a in menu.actions() if a.text()]
    assert titles == ["Show", "Level", "Style", "Color…", "Carve Around Selection",
                      "Follow Selection", "Around Whole Protein", "Remove Map"]  # fmt: skip
    action_in(action_in(menu, "Level").menu(), "3 σ").trigger()
    assert maps.get("m1").level == 3.0
    menu = action_in(menu_of(panel, "Display"), "Density").menu()
    action_in(menu, "Follow Selection").trigger()
    assert maps.get("m1").around == FOLLOW
    menu = action_in(menu_of(panel, "Display"), "Density").menu()
    action_in(menu, "Remove Map").trigger()
    assert maps.get("m1") is None


def test_showing_a_map_leaves_the_menu_open(qtbot, monkeypatch, map_file):
    from tests.macromolecule.ui.test_toggle_menu import click, opened

    panel, maps = _panel(qtbot, monkeypatch)
    maps.add(_record(map_file))
    menu = opened(panel, "Display", "Density")
    for visible in (False, True):
        click(qtbot, menu, "Show")
        assert menu.isVisible() and maps.get("m1").visible is visible
        assert action_in(menu, "Show").isChecked() is visible
    menu.close()


def test_carving_keeps_the_selected_atoms(qtbot, monkeypatch, map_file):
    from chemsuite.macromolecule.structure.select import select

    panel, maps = _panel(qtbot, monkeypatch)
    maps.add(_record(map_file))
    shown = panel.session.display("1ATP")
    panel.session.select({"1ATP": select(shown.structure, "resn ATP")})
    menu = action_in(menu_of(panel, "Display"), "Density").menu()
    action_in(action_in(menu, "Carve Around Selection").menu(), "8 Å").trigger()
    record = maps.get("m1")
    assert record.around == "atoms" and record.reach == 8.0
    assert {uid for _p, uid in record.atoms} == set(shown.structure.uid[shown.selected].tolist())
    assert np.allclose(panel.density.points(record), shown.xyz[shown.selected])


def test_following_takes_the_selection_else_the_ligands(qtbot, monkeypatch, map_file):
    from chemsuite.macromolecule.structure.model import LIGAND
    from chemsuite.macromolecule.structure.select import select

    panel, maps = _panel(qtbot, monkeypatch)
    record = maps.add(_record(map_file, around=FOLLOW))
    shown = panel.session.display("1ATP")
    s = shown.structure
    ligands = s.res_kind[s.residue_of] == LIGAND
    assert np.allclose(panel.density.points(record), shown.xyz[ligands])
    panel.session.select({"1ATP": select(s, "resi 50")})
    assert np.allclose(panel.density.points(record), shown.xyz[shown.selected])


def test_the_newest_drawing_wins(qtbot, monkeypatch, map_file):
    runner = _Runner()
    panel, maps = _panel(qtbot, monkeypatch, run=runner)
    maps.add(_record(map_file))
    maps.change("m1", level=2.0)
    drawing = [k for k, (label, *_rest) in enumerate(runner.jobs) if label == "Drawing Test Map"]
    assert len(drawing) == 2 and runner.jobs[drawing[0]][3].cancelled
    runner.finish(drawing[0])
    assert not panel.density.drawn()  # an older request's result is dropped
    runner.finish(drawing[1])
    assert panel.density.drawn() == {"m1"}
