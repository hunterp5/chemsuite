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

"""The Systems pane, and a system's box drawn in the view as a layer of its own."""

from __future__ import annotations

from pathlib import Path

from chemsuite.apps.viewer.simulate import solvent as solvents
from chemsuite.apps.viewer.simulate.pipeline import BUILD, BuiltSystem
from chemsuite.apps.viewer.simulate.solvate import OCTAHEDRON, RECTANGULAR, Solvated, SolvationSpec
from chemsuite.apps.viewer.simulate.spec import SPCE, ForceFieldSpec
from chemsuite.apps.viewer.ui.md_systems import SystemsPanel, box_words, details
from chemsuite.apps.viewer.workspace import solvent
from chemsuite.apps.viewer.workspace.md_systems import (
    BUILDING,
    FAILED,
    READY,
    MdSystemRecord,
    MdSystems,
)
from tests.apps.viewer.simulate.test_solvent import solvated
from tests.gui import gui

from .test_protein_ui import panel, table  # noqa: F401 - fixtures

pytestmark = gui
BOX = SolvationSpec(padding=12.0, shape=OCTAHEDRON, positive="K+", ionic_strength=0.1)
FF = ForceFieldSpec(water=SPCE)
SPEC = {"solvation": BOX.to_json(), "forcefield": FF.to_json()}
BUILT = BuiltSystem(Path("."), FF, BOX, Solvated(4812, 14, 8, (70.0, 70.0, 70.0)), 4000,
                    6.0).to_json()  # fmt: skip


def systems(tmp_path) -> MdSystems:
    (tmp_path / BUILD).write_text("{}", encoding="utf-8")  # its files are here
    kept = MdSystems()
    kept.add(MdSystemRecord("a", "1ATP", str(tmp_path), READY, SPEC, BUILT, made="2026-12-10T09"))
    kept.add(MdSystemRecord("b", "1ATP", str(tmp_path / "b"), BUILDING, SPEC))
    return kept


def test_the_systems_are_listed_newest_first_with_their_buttons(qtbot, tmp_path) -> None:
    kept = systems(tmp_path)
    asked: list = []
    pane = SystemsPanel(kept, show=lambda *a: asked.append(("show", *a)),
                        shown=lambda key: (key == "a", False),
                        simulate=lambda key: asked.append(("simulate", key)),
                        show_folder=lambda key: asked.append(("folder", key)),
                        forget=lambda key: asked.append(("forget", key)))  # fmt: skip
    qtbot.addWidget(pane)
    assert pane.title() == "Systems · 1 building"
    assert pane.key == "b" and pane.rows.topLevelItem(0).text(2) == "Building…"
    assert not pane.run.isEnabled() and not pane.remove.isEnabled()  # building
    pane.fill("a")
    row = pane.rows.topLevelItem(1)
    assert row.text(1) == "Truncated Octahedron, 12 Å" and row.text(2) == "4,812 waters"
    assert pane.box.isChecked() and not pane.water.isChecked()
    pane.water.click()
    pane.run.click()
    pane.folder.click()
    pane.remove.click()
    assert asked == [("show", "a", True, True), ("simulate", "a"), ("folder", "a"),
                     ("forget", "a")]  # fmt: skip
    assert pane.state() == {"system": "a"}
    kept.put(MdSystemRecord("b", "1ATP", "x", FAILED, SPEC, error="Stopped"))
    assert pane.title() == "Systems"
    pane.close_panel()
    kept.put(MdSystemRecord("c", "1ATP", "y", READY, SPEC, BUILT))
    assert pane.rows.topLevelItemCount() == 2  # no longer listening


def test_a_system_s_details_say_what_was_built(tmp_path) -> None:
    record = systems(tmp_path).get("a")
    said = dict(details(record))
    assert said["Box"] == "Truncated Octahedron, 12 Å of water around the complex"
    assert said["Ions"] == "100 mM K+/Cl-, neutralized"
    assert said["Added"].startswith("4,812 waters, 14 K+, 8 Cl-")
    assert said["Complex"] == "4,000 atoms, net charge +6"
    assert "SPC/E" in said["Force Fields"]
    assert box_words(
        MdSystemRecord(
            "z", "P", "f", READY, {"solvation": {"box": [50, 60, 70], "shape": RECTANGULAR}}
        )
    ).endswith("50 × 60 × 70 Å")


def test_a_shown_system_s_box_is_a_layer_of_the_view(panel) -> None:  # noqa: F811
    session = panel.session
    protein = session.display("1ATP")
    system, xyz = solvated(protein.structure)
    placed = solvents.place(system, xyz, protein.structure, protein.xyz)
    held = solvent.Shown("a", solvent.solvent_display(protein, placed.solvent),
                         placed.vectors, placed.center, placed.transform, water=False)  # fmt: skip
    session.solvation.put("1ATP", held)
    session.built()
    assert panel.view is not None and "cell" in panel.view.mesh_names
    count = len(panel.view._layers["cell"].mesh)
    held.water = True
    session.built()
    assert held.solvent in session.scene.displays
    assert len(panel.view._layers["cell"].mesh) == count
    session.solvation.remove("1ATP")
    session.built()
    assert "cell" not in panel.view.mesh_names
