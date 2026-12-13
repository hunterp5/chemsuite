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

"""Tools ▸ Build System…, and Simulate… on a system it built."""

from __future__ import annotations

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.simulate.solvate import HEXAGONAL, OCTAHEDRON, RECTANGULAR
from chemsuite.macromolecule.simulate.spec import FF19SB, SPCE
from chemsuite.macromolecule.ui.md_systems import SystemsPanel
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.md import simulate, system
from chemsuite.tools.macromolecule.md.build_dialog import BY_EDGES, PADDED, BuildDialog
from chemsuite.tools.macromolecule.md.simulate_dialog import DEFAULTS, SimulateDialog
from chemsuite.tools.macromolecule.md.system import BuildSettings
from tests.gui import gui

from .test_minimise_ui import fake, opened, prepare, wait  # noqa: F401 - fixtures
from .test_simulate_ui import SHORT, dedicated  # noqa: F401 - the fixture

pytestmark = gui


def test_build_system_is_in_the_viewers_tools_menu(opened) -> None:  # noqa: F811
    panel = ToolContext(opened).find_panel("protein")
    menu = next(a.menu() for a in panel.menu_bar.actions() if a.text() == "Tools")
    menu.aboutToShow.emit()
    texts = [a.text() for a in menu.actions()]
    assert texts.index("Build System…") == texts.index("Minimize…") + 1
    next(a for a in menu.actions() if a.text() == "Build System…").trigger()
    dialog = next(d for d in panel.window().findChildren(BuildDialog))
    assert dialog.protein.currentData() == "1CRN"
    assert dialog.problem() and not dialog.primary.isEnabled()  # OpenMM is not set up here
    dialog.close()


def test_the_dialog_gives_the_settings_chosen(opened, monkeypatch) -> None:  # noqa: F811
    chosen = BuildSettings(shape=OCTAHEDRON, padding=14.0, positive="K+", negative="Br-",
                           salt_mm=50.0, neutralize=False, protein_ff=FF19SB, water=SPCE,
                           minimize=False)  # fmt: skip
    monkeypatch.setattr(system, "_last", chosen)
    dialog = BuildDialog(ToolContext(opened))
    try:
        assert dialog.size.value() == PADDED and dialog.shape.isEnabled()
        assert dialog.settings() == chosen
        assert not dialog.align.isEnabled()  # an octahedron has no long side
        dialog.size.set_value(BY_EDGES)  # the shape's own edges: an octahedron's one length
        assert dialog.shape.isEnabled() and not dialog.padding.isEnabled()
        assert [e.isVisibleTo(dialog) for e in dialog.edges] == [True, False, False]
        made = dialog.settings()
        assert made.shape == OCTAHEDRON and made.box == (80.0, 80.0, 80.0)
        dialog.edges[2].setValue(95.0)
        dialog.shape.setCurrentIndex(dialog.shape.findData(RECTANGULAR))
        assert dialog.settings().box == (80.0, 80.0, 95.0) and dialog.align.isEnabled()
        dialog.shape.setCurrentIndex(dialog.shape.findData(HEXAGONAL))
        dialog.edges[1].setValue(60.0)  # hidden: a prism's two sides are one length
        assert [e.isVisibleTo(dialog) for e in dialog.edges] == [True, False, True]
        dialog.align.setChecked(True)
        made = dialog.settings()
        assert made.box == (80.0, 80.0, 95.0) and made.align
        assert made.solvation().align
    finally:
        dialog.close()


def test_a_system_built_is_shown_then_simulated_from_its_pane(
    opened,  # noqa: F811
    qtbot,
    fake,  # noqa: F811
    dedicated,  # noqa: F811
    tmp_path,
    monkeypatch,
) -> None:
    ctx = ToolContext(opened)
    prepare(opened, qtbot)
    monkeypatch.setenv("CHEMSUITE_CACHE_DIR", str(tmp_path))
    builder = BuildDialog(ctx)
    builder.shape.setCurrentIndex(builder.shape.findData(RECTANGULAR))
    builder.size.set_value(BY_EDGES)
    assert builder.problem() == "" and builder.verb() == "Build 1CRN"
    simulating = SimulateDialog(ctx)  # open while the system is built: it is listed when ready
    assert [simulating.system.itemData(i) for i in range(simulating.system.count())] == [DEFAULTS]
    builder.accept()
    wait(qtbot, builder.job)
    workspace = tool.macromolecule_workspace(ctx)
    (record,) = workspace.md_systems
    assert record.ready and system.shown_system(ctx, record.key) == (True, True)
    pane = ctx.find_panel(SystemsPanel.tool_id)
    assert isinstance(pane, SystemsPanel) and pane.key == record.key
    assert pane.rows.topLevelItem(0).text(1).startswith("Rectangular, 80 × 80 × 80")
    assert simulating.system.count() == 2  # the system built, listed
    simulating.close()

    # Simulate… from the pane: that system chosen, and run as it was built
    pane.run.click()
    viewer = ctx.find_panel("protein").window()
    dialog = next(d for d in viewer.findChildren(SimulateDialog) if d.isVisible())
    assert dialog.chosen_system == record.key and dialog.protein.currentData() == "1CRN"
    monkeypatch.setattr(simulate, "last_settings", lambda: SHORT)
    dialog.system.setCurrentIndex(0)
    assert dialog.chosen_system == DEFAULTS
    dialog.system.setCurrentIndex(1)
    asked = []
    monkeypatch.setattr(simulate, "simulate_system",
                        lambda ctx_, key, settings: asked.append(key))  # fmt: skip
    dialog.run()
    assert asked == [record.key]
    dialog.close()
