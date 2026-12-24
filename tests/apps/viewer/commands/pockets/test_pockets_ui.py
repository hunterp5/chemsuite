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
"""Structure ▸ Find Pockets… on 3HTB: the dialog, the job, what is kept with the document, the
pane it opens, looking into a pocket (POCKET_PLAN, P1), and what is then done with one: its
wall drawn as a surface, and Dock here… (P2).

The engine itself is tested in ``tests/apps/viewer/pockets``; these tests are the bridge.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from chemsuite.apps.viewer.commands import structures
from chemsuite.apps.viewer.commands.pockets import pockets
from chemsuite.apps.viewer.commands.pockets.pockets_dialog import FindPocketsDialog
from chemsuite.apps.viewer.commands.window import macromolecule_workspace, open_viewer
from chemsuite.apps.viewer.dock import box
from chemsuite.apps.viewer.pockets import Options
from chemsuite.apps.viewer.structure import edit as edits
from chemsuite.apps.viewer.ui.pockets import PocketsPanel
from chemsuite.apps.viewer.workspace.pockets import lining_atoms
from tests.both_apps import save_and_reopen, viewer_context
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[4] / "data" / "protein"
#: a search quick enough for a test: the volume's error is the only thing it costs
QUICK = Options(samples=400)


@pytest.fixture
def said(monkeypatch) -> list[str]:
    """What the viewer says at its foot."""
    from chemsuite.apps.viewer.commands.viewer_host import ViewerHost

    spoken: list[str] = []
    monkeypatch.setattr(ViewerHost, "show_message", lambda self, text, *a, **k: spoken.append(text))
    return spoken


@pytest.fixture
def opened(window, qtbot, monkeypatch):
    """T4 lysozyme (3HTB) in the viewer."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    job = structures.open_protein(viewer_context(window), [str(DATA / "3htb.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    return window


def searched(window, qtbot, protein: str = "3HTB", options: Options = QUICK):
    """*protein* searched, as the dialog's button does it."""
    job = pockets.find(viewer_context(window), protein, options)
    qtbot.waitUntil(lambda: job is None or not job.running, timeout=60_000)
    return job


def found(window):
    return macromolecule_workspace(viewer_context(window)).pockets


def test_find_pockets_is_in_the_viewers_structure_menu(opened) -> None:
    viewer = open_viewer(viewer_context(opened))
    menu = next(a.menu() for a in viewer.menu_bar.actions() if a.text() == "Structure")
    menu.aboutToShow.emit()
    texts = [a.text() for a in menu.actions()]
    assert texts.index("Find Pockets…") > texts.index("Annotate")
    assert texts.index("Pockets") == texts.index("Find Pockets…") + 1
    for title in ("Find Pockets…", "Pockets"):
        assert next(a for a in menu.actions() if a.text() == title).isEnabled()


def test_the_dialog_asks_for_a_protein_and_what_is_kept_with_it(opened) -> None:
    dialog = FindPocketsDialog(viewer_context(opened))
    assert dialog.protein.currentData() == "3HTB"
    assert dialog.problem() == ""
    assert dialog.verb() == "Find Pockets in 3HTB"
    assert dialog.options() == Options()  # the measured defaults, untouched
    dialog.hetero.setChecked(True)
    dialog.fewest.setValue(20)
    assert dialog.options() == Options(keep_hetero=True, fewest_spheres=20)


def test_the_dialog_says_what_is_missing_without_a_protein(window) -> None:
    dialog = FindPocketsDialog(viewer_context(window))
    assert dialog.problem() == "There are no proteins in this document"
    assert dialog.verb() == "Find Pockets"
    assert dialog.run() is None


def test_a_search_keeps_its_pockets_with_the_document_and_opens_the_pane(
    opened, qtbot, said
) -> None:
    searched(opened, qtbot)
    assert said == ["6 pockets in 3HTB"]
    record = found(opened).of("3HTB")
    assert record is not None and len(record) == 6
    assert record.searched and record.options == QUICK
    panel = viewer_context(opened).find_panel(PocketsPanel.tool_id)
    assert isinstance(panel, PocketsPanel)
    assert panel.rows.topLevelItemCount() == 1
    assert panel.rows.topLevelItem(0).childCount() == 6


def test_a_second_search_takes_the_first_ones_place(opened, qtbot) -> None:
    searched(opened, qtbot)
    first = found(opened).of("3HTB")
    searched(opened, qtbot, options=Options(samples=400, fewest_spheres=60))
    second = found(opened).of("3HTB")
    assert second is not first and len(second) < len(first)
    assert len(tuple(found(opened))) == 1


def test_a_protein_with_no_pocket_says_so(window, qtbot, monkeypatch, said) -> None:
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = viewer_context(window)
    job = structures.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    searched(window, qtbot, "1CRN")
    assert said[-1] == "No pocket found in 1CRN"
    assert not found(window)


def test_a_result_is_dropped_when_its_protein_changed_while_it_was_searched(opened) -> None:
    """An edit under a running search makes its answer wrong, not old."""
    ctx = viewer_context(opened)
    session = macromolecule_workspace(ctx).session()
    shown = session.display("3HTB")
    stale_structure = shown.structure
    waters = stale_structure.res_name[stale_structure.residue_of] == "HOH"
    assert waters.any()
    assert session.edit("Delete waters", {"3HTB": edits.delete(stale_structure, waters)})
    from chemsuite.apps.viewer.pockets import find_pockets

    said = pockets.keep(ctx, "3HTB", stale_structure, find_pockets(stale_structure, QUICK))
    assert said == "3HTB changed while it was searched: search it again"
    assert not found(opened)


def test_looking_into_a_pocket_focuses_its_lining(opened, qtbot) -> None:
    searched(opened, qtbot)
    panel = viewer_context(opened).find_panel(PocketsPanel.tool_id)
    session = macromolecule_workspace(viewer_context(opened)).session()
    top = panel.rows.topLevelItem(0)
    top.child(0).setSelected(True)
    assert panel.chosen() == ("3HTB", 0)
    shown = session.display("3HTB")
    lining = lining_atoms(shown.structure, found(opened).of("3HTB").found[0])
    # the atoms drawn: an alternate location that is not the one shown is not focused
    drawn = set(shown.structure.uid[lining & shown.active].tolist())
    assert set(session.focus_area["3HTB"]) == drawn and drawn
    assert shown.ghost.any(), "what is not the pocket is faded"


def test_drawing_a_pocket_makes_its_wall_a_surface_and_opens_the_surfaces_pane(
    opened, qtbot, said
) -> None:
    from chemsuite.apps.viewer.commands import open_panes
    from chemsuite.apps.viewer.workspace import surfaces as made

    searched(opened, qtbot)
    ctx = viewer_context(opened)
    session = macromolecule_workspace(ctx).session()
    drawn = pockets.draw(ctx, "3HTB", 1)
    assert drawn is not None
    assert drawn.name == "Pocket 2" and drawn.protein == "3HTB"
    assert drawn.source == made.POCKET
    assert list(session.surfaces) == [drawn]
    assert said[-1] == "Pocket 2 of 3HTB drawn"
    assert ctx.find_panel(open_panes.SURFACES_ID) is not None, "where it is colored"


def test_a_pocket_that_is_not_there_is_neither_drawn_nor_docked_into(opened, qtbot, said) -> None:
    searched(opened, qtbot)
    ctx = viewer_context(opened)
    assert pockets.draw(ctx, "3HTB", 99) is None
    assert said[-1] == "That pocket is not there to draw"
    assert pockets.dock_at(ctx, "4XYZ", 0) is None
    assert said[-1] == "That pocket is not there to dock into"
    assert not list(macromolecule_workspace(ctx).session().surfaces)


def test_dock_here_opens_the_dialog_on_the_pocket(opened, qtbot) -> None:
    from chemsuite.apps.viewer.commands.dock import dock_dialog
    from chemsuite.apps.viewer.workspace.pockets import box_points

    searched(opened, qtbot)
    ctx = viewer_context(opened)
    dialog = pockets.dock_at(ctx, "3HTB", 2)
    assert isinstance(dialog, dock_dialog.DockDialog)
    assert dialog.protein.currentData() == "3HTB"
    assert dialog.source.value() == dock_dialog.POCKET
    assert dialog.pocket.currentData() == 2 and dialog.pocket.currentText().startswith("Pocket 3")
    kept = found(opened).of("3HTB").found[2]
    assert dialog.box() == box.from_points(box_points(kept), padding=dialog.padding.value())
    dialog.close()


def test_the_pane_is_listed_in_the_panels_menu_and_reopens_with_the_document(opened, qtbot) -> None:
    from chemsuite.apps.viewer.commands import open_panes, panes

    ctx = viewer_context(opened)
    viewer = open_viewer(ctx)

    def entry():
        """The Panels menu's Pockets, as it stands when the menu opens."""
        menu = viewer.menu_bar.menus()["View"]
        menu.aboutToShow.emit()
        panels = next(a for a in menu.actions() if a.text() == "Panels").menu()
        panels.aboutToShow.emit()
        return next(a for a in panels.actions() if a.text() == "Pockets")

    assert not entry().isEnabled(), "nothing found yet"
    searched(opened, qtbot)
    pane = ctx.find_panel(open_panes.POCKETS_ID)
    assert pane is not None
    assert entry().isEnabled() and entry().isChecked()
    panes.restore(ctx, open_panes.POCKETS_ID, pane.state())
    assert ctx.find_panel(open_panes.POCKETS_ID) is pane, "one pane, brought forward"


def test_forget_drops_a_proteins_search(opened, qtbot) -> None:
    searched(opened, qtbot)
    panel = viewer_context(opened).find_panel(PocketsPanel.tool_id)
    panel.rows.topLevelItem(0).setSelected(True)
    assert panel.forget.isEnabled() and panel.forget_chosen()
    assert not found(opened) and panel.rows.topLevelItemCount() == 0
    assert panel.title() == "Pockets"


def test_the_pockets_come_back_with_the_document(opened, qtbot, tmp_path) -> None:
    """Stored, never searched again: a reopened document has the same pockets in the same
    order, with the options they were found with."""
    searched(opened, qtbot)
    before = found(opened).of("3HTB")
    save_and_reopen(opened, qtbot, tmp_path)
    after = found(opened).of("3HTB")
    assert after is not None and after.searched == before.searched
    assert after.options == before.options
    assert [k.name for k in after.found] == [k.name for k in before.found]
    assert [k.measures["spheres"] for k in after.found] == [
        k.measures["spheres"] for k in before.found
    ]
