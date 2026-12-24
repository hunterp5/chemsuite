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
"""The Pockets pane on its own: what it lists under each protein, what it says about a search,
and what it refuses once the protein has been edited under it."""

from __future__ import annotations

from dataclasses import replace

import pytest

from chemsuite.apps.viewer.pockets import Options, find_pockets
from chemsuite.apps.viewer.structure import edit as edits
from chemsuite.apps.viewer.ui.pockets import NOT_SCORED, STALE, PocketsPanel
from chemsuite.apps.viewer.workspace.pockets import FoundPockets, record_of

from .test_protein_ui import (  # noqa: F401 - fixtures
    add_protein,
    panel,
    structure,
    table,
)

QUICK = Options(samples=400)


@pytest.fixture
def pockets() -> FoundPockets:
    return FoundPockets()


@pytest.fixture
def pane(qtbot, panel, pockets) -> PocketsPanel:  # noqa: F811
    """The pane over a document holding 1ATP, with its pockets found."""
    kept = find_pockets(structure("1atp.cif.gz"), QUICK)
    pockets.put(record_of("1ATP", kept, "2026-12-24T11:30:00"))
    pane = PocketsPanel(panel.session, pockets)
    qtbot.addWidget(pane)
    return pane


def test_the_pane_lists_each_proteins_pockets_ranked_under_it(pane, pockets) -> None:
    assert pane.rows.topLevelItemCount() == 1
    top = pane.rows.topLevelItem(0)
    assert top.text(0) == "1ATP"
    assert "searched 2026-12-24 11:30" in top.toolTip(0)
    assert top.childCount() == len(pockets.of("1ATP"))
    assert top.child(0).text(0) == "Pocket 1"
    spheres = [int(top.child(k).text(3)) for k in range(top.childCount())]
    assert spheres == sorted(spheres, reverse=True), "the engine's ranking is what is shown"
    assert 0.0 <= float(top.child(0).text(1)) <= 1.0, "how druggable it looks"
    assert int(top.child(0).text(2)) > 0, "its volume"
    assert top.child(0).text(4).endswith("%"), "its apolar share"
    assert int(top.child(0).text(5)) > 0, "the residues lining it"
    assert pane.title() == f"Pockets: {len(pockets.of('1ATP'))} in 1ATP"


def test_a_protein_that_is_gone_is_not_listed(pane, pockets, table) -> None:  # noqa: F811
    pockets.put(record_of("4XYZ", find_pockets(structure("3htb.cif.gz"), QUICK)))
    assert [r.protein for r in pane.records()] == ["1ATP"], "it has no protein in the document"
    assert pockets.of("4XYZ") is not None, "but it is kept, so undoing the removal brings it back"
    add_protein(table, "3HTB", "3htb.cif.gz")
    pockets.put(record_of("3HTB", find_pockets(structure("3htb.cif.gz"), QUICK)))
    assert [r.protein for r in pane.records()] == ["1ATP", "3HTB"]
    assert pane.title() == "Pockets: 2 proteins"


def test_an_edited_protein_is_marked_and_cannot_be_looked_into(pane, panel) -> None:  # noqa: F811
    session = panel.session
    shown = session.display("1ATP")
    s = shown.structure
    lining = pane.pockets.of("1ATP").found[0].pocket.atom_uids
    gone = s.uid == int(lining[0])  # one atom of the top pocket's lining
    assert session.edit("Delete an atom", {"1ATP": edits.delete(s, gone)})
    top = pane.rows.topLevelItem(0)
    assert top.text(0) == f"{STALE}1ATP"
    assert "edited since" in top.toolTip(0)
    assert top.child(0).isDisabled()
    assert not pane.look_at("1ATP", 0)
    assert not session.focus_area


def test_forget_drops_the_chosen_proteins_search(pane, pockets) -> None:
    assert not pane.forget.isEnabled() and not pane.forget_chosen()
    pane.rows.topLevelItem(0).child(2).setSelected(True)
    assert pane.chosen() == ("1ATP", 2)
    assert pane.forget.isEnabled()
    assert pane.forget_chosen()
    assert not pockets and pane.rows.topLevelItemCount() == 0


def test_find_is_what_the_pane_asks_the_commands_for(qtbot, panel, pockets) -> None:  # noqa: F811
    asked = []
    pane = PocketsPanel(panel.session, pockets, search=lambda: asked.append(True))
    qtbot.addWidget(pane)
    assert pane.find.isEnabled()
    pane.find.click()
    assert asked == [True]
    pane.close_panel()
    pane.find.click()
    assert asked == [True], "a closed pane asks nothing more"


def test_surface_and_dock_here_act_on_the_chosen_pocket(qtbot, panel, pockets) -> None:  # noqa: F811
    drawn: list[tuple[str, int]] = []
    docked: list[tuple[str, int]] = []
    pockets.put(record_of("1ATP", find_pockets(structure("1atp.cif.gz"), QUICK)))
    pane = PocketsPanel(
        panel.session,
        pockets,
        surface=lambda protein, index: drawn.append((protein, index)),
        dock=lambda protein, index: docked.append((protein, index)),
    )
    qtbot.addWidget(pane)
    assert not pane.surface.isEnabled() and not pane.dock.isEnabled(), "nothing is chosen"
    assert not pane.draw_chosen() and not pane.dock_at_chosen()

    assert pane.choose("1ATP", -1)  # the protein's own row, not a pocket
    assert pane.chosen() == ("1ATP", -1)
    assert not pane.surface.isEnabled() and not pane.dock.isEnabled()

    assert pane.choose("1ATP", 1)
    assert pane.surface.isEnabled() and pane.dock.isEnabled()
    pane.surface.click()
    pane.dock.click()
    assert drawn == [("1ATP", 1)] and docked == [("1ATP", 1)]
    pane.close_panel()
    pane.surface.click()
    assert drawn == [("1ATP", 1)], "a closed pane asks nothing more"


def test_an_edited_protein_can_be_neither_drawn_nor_docked_into(qtbot, panel, pockets) -> None:  # noqa: F811
    asked: list[tuple[str, int]] = []
    pockets.put(record_of("1ATP", find_pockets(structure("1atp.cif.gz"), QUICK)))
    pane = PocketsPanel(
        panel.session,
        pockets,
        surface=lambda protein, index: asked.append((protein, index)),
        dock=lambda protein, index: asked.append((protein, index)),
    )
    qtbot.addWidget(pane)
    assert pane.choose("1ATP", 0)
    assert pane.live_pocket() == ("1ATP", 0)
    shown = panel.session.display("1ATP")
    lining = pockets.of("1ATP").found[0].pocket.atom_uids
    gone = shown.structure.uid == int(lining[0])
    assert panel.session.edit("Delete an atom", {"1ATP": edits.delete(shown.structure, gone)})
    assert pane.live_pocket() is None
    assert not pane.surface.isEnabled() and not pane.dock.isEnabled()
    assert not pane.draw_chosen() and not pane.dock_at_chosen() and asked == []


def test_the_pane_follows_the_document(pane, pockets, panel) -> None:  # noqa: F811
    pockets.remove("1ATP")
    assert pane.rows.topLevelItemCount() == 0
    pockets.put(record_of("1ATP", find_pockets(structure("1atp.cif.gz"), QUICK)))
    assert pane.rows.topLevelItemCount() == 1
    pane.close_panel()
    pockets.remove("1ATP")
    assert pane.rows.topLevelItemCount() == 1, "a closed pane is no longer told"


def test_a_search_from_before_the_score_shows_a_dash(qtbot, panel, pockets) -> None:  # noqa: F811
    """A stored search is never worked out again, so a record saved before P3 has no score of
    its own to show (`docs/pockets/p3-review.md`)."""
    found = find_pockets(structure("1atp.cif.gz"), QUICK)
    record = record_of("1ATP", found, "2026-12-01T09:00:00")
    older = replace(
        record,
        found=tuple(
            replace(
                kept,
                pocket=replace(
                    kept.pocket,
                    measures={k: v for k, v in kept.measures.items() if k != "druggability"},
                ),
            )
            for kept in record.found
        ),
    )
    pockets.put(older)
    pane = PocketsPanel(panel.session, pockets)
    qtbot.addWidget(pane)
    top = pane.rows.topLevelItem(0)
    assert top.child(0).text(1) == NOT_SCORED
    assert int(top.child(0).text(3)) > 0, "everything else it measured is still there"
