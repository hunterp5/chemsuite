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
"""The Sequence window's aligned mode: a kept alignment's chains in column space, gaps as
``-``, a conservation row under them, and the choice saved with the window."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.core.table import Table
from chemsuite.macromolecule.align.model import MSA, AlignedRow, Alignment
from chemsuite.macromolecule.structure.sequence import chain_sequences
from chemsuite.macromolecule.ui.sequence_view import CONSERVATION, POLYMER
from chemsuite.macromolecule.workspace.alignments import Alignments

from .test_protein_ui import action_in, add_protein, menu_of


@pytest.fixture
def table() -> Table:
    t = Table()
    add_protein(t, "ONE", "1crn.cif.gz")
    add_protein(t, "TWO", "1crn.cif.gz")
    return t


@pytest.fixture
def kept(table) -> Alignments:
    """ONE and TWO aligned with a two-column gap at TWO's start (and ONE's end)."""
    letters = chain_sequences(table.assets["ONE"].payload)[0].letters
    n = len(letters)
    one = np.r_[np.arange(n), -1, -1].astype(np.int32)
    two = np.r_[-1, -1, np.arange(n)].astype(np.int32)
    store = Alignments()
    rows = (AlignedRow("ONE", "A", one, letters), AlignedRow("TWO", "A", two, letters))
    store.add(Alignment(rows, MSA, {}, "ONE · TWO"))
    return store


@pytest.fixture
def panel(qtbot, table, kept, monkeypatch):
    from chemsuite.app.shell import graphics
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    monkeypatch.setattr(graphics, "_problem", None)
    widget = MacromoleculePanel(table, alignments=kept)
    qtbot.addWidget(widget)
    widget.resize(900, 600)
    return widget


def test_an_alignment_shows_its_chains_in_column_space_with_conservation(panel) -> None:
    strip = panel.sequence.strip
    assert all(r.kind != CONSERVATION for r in strip.rows)
    panel.show_alignment("a1")
    assert panel.sequence_shown() and panel.sequence_alignment() == "a1"
    one, two, bars = strip.rows
    assert (one.label, two.label, bars.kind) == ("ONE A", "TWO A", CONSERVATION)
    assert len(one.letters) == len(two.letters) == len(bars.scores) == 48
    assert one.letters[:2] == ["T", "T"] and two.letters[:2] == ["-", "-"]
    assert (two.sequence.residue_at[:2] == -1).all() and two.sequence.residue_at[2] == 0
    assert bars.scores[[0, 1, -2, -1]].max() < bars.scores[2:-2].min()  # gapped score lower
    panel.show_conservation(False)
    assert [r.kind for r in strip.rows] == [POLYMER, POLYMER]


def test_selecting_an_aligned_cell_selects_that_residue(panel) -> None:
    panel.show_alignment("a1")
    strip = panel.sequence.strip
    strip.select_row(1)
    shown = panel.session.display("TWO")
    assert shown.selected.any() and not panel.session.display("ONE").selected.any()
    assert strip.show_residue("TWO", 0) == strip.box(1, 2)  # residue 0 sits after the gap


def test_the_menu_lists_kept_alignments_and_a_removed_one_goes_back_to_chains(panel, kept):
    menu = menu_of(panel, "Sequence")
    action_in(menu, "Alignment").menu().actions()[1].trigger()  # "ONE · TWO"
    assert panel.sequence_alignment() == "a1"
    menu = menu_of(panel, "Sequence")
    assert action_in(menu, "Show Conservation").isChecked()
    kept.remove("a1")
    assert panel.sequence_alignment() is None
    assert all(r.kind != CONSERVATION for r in panel.sequence.strip.rows)
    assert not action_in(menu_of(panel, "Sequence"), "Alignment").isEnabled()


def test_the_alignment_shown_is_saved_with_the_window(panel, table, kept, qtbot) -> None:
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    panel.show_alignment("a1")
    panel.show_conservation(False)
    state = panel.state()
    assert state["sequence"]["alignment"] == "a1" and state["sequence"]["conservation"] is False
    again = MacromoleculePanel(table, alignments=kept)
    qtbot.addWidget(again)
    again.set_state(state)
    assert again.sequence_alignment() == "a1" and not again.sequence_conservation()
    assert len(again.sequence.strip.rows) == 2


def test_color_by_conservation_follows_the_alignment_shown(panel) -> None:
    colour = action_in(menu_of(panel, "Display"), "Color").menu()
    assert not action_in(colour, "By Conservation").isEnabled()
    panel.show_alignment("a1")
    colour = action_in(menu_of(panel, "Display"), "Color").menu()
    before = panel.session.display("ONE").colours.copy()
    action_in(colour, "By Conservation").trigger()
    assert not np.allclose(panel.session.display("ONE").colours, before)
    assert panel.status.text().startswith("Colored 92 residues by conservation")


def test_the_right_click_menu_colors_by_conservation_too(panel) -> None:
    from chemsuite.macromolecule.ui.menus import context_menu

    def by():
        menu = context_menu(panel.session, -1, panel, frame=panel.frame_selection,
                            center=panel.center_selection, panel=panel)  # fmt: skip
        return action_in(action_in(menu, "Color").menu(), "By Conservation")

    assert not by().isEnabled()
    panel.show_alignment("a1")
    by().trigger()
    assert panel.status.text().startswith("Colored 92 residues by conservation")
