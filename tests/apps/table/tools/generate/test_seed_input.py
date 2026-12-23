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

"""The Input rows Generate and Optimize share: the table, or one structure typed or drawn.

The sketcher is modal, so the Draw… path is checked by the converter the field was handed
(``tests/apps/table/tools/fragments/test_fragment_tools_ui.py`` does the same for the R-Groups
core): with the wrong one a drawn scaffold reaches REINVENT as a substructure query.
"""

from __future__ import annotations

import pytest
from rdkit import Chem

from chemsuite.apps.table.generate.config import generator_for
from chemsuite.apps.table.tools.generate.seed_input import SeedInput, warheads_from_drawing
from tests.gui import gui

pytestmark = gui

SCAFFOLD = "[*:1]c1ccc(C(=O)N)cc1"


def seed_input_on(window, verb: str = "generate from"):
    """A ``SeedInput`` in a section of its own, as a dialog builds one."""
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.ui.widgets.dialogs import Section

    section = Section("Input")
    held = SeedInput(ToolContext(window), section, verb)
    held.section_held = section  # the section owns the rows; keep it alive for the test
    return held


def filled(window, smiles: str = "c1ccccc1O"):
    from chemsuite.apps.table.model.table.columns import StructureColumn

    rows = len(window.workspace.table)
    window.workspace.table.add_column("Structure", StructureColumn.from_texts([smiles] * rows))
    return window


class TestWhichSourceItOpensOn:
    def test_a_table_with_structures_opens_on_the_table(self, window) -> None:
        assert seed_input_on(filled(window)).source.value() == "table"

    def test_a_table_without_structures_opens_on_one_structure(self, window) -> None:
        """Nothing to pick a column from, so the generator is still usable — it was not before."""
        assert seed_input_on(window).source.value() == "single"


class TestWhatItShows:
    def test_the_table_rows_are_shown_and_the_field_is_not(self, window) -> None:
        held = seed_input_on(filled(window))
        section = held.section
        assert section.is_row_visible(held.structure)
        assert section.is_row_visible(held.rows)
        assert not section.is_row_visible(held.single)

    def test_choosing_one_structure_swaps_them(self, window) -> None:
        held = seed_input_on(filled(window))
        held.source.set_value("single")
        section = held.section
        assert not section.is_row_visible(held.structure)
        assert not section.is_row_visible(held.rows)
        assert section.is_row_visible(held.single)

    def test_switching_source_reports_a_change(self, window) -> None:
        """The dialog's button says how many molecules a run asks for, so it must be told."""
        held = seed_input_on(filled(window))
        seen: list[int] = []
        held.changed.connect(lambda: seen.append(1))
        held.source.set_value("single")
        assert seen


class TestWhatItSeedsWith:
    def test_the_table_gives_every_row(self, window) -> None:
        held = seed_input_on(filled(window))
        assert held.seeds() == ["c1ccccc1O"] * 3

    def test_one_structure_gives_just_that_one(self, window) -> None:
        held = seed_input_on(filled(window))
        held.source.set_value("single")
        held.single.set_text(SCAFFOLD)
        assert held.seeds() == [SCAFFOLD]

    def test_a_blank_field_seeds_nothing(self, window) -> None:
        held = seed_input_on(filled(window))
        held.source.set_value("single")
        assert held.seeds() == []

    def test_blank_cells_are_not_seeds(self, window) -> None:
        held = seed_input_on(filled(window, ""))
        assert held.seeds() == []


class TestWhatItRefuses:
    def test_a_blank_field_asks_for_a_structure(self, window) -> None:
        held = seed_input_on(filled(window))
        held.source.set_value("single")
        assert held.problem() == "Enter a structure to generate from."

    def test_the_verb_is_the_dialog_s_own(self, window) -> None:
        held = seed_input_on(filled(window), "optimize around")
        held.source.set_value("single")
        assert held.problem() == "Enter a structure to optimize around."

    def test_a_filled_field_is_accepted(self, window) -> None:
        held = seed_input_on(filled(window))
        held.source.set_value("single")
        held.single.set_text(SCAFFOLD)
        assert held.problem() == ""

    def test_no_structure_column_is_reported_in_table_mode(self, window) -> None:
        held = seed_input_on(window)
        held.source.set_value("table")
        assert held.problem() == "There is no structure column to generate from."

    def test_the_markup_is_not_checked_here(self, window) -> None:
        """``seed_problem`` owns that, and both dialogs call it on ``seeds()`` afterwards."""
        held = seed_input_on(filled(window))
        held.source.set_value("single")
        held.single.set_text("c1ccccc1")  # no attachment point
        assert held.problem() == ""


class TestTheDrawnConverter:
    @pytest.mark.parametrize(
        ("key", "name"),
        [("analogs", "smiles_of"), ("rgroups", "core_from_drawing"), ("linker", None)],
    )
    def test_each_generator_gets_its_own(self, window, key: str, name: str | None) -> None:
        held = seed_input_on(filled(window))
        held.set_generator(generator_for(key))
        installed = held.single._drawn_text
        assert installed is not None
        if name is not None:
            assert installed.__name__ == name
        else:
            assert installed is warheads_from_drawing

    def test_a_drawn_core_keeps_its_numbered_points(self, window) -> None:
        """phase0.md §4d: REINVENT ignores the numbers, so [*:1] needs no renumbering."""
        held = seed_input_on(filled(window))
        held.set_generator(generator_for("rgroups"))
        drawn = Chem.MolFromSmiles("[*:1]c1ccc(C(=O)N)cc1")
        assert "*" in held.single._drawn_text(drawn)

    def test_a_drawing_is_not_turned_into_a_query(self, window) -> None:
        """The field's own default writes SMARTS for a drawing with query features, which a
        seed must never be: an R-group there matches any atom instead of marking a position."""
        from chemsuite.apps.table.structures.structure_search import drawn_query_text

        held = seed_input_on(filled(window))
        for key in ("analogs", "rgroups", "linker"):
            held.set_generator(generator_for(key))
            assert held.single._drawn_text is not drawn_query_text


class TestTheLinkerConverter:
    def test_two_fragments_become_warheads_separated_by_a_pipe(self) -> None:
        drawn = Chem.MolFromSmiles("*c1ccccc1.*C(=O)NC")
        text = warheads_from_drawing(drawn)
        assert "|" in text
        assert "." not in text
        assert len(text.split("|")) == 2

    def test_the_points_are_written_bare(self) -> None:
        """LibInvent ignores map numbers (§4d) but LinkInvent was never measured, and bare ``*``
        is the only markup it has been run with, so a drawn R1 is reduced to one."""
        drawn = Chem.MolFromSmiles("[*:1]c1ccccc1.[*:2]C(=O)NC")
        text = warheads_from_drawing(drawn)
        assert ":1" not in text and ":2" not in text
        assert text.count("*") == 2


class TestCurrentRow:
    def test_with_no_current_row_it_gives_nothing(self, window) -> None:
        held = seed_input_on(filled(window))
        held.single.use_current_row()
        assert held.single.text() == ""

    def test_it_reads_the_chosen_structure_column(self, window) -> None:
        held = seed_input_on(filled(window, SCAFFOLD))
        window.view.setCurrentIndex(window.workspace.model.index(1, 0))
        held.single.use_current_row()
        assert held.single.text() == SCAFFOLD

    def test_the_button_is_there_for_a_structure_field(self, window) -> None:
        """``set_reactions(False)`` used to hide it, which is right only where Current Row
        reads a reaction column (Data ▸ Search's reaction roles), not here."""
        held = seed_input_on(filled(window))
        assert held.single.current_button is not None
        assert held.single.current_button.isVisibleTo(held.single)
