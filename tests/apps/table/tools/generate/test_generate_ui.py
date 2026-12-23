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
"""Chemistry ▸ Design ▸ Generate…: what the dialog refuses, and what a finished run does."""

from __future__ import annotations

from pathlib import Path

import pytest

from chemsuite.apps.table.generate.result import Generated
from chemsuite.ui.shell.settings_hub import settings_hub
from tests.gui import gui

pytestmark = gui

SCAFFOLD = "O=S(=O)(c1cccc2cnccc12)N1CCCN(*)CC1*"
WARHEADS = "*c1ccccc1|*C(=O)NC"


@pytest.fixture
def ready(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """REINVENT configured and every prior in place, so nothing blocks the dialog."""
    priors = tmp_path / "priors"
    priors.mkdir()
    for name in (
        "libinvent.prior",
        "linkinvent.prior",
        "reinvent_pubchem.prior",
        "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior",
    ):
        (priors / name).write_bytes(b"a model")

    python = tmp_path / "python.exe"
    python.write_bytes(b"")  # only its existence is checked; nothing is started

    def store(settings) -> None:
        settings.tool_paths["generate_python"] = str(python)
        settings.tool_paths["generate_priors"] = str(priors)

    settings_hub().update(store)
    return priors


def dialog_on(window, ready: Path):
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.generate.dialog import GenerateDialog

    return GenerateDialog(ToolContext(window))


def context(window):
    from chemsuite.apps.table.document.tool_api import ToolContext

    return ToolContext(window)


def filled(window, smiles: str = "c1ccccc1O"):
    """The window's table with a structure column, one structure per row."""
    from chemsuite.apps.table.model.table.columns import StructureColumn

    rows = len(window.workspace.table)
    window.workspace.table.add_column("Structure", StructureColumn.from_texts([smiles] * rows))
    return window


class TestWhatItRefuses:
    def test_without_an_interpreter_it_says_where_to_set_one(self, window) -> None:
        dialog = dialog_on(filled(window), Path())
        assert "Settings" in dialog.problem()

    def test_a_missing_prior_names_the_file_and_where_to_get_it(
        self, window, ready: Path, monkeypatch
    ) -> None:
        (ready / "reinvent_pubchem.prior").unlink()
        dialog = dialog_on(filled(window), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
        problem = dialog.problem()
        assert "reinvent_pubchem.prior" in problem
        assert "Download" in problem

    def test_a_table_without_structures_asks_for_one(self, window, ready: Path) -> None:
        """With no structure column there is nothing to pick, so the dialog opens on One
        structure and asks for it — where it used to refuse the run outright."""
        dialog = dialog_on(window, ready)
        assert dialog.seed_input.source.value() == "single"
        assert dialog.problem() == "Enter a structure to generate from."

    def test_a_scaffold_without_an_attachment_point_is_refused(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        assert "attachment point" in dialog.problem()

    def test_one_attachment_point_is_enough(self, window, ready: Path) -> None:
        """phase0.md §4d: LibInvent grows a single substituent off a fixed core."""
        dialog = dialog_on(filled(window, "[*:1]c1ccc(C(=O)N)cc1"), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        assert dialog.problem() == ""

    def test_a_marked_up_scaffold_is_accepted(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window, SCAFFOLD), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        assert dialog.problem() == ""

    def test_warheads_without_a_separator_are_refused(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window, SCAFFOLD), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("linker"))
        assert "warheads" in dialog.problem()

    def test_a_warhead_pair_is_accepted(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window, WARHEADS), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("linker"))
        assert dialog.problem() == ""

    def test_de_novo_needs_no_structures_at_all(self, window, ready: Path) -> None:
        dialog = dialog_on(window, ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
        assert dialog.problem() == ""


class TestTheDialog:
    def test_de_novo_hides_the_input_section(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        assert dialog.inputs.isVisibleTo(dialog)
        dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
        assert not dialog.inputs.isVisibleTo(dialog)

    def test_the_button_counts_what_was_asked_for(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        dialog.per_input.setValue(250)
        assert dialog.verb() == "Generate 750 Molecules"  # 250 of each of the three seeds
        dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
        assert dialog.verb() == "Generate 250 Molecules"  # de novo has no seeds to multiply

    def test_the_button_follows_the_count_as_it_is_typed(self, window, ready: Path) -> None:
        # verb() alone is not enough: the button has to be told to ask for it again.
        dialog = dialog_on(filled(window), ready)
        dialog.per_input.setValue(250)
        assert dialog.primary.text() == "Generate 750 Molecules"

    def test_one_structure_seeds_the_run_on_its_own(self, window, ready: Path) -> None:
        """A scaffold typed or drawn here needs no row of its own, which is the point."""
        dialog = dialog_on(filled(window), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        dialog.seed_input.source.set_value("single")
        dialog.seed_input.single.set_text("[*:1]c1ccc(C(=O)N)cc1")
        dialog.per_input.setValue(40)
        assert dialog.seeds() == ["[*:1]c1ccc(C(=O)N)cc1"]
        assert dialog.problem() == ""
        assert dialog.primary.text() == "Generate 40 Molecules"  # one seed, not the three rows

    def test_a_blank_single_field_blocks_the_run(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        dialog.seed_input.source.set_value("single")
        assert dialog.problem() == "Enter a structure to generate from."

    def test_a_single_structure_is_still_checked_for_markup(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        dialog.seed_input.source.set_value("single")
        dialog.seed_input.single.set_text("c1ccccc1")
        assert "attachment point" in dialog.problem()

    def test_de_novo_hides_the_whole_input_section_either_way(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        dialog.seed_input.source.set_value("single")
        dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
        assert not dialog.inputs.isVisibleTo(dialog)
        assert dialog.seeds() == []

    def test_the_button_follows_the_rows_chosen(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        dialog.per_input.setValue(10)
        dialog.seed_input.rows.set_value("selected")
        assert dialog.primary.text() == "Generate 10 Molecules"  # nothing is selected

    def test_only_the_transformer_model_takes_a_strategy(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("analogs"))
        assert dialog.strategy.isEnabled()
        dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
        assert not dialog.strategy.isEnabled()

    def test_beam_search_turns_temperature_off(self, window, ready: Path) -> None:
        # REINVENT refuses a config that sets both (phase 0 section 4a).
        dialog = dialog_on(filled(window), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("analogs"))
        dialog.strategy.set_value("beamsearch")
        assert not dialog.temperature.isEnabled()
        dialog.strategy.set_value("multinomial")
        assert dialog.temperature.isEnabled()

    def test_the_options_follow_the_generator(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window), ready)
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        options = dialog.options()
        assert options.generator == "rgroups"
        assert options.randomize  # LibInvent was trained on randomized SMILES
        dialog.generator.setCurrentIndex(dialog.generator.findData("analogs"))
        assert not dialog.options().randomize  # Mol2Mol was not (phase 0 section 4a)

    def test_the_seeds_are_the_chosen_rows_structures(self, window, ready: Path) -> None:
        from chemsuite.apps.table.model.table.columns import StructureColumn

        window.workspace.table.add_column(
            "Structure", StructureColumn.from_texts(["CCO", "", "CCC"])
        )
        dialog = dialog_on(window, ready)
        assert dialog.seeds() == ["CCO", "CCC"]  # the blank cell is not a seed


class TestWhenARunFinishes:
    def _made(self) -> Generated:
        return Generated(
            columns={
                "Structure": ["CCO", "CCC"],
                "Input Structure": ["c1ccccc1O", "c1ccccc1O"],
                "Tanimoto": ["0.81", "0.42"],
            },
            invalid=3,
            same_as_input=1,
        )

    def test_a_new_window_gets_the_molecules_as_a_table(self, window, ready: Path) -> None:
        from chemsuite.apps.table.tools.generate.dialog import finish

        opened = []
        ctx = context(filled(window))
        window.open_table = lambda table, message="", parts=None: opened.append((table, message))
        finish(ctx, self._made(), "Analogs", append=False)
        assert len(opened) == 1
        table, message = opened[0]
        assert len(table) == 2
        assert "Structure" in table.column_names
        assert "Analogs generated 2 molecules" in message

    def test_the_numbers_arrive_as_numbers(self, window, ready: Path) -> None:
        from chemsuite.apps.table.tools.generate.table import table_of

        data = table_of(self._made())
        assert data["Tanimoto"] == [0.81, 0.42]

    def test_appending_adds_rows_to_this_table(self, window, ready: Path) -> None:
        from chemsuite.apps.table.tools.generate.dialog import finish

        ctx = context(filled(window))
        before = len(window.workspace.table)
        finish(ctx, self._made(), "Analogs", append=True)
        assert len(window.workspace.table) == before + 2

    def test_what_was_dropped_is_reported(self, window, ready: Path) -> None:
        from chemsuite.apps.table.tools.generate.dialog import _summary

        text = _summary(self._made(), "Analogs")
        assert "3 did not parse" in text
        assert "1 were the input" in text

    def test_a_run_that_made_nothing_says_so(self, window, ready: Path) -> None:
        from chemsuite.apps.table.tools.generate.dialog import finish

        said = []
        ctx = context(filled(window))
        ctx.show_message = said.append
        finish(ctx, Generated(), "De novo", append=False)
        assert said and "no new molecules" in said[0]


class TestCanceling:
    def test_a_canceled_run_does_not_claim_to_keep_molecules(
        self, window, ready: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # REINVENT writes its CSV in one go when sampling ends, so a canceled run has nothing
        # to keep: keep_partial would show "partial results kept" over an empty table.
        asked: list[dict] = []
        dialog = dialog_on(filled(window), ready)
        monkeypatch.setattr(dialog.ctx, "run", lambda *args, **kwargs: asked.append(kwargs))
        dialog.run()
        assert asked and not asked[0].get("keep_partial")


class TestTheTool:
    def test_it_is_registered_in_the_design_menu(self, window) -> None:
        from chemsuite.apps.table.document.main_window import registered_tools

        found = [tool for tool in registered_tools() if tool.id == "generate"]
        assert found and found[0].menu == ("Chemistry", "Design")

    def test_the_design_menu_holds_it(self, window) -> None:
        titles = [a.text().replace("&", "") for a in window.menuBar().actions()]
        assert "Design" not in titles
        chemistry = window.menuBar().actions()[titles.index("Chemistry")].menu()
        design = next(a.menu() for a in chemistry.actions() if a.text() == "Desi&gn")
        assert "Generate…" in [a.text().replace("&", "") for a in design.actions()]
