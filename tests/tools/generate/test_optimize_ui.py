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
"""Design ▸ Optimize…: what the dialog refuses, the objective it builds, and what a run leaves."""

from __future__ import annotations

from pathlib import Path

import pytest

from chemsuite.analysis.mpo import Desirability
from chemsuite.app.shell.settings_hub import settings_hub
from chemsuite.generate.learn import LearnResult
from chemsuite.generate.objective import ALERTS, DESCRIPTOR, MODEL, Endpoint, Objective
from chemsuite.generate.stage import LearnOptions
from chemsuite.tools.generate.objective_grid import WEIGHT
from tests.gui import gui

pytestmark = gui

SCAFFOLD = "O=S(=O)(c1cccc2cnccc12)N1CCCN(*)CC1*"


@pytest.fixture
def ready(tmp_path: Path) -> Path:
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


def context(window):
    from chemsuite.app.document.tools import ToolContext

    return ToolContext(window)


def dialog_on(window):
    from chemsuite.tools.generate.optimize_dialog import OptimizeDialog

    dialog = OptimizeDialog(context(window))
    dialog.grid.set_objective(an_objective())
    return dialog


def an_objective() -> Objective:
    return Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9, weight=2.0)),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1, hard=True)),
        )
    )


def filled(window, smiles: str = "c1ccccc1O"):
    from chemsuite.core.table.columns import StructureColumn

    rows = len(window.workspace.table)
    window.workspace.table.add_column("Structure", StructureColumn.from_texts([smiles] * rows))
    return window


class TestWhatItRefuses:
    def test_without_an_interpreter_it_says_where_to_set_one(self, window) -> None:
        assert "Settings" in dialog_on(filled(window)).problem()

    def test_an_objective_with_no_endpoints_cannot_be_run(self, window, ready: Path) -> None:
        dialog = dialog_on(window)
        dialog.grid.grid.setRowCount(0)
        assert "at least one endpoint" in dialog.problem()

    def test_an_endpoint_with_nothing_chosen_is_refused(self, window, ready: Path) -> None:
        dialog = dialog_on(window)
        dialog.grid.set_objective(
            Objective((Endpoint(MODEL, "no-such.csqm", Desirability("Model", "maximize", 0, 1)),))
        )
        assert "no-such.csqm" in dialog.problem()

    def test_every_weight_at_zero_is_refused(self, window, ready: Path) -> None:
        dialog = dialog_on(window)
        for row in range(dialog.grid.grid.rowCount()):
            dialog.grid.grid.cellWidget(row, WEIGHT).setValue(0.0)
        assert "weight above 0" in dialog.problem()

    def test_a_bad_number_is_said_before_the_run_starts(self, window, ready: Path) -> None:
        # REINVENT validates its config after the run has started (phase 0 section 3a).
        dialog = dialog_on(window)
        dialog.max_score.setValue(0.01)
        dialog.steps.setValue(10)
        assert dialog.problem() == ""
        dialog.filter_kind.setCurrentIndex(dialog.filter_kind.findData("IdenticalMurckoScaffold"))
        dialog.bucket.setValue(1)
        assert dialog.problem() == ""

    def test_a_seeded_generator_needs_marked_up_structures(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window))
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        assert "attachment point" in dialog.problem()

    def test_one_attachment_point_is_enough(self, window, ready: Path) -> None:
        """phase0.md §4d: LibInvent grows a single substituent off a fixed core."""
        dialog = dialog_on(filled(window, "[*:1]c1ccc(C(=O)N)cc1"))
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        assert dialog.problem() == ""

    def test_a_marked_up_scaffold_is_accepted(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window, SCAFFOLD))
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        assert dialog.problem() == ""

    def test_one_scaffold_can_seed_a_whole_campaign(self, window, ready: Path) -> None:
        """A campaign grown off a single drawn core is the classic LibInvent job."""
        dialog = dialog_on(filled(window))
        dialog.generator.setCurrentIndex(dialog.generator.findData("rgroups"))
        dialog.seed_input.source.set_value("single")
        dialog.seed_input.single.set_text("[*:1]c1ccc(C(=O)N)cc1")
        assert dialog.seeds() == ["[*:1]c1ccc(C(=O)N)cc1"]
        assert dialog.problem() == ""

    def test_a_blank_single_field_blocks_the_campaign(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window))
        dialog.generator.setCurrentIndex(dialog.generator.findData("analogs"))
        dialog.seed_input.source.set_value("single")
        assert dialog.problem() == "Enter a structure to optimize around."

    def test_de_novo_needs_no_structures_at_all(self, window, ready: Path) -> None:
        dialog = dialog_on(window)
        assert dialog.generator.currentData() == "denovo"  # what a campaign usually starts from
        assert dialog.problem() == ""


class TestTheDialog:
    def test_de_novo_hides_the_input_section(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window))
        assert not dialog.inputs.isVisibleTo(dialog)
        dialog.generator.setCurrentIndex(dialog.generator.findData("analogs"))
        assert dialog.inputs.isVisibleTo(dialog)

    def test_the_button_follows_the_steps_as_they_are_typed(self, window, ready: Path) -> None:
        # verb() alone is not enough: the button has to be told to ask for it again.
        dialog = dialog_on(filled(window))
        dialog.steps.setValue(250)
        assert dialog.primary.text() == "Optimize for 250 Steps"

    def test_the_button_counts_the_steps(self, window, ready: Path) -> None:
        dialog = dialog_on(window)
        dialog.steps.setValue(500)
        assert dialog.verb() == "Optimize for 500 Steps"

    def test_the_filters_own_settings_follow_it(self, window, ready: Path) -> None:
        dialog = dialog_on(window)
        assert not dialog.bucket.isEnabled()
        dialog.filter_kind.setCurrentIndex(dialog.filter_kind.findData("IdenticalMurckoScaffold"))
        assert dialog.bucket.isEnabled()
        assert dialog.minscore.isEnabled()

    def test_the_options_are_what_the_fields_say(self, window, ready: Path) -> None:
        dialog = dialog_on(window)
        dialog.steps.setValue(250)
        dialog.batch.setValue(32)
        dialog.limit.setValue(50)
        options = dialog.options()
        assert (options.steps, options.batch_size, options.limit) == (250, 32, 50)
        assert options.problem() == ""

    def test_the_objective_is_the_grids(self, window, ready: Path) -> None:
        dialog = dialog_on(window)
        objective = dialog.grid.objective(dialog.method.currentData())
        assert objective.names == ("QED", "PAINS")
        assert objective.endpoints[0].desirability.weight == 2.0


class TestWhenACampaignEnds:
    def _made(self, steps: int = 100) -> LearnResult:
        return LearnResult(
            columns={"Structure": ["CCO", "CCC"], "Score": ["0.900", "0.500"]},
            sampled=64,
            steps=steps,
            best=0.9,
        )

    def _part(self, ctx, folder: Path):
        from chemsuite.tools.generate.campaign import PART_KEY, Campaigns, new_campaign

        part: Campaigns = ctx.document_part(PART_KEY, Campaigns)
        part.add(new_campaign("now", "De novo", LearnOptions(steps=100), an_objective(), folder))
        return part

    def test_the_molecules_open_as_a_table_and_the_campaign_is_finished(
        self, window, ready: Path, tmp_path: Path
    ) -> None:
        from chemsuite.tools.generate.campaign import DONE
        from chemsuite.tools.generate.optimize_dialog import finish

        ctx = context(window)
        part = self._part(ctx, tmp_path)
        opened: list = []
        window.open_table = lambda table, message="": opened.append((table, message))
        finish(ctx, part, "now", self._made(), "De novo", LearnOptions(steps=100), append=False)
        table, message = opened[0]
        assert len(table) == 2
        assert "100 steps" in message
        campaign = part.find("now")
        assert campaign is not None
        assert campaign.status == DONE
        assert campaign.kept == 2

    def test_a_campaign_stopped_early_is_marked_stopped(
        self, window, ready: Path, tmp_path: Path
    ) -> None:
        from chemsuite.tools.generate.campaign import STOPPED
        from chemsuite.tools.generate.optimize_dialog import finish

        ctx = context(window)
        part = self._part(ctx, tmp_path)
        window.open_table = lambda table, message="": None
        finish(ctx, part, "now", self._made(7), "De novo", LearnOptions(steps=100), append=False)
        found = part.find("now")
        assert found is not None
        assert found.status == STOPPED
        assert "7 of 100 steps" in found.message

    def test_appending_adds_rows_to_this_table(self, window, ready: Path, tmp_path: Path) -> None:
        from chemsuite.tools.generate.optimize_dialog import finish

        ctx = context(window)
        part = self._part(ctx, tmp_path)
        before = len(window.workspace.table)
        finish(ctx, part, "now", self._made(), "De novo", LearnOptions(steps=100), append=True)
        assert len(window.workspace.table) == before + 2

    def test_a_campaign_that_made_nothing_says_so(
        self, window, ready: Path, tmp_path: Path
    ) -> None:
        from chemsuite.tools.generate.optimize_dialog import finish

        ctx = context(window)
        part = self._part(ctx, tmp_path)
        said: list[str] = []
        ctx.show_message = said.append
        finish(ctx, part, "now", LearnResult(), "De novo", LearnOptions(steps=100), append=False)
        assert "optimized nothing" in said[0]


class TestTheCurvePanel:
    """The objective grid's curve: what it draws, and what dragging it writes back."""

    def grid_on(self, window, qtbot, curve: Desirability):
        from chemsuite.tools.generate.objective_grid import ObjectiveGrid

        grid = ObjectiveGrid(context(window))
        qtbot.addWidget(grid)
        grid.set_objective(Objective((Endpoint(DESCRIPTOR, "MolWt", curve),)))
        grid.grid.setCurrentCell(0, 0)
        return grid

    def test_it_shows_the_chosen_row(self, window, qtbot) -> None:
        grid = self.grid_on(window, qtbot, Desirability("MW", "doublesigmoid", 260, 480))
        shown = grid.curve.curve()
        assert shown.shape == "doublesigmoid" and shown.low == 260 and shown.high == 480

    def test_a_drag_writes_back_into_the_row(self, window, qtbot) -> None:
        from chemsuite.analysis.mpo import dragged, steepened
        from chemsuite.tools.generate.objective_grid import LOW, STEEP

        grid = self.grid_on(window, qtbot, Desirability("MW", "sigmoid", 260, 480))
        grid._curve_dragged(dragged(grid.curve.curve(), "low", 300.0))
        assert grid.grid.cellWidget(0, LOW).value() == pytest.approx(300.0)
        grid._curve_dragged(steepened(grid.curve.curve(), 2.0))
        assert grid.grid.cellWidget(0, STEEP).value() == pytest.approx(2.0)
        found = grid.endpoints()[0].desirability
        assert found.low == pytest.approx(300.0) and found.steepness == pytest.approx(2.0)

    def test_the_histogram_is_the_document_s_own_molecules(self, window, qtbot) -> None:
        """A generated molecule is in no table, so the endpoint is computed to draw it."""
        smiles = ["CCO", "c1ccccc1O", "CC(=O)Nc1ccc(O)cc1", "OC(=O)c1ccccc1O"]
        table = window.workspace.table
        table.add_rows({"SMILES": smiles}, undoable=False)
        table.convert_column("SMILES", "structure")
        grid = self.grid_on(window, qtbot, Desirability("MW", "maximize", 100, 200))
        qtbot.waitUntil(lambda: (DESCRIPTOR, "MolWt") in grid._measured, timeout=30_000)
        measured = grid._measured[(DESCRIPTOR, "MolWt")]
        assert len(measured) == len(smiles)
        assert measured.min() > 45 and measured.max() < 155  # ethanol to paracetamol
        grid._show_curve()
        assert grid.curve._counts is not None
        assert int(grid.curve._counts.sum()) == len(smiles)

    def test_without_a_context_the_curve_is_drawn_bare(self, window, qtbot) -> None:
        """The grid is usable on its own; only the histogram needs the document."""
        from chemsuite.tools.generate.objective_grid import ObjectiveGrid

        grid = ObjectiveGrid()
        qtbot.addWidget(grid)
        endpoint = Endpoint(DESCRIPTOR, "MolWt", Desirability("MW", "sigmoid"))
        grid.set_objective(Objective((endpoint,)))
        grid.grid.setCurrentCell(0, 0)
        assert grid.curve.curve().shape == "sigmoid"
        assert grid.curve._counts is None
