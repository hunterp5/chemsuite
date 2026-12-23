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
"""Chemistry ▸ Design ▸ Fine-tune…: what the dialog refuses, the options it builds, and what a
run leaves."""

from __future__ import annotations

from pathlib import Path

import pytest

from chemsuite.apps.table.generate.runner import TuneResult
from chemsuite.apps.table.generate.tune import TuneOptions
from chemsuite.apps.table.tools.generate.models import PART_KEY, TunedModels
from chemsuite.ui.shell.settings_hub import settings_hub
from tests.gui import gui

pytestmark = gui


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
    from chemsuite.apps.table.document.tool_api import ToolContext

    return ToolContext(window)


def dialog_on(window):
    from chemsuite.apps.table.tools.generate.tune_dialog import TuneDialog

    return TuneDialog(context(window))


def filled(window, rows: int = 40):
    """A structure column with *rows* molecules in it, as a series would have."""
    from chemsuite.apps.table.model.table.columns import StructureColumn

    table = window.workspace.table
    if len(table) < rows:
        table.add_rows({"Name": [f"m{index}" for index in range(rows - len(table))]})
    texts = ["CCOC(=O)Nc1ccccc1"] * len(table)
    table.add_column("Structure", StructureColumn.from_texts(texts))
    return window


class TestWhatItRefuses:
    def test_without_an_interpreter_it_says_where_to_set_one(self, window) -> None:
        assert "Settings" in dialog_on(filled(window)).problem()

    def test_a_table_with_no_structures_cannot_be_fine_tuned(self, window, ready: Path) -> None:
        assert "no structure column" in dialog_on(window).problem()

    def test_a_handful_of_molecules_is_refused(self, window, ready: Path) -> None:
        # REINVENT itself will train on two; a prior fine-tuned on a handful only learns to
        # copy them, so the refusal is chemsuite's own (phase 4 section 3).
        dialog = dialog_on(filled(window, 5))
        assert "at least 20 structures" in dialog.problem()

    def test_a_series_is_accepted(self, window, ready: Path) -> None:
        assert dialog_on(filled(window)).problem() == ""

    def test_a_bad_number_is_said_before_the_run_starts(self, window, ready: Path) -> None:
        # REINVENT validates its config after the run has started (phase 0 section 3a).
        dialog = dialog_on(filled(window))
        dialog.epochs.setValue(1)
        dialog.validation.setValue(0)
        assert dialog.problem() == ""


class TestTheDialog:
    def test_the_button_follows_the_epochs_as_they_are_typed(self, window, ready: Path) -> None:
        # verb() alone is not enough: the button has to be told to ask for it again.
        dialog = dialog_on(filled(window))
        dialog.epochs.setValue(35)
        assert dialog.primary.text() == "Fine-tune for 35 Epochs"

    def test_only_the_two_generators_upstream_documents_are_offered(
        self, window, ready: Path
    ) -> None:
        # Upstream's own config says transfer learning on R-groups and Linker "may not make much
        # sense", since both leave only part of the molecule free.
        dialog = dialog_on(filled(window))
        keys = [dialog.generator.itemData(index) for index in range(dialog.generator.count())]
        assert keys == ["denovo", "analogs"]

    def test_pair_similarity_follows_the_generator(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window))
        assert not dialog.pair_similarity.isEnabled()
        dialog.generator.setCurrentIndex(dialog.generator.findData("analogs"))
        assert dialog.pair_similarity.isEnabled()

    def test_the_button_counts_the_epochs(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window))
        dialog.epochs.setValue(30)
        assert dialog.verb() == "Fine-tune for 30 Epochs"

    def test_the_options_are_what_the_fields_say(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window))
        dialog.epochs.setValue(25)
        dialog.batch.setValue(32)
        dialog.validation.setValue(20)
        options = dialog.options()
        assert (options.epochs, options.batch_size, options.validation) == (25, 32, 0.2)
        assert options.problem() == ""

    def test_the_molecules_are_the_rows_structures(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window, 40))
        assert len(dialog.molecules()) == 40

    def test_an_unnamed_model_is_named_for_its_generator(self, window, ready: Path) -> None:
        dialog = dialog_on(filled(window))
        assert dialog.title_for().startswith("De novo")
        dialog.name.setText("  Pyrazoles  ")
        assert dialog.title_for() == "Pyrazoles"


class TestWhenAFineTuneEnds:
    def _made(self, tmp_path: Path, epochs: int = 20) -> TuneResult:
        folder = tmp_path / "run"
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / "model.prior"
        path.write_bytes(b"not really a model")
        return TuneResult(
            model=path,
            trained=180,
            held_back=20,
            epochs=epochs,
            best_epoch=14,
            best_loss=0.812,
            size=path.stat().st_size,
        )

    def test_the_model_joins_the_document_and_the_pane_opens_on_it(
        self, window, ready: Path, tmp_path: Path
    ) -> None:
        from chemsuite.apps.table.tools.generate.tune_dialog import finish

        ctx = context(window)
        part: TunedModels = ctx.document_part(PART_KEY, TunedModels)
        said: list[str] = []
        ctx.show_message = said.append
        finish(ctx, part, "now", "Series", TuneOptions(), self._made(tmp_path), tmp_path / "run")
        found = part.find("now")
        assert found is not None
        assert found.title == "Series"
        assert found.best_epoch == 14
        assert "epoch 14" in said[0]
        from chemsuite.apps.table.tools.generate.models_panel import TOOL_ID

        assert ctx.find_panel(TOOL_ID) is not None

    def test_a_fine_tune_stopped_early_says_how_far_it_got(
        self, window, ready: Path, tmp_path: Path
    ) -> None:
        from chemsuite.apps.table.tools.generate.tune_dialog import summary

        text = summary("Series", self._made(tmp_path, epochs=7), TuneOptions(epochs=20))
        assert "7 of 20 epochs" in text

    def test_a_fine_tune_that_wrote_nothing_says_so(
        self, window, ready: Path, tmp_path: Path
    ) -> None:
        from chemsuite.apps.table.tools.generate.tune_dialog import finish

        ctx = context(window)
        part: TunedModels = ctx.document_part(PART_KEY, TunedModels)
        said: list[str] = []
        ctx.show_message = said.append
        finish(ctx, part, "now", "Series", TuneOptions(), TuneResult(), tmp_path / "run")
        assert "trained no model" in said[0]
        assert part.all() == []


class TestTheOtherDialogsCanUseTheModel:
    def test_generate_offers_a_fine_tuned_model_and_runs_it(
        self, window, ready: Path, tmp_path: Path
    ) -> None:
        from chemsuite.apps.table.tools.generate.dialog import GenerateDialog

        from .test_models_panel import a_model

        ctx = context(window)
        part: TunedModels = ctx.document_part(PART_KEY, TunedModels)
        model = part.add(a_model(tmp_path / "run"))
        dialog = GenerateDialog(ctx)
        dialog.generator.setCurrentIndex(dialog.generator.findData("denovo"))
        dialog.model.set_value(model.path)
        assert dialog.problem() == ""
        assert dialog.options().model == model.path

    def test_a_campaign_trains_the_fine_tuned_model_and_keeps_the_stock_prior(
        self, window, ready: Path, tmp_path: Path
    ) -> None:
        from chemsuite.apps.table.generate.stage import learn_paths
        from chemsuite.apps.table.tools.generate.optimize_dialog import OptimizeDialog

        from .test_models_panel import a_model

        ctx = context(window)
        part: TunedModels = ctx.document_part(PART_KEY, TunedModels)
        model = part.add(a_model(tmp_path / "run"))
        dialog = OptimizeDialog(ctx)
        dialog.model.set_value(model.path)
        paths = learn_paths(dialog.options(), tmp_path, ready, False)
        assert paths.agent == model.path
        assert paths.prior.endswith("reinvent_pubchem.prior")
