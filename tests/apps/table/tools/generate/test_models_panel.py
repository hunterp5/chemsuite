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
"""The fine-tuned models a document keeps, the pane that draws them, and the Model row."""

from __future__ import annotations

import math
from pathlib import Path

from chemsuite.apps.table.generate.tune import TuneOptions
from chemsuite.apps.table.tools.generate.models import PART_KEY, TunedModels, new_model
from tests.gui import gui

pytestmark = gui


def a_model(folder: Path, key: str = "now", title: str = "Series", generator: str = "denovo"):
    """A model file on disk, and the record of the fine-tune that wrote it."""
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "model.prior"
    path.write_bytes(b"not really a model")
    return new_model(
        key,
        title,
        TuneOptions(generator=generator, epochs=20),
        path,
        folder,
        trained=180,
        held_back=20,
        epochs=20,
        best_epoch=14,
        best_loss=0.812,
        size=path.stat().st_size,
        message="Series: 20 epochs on 180 molecules",
    )


def context(window):
    from chemsuite.apps.table.document.tool_api import ToolContext

    return ToolContext(window)


class TestThePart:
    def test_a_model_is_saved_with_the_document_and_comes_back(self, tmp_path: Path) -> None:
        part = TunedModels()
        part.add(a_model(tmp_path / "run"))
        again = TunedModels(part.capture())
        found = again.find("now")
        assert found is not None
        assert found.title == "Series"
        assert (found.trained, found.held_back, found.epochs) == (180, 20, 20)
        assert (found.best_epoch, found.best_loss) == (14, 0.812)
        assert found.exists
        assert found.tune_options().epochs == 20

    def test_a_model_without_a_verdict_comes_back_without_one(self, tmp_path: Path) -> None:
        part = TunedModels()
        model = a_model(tmp_path / "run")
        model.best_epoch, model.best_loss = 0, math.nan
        part.add(model)
        found = TunedModels(part.capture()).find("now")
        assert found is not None
        assert math.isnan(found.best_loss)

    def test_an_empty_part_saves_nothing(self) -> None:
        assert TunedModels().capture() == {}

    def test_only_the_models_a_generator_can_read_are_offered(self, tmp_path: Path) -> None:
        # REINVENT reads a model's own vocabulary from the file: a Mol2Mol model cannot be
        # sampled as a de novo one.
        part = TunedModels()
        part.add(a_model(tmp_path / "a", "a", "Series"))
        part.add(a_model(tmp_path / "b", "b", "Pairs", generator="analogs"))
        assert [item.key for item in part.for_generator("denovo")] == ["a"]
        assert [item.key for item in part.for_generator("analogs")] == ["b"]

    def test_every_change_bumps_the_revision_so_the_document_needs_saving(
        self, tmp_path: Path
    ) -> None:
        part = TunedModels()
        start = part.revision
        part.add(a_model(tmp_path / "run"))
        added = part.revision
        assert added > start
        part.rename("now", "The series")
        assert part.revision > added
        assert part.find("now").title == "The series"
        part.forget("now")
        assert part.all() == []

    def test_removing_a_model_leaves_its_file_alone(self, tmp_path: Path) -> None:
        # The file may be in use by a run, or named by another document.
        part = TunedModels()
        model = part.add(a_model(tmp_path / "run"))
        part.forget("now")
        assert model.file.is_file()


class TestThePane:
    def _panel(self, window, tmp_path: Path):
        from chemsuite.apps.table.tools.generate.models_panel import ModelsPanel

        ctx = context(window)
        part: TunedModels = ctx.document_part(PART_KEY, TunedModels)
        part.add(a_model(tmp_path / "run"))
        return ModelsPanel(ctx), part

    def test_it_says_what_the_model_learned(self, window, tmp_path: Path) -> None:
        panel, _part = self._panel(window, tmp_path)
        assert "Series" in panel.headline.text()
        assert "De novo" in panel.headline.text()
        assert "180 molecules" in panel.detail.text()
        assert "epoch 14" in panel.detail.text()

    def test_with_one_model_the_chooser_is_hidden(self, window, tmp_path: Path) -> None:
        panel, part = self._panel(window, tmp_path)
        assert not panel.which.isVisibleTo(panel)
        part.add(a_model(tmp_path / "other", "later", "Another"))
        assert panel.which.isVisibleTo(panel)

    def test_a_model_added_while_it_is_open_is_the_one_shown(self, window, tmp_path: Path) -> None:
        panel, part = self._panel(window, tmp_path)
        part.add(a_model(tmp_path / "other", "later", "Another"))
        panel.show_model("later")
        assert "Another" in panel.headline.text()

    def test_a_missing_file_is_said_and_nothing_can_be_done_with_it(
        self, window, tmp_path: Path
    ) -> None:
        panel, part = self._panel(window, tmp_path)
        part.find("now").file.unlink()
        panel.show_model("now")
        assert "missing" in panel.where.text()
        assert not panel.generate_button.isEnabled()
        assert not panel.copy_button.isEnabled()
        assert panel.forget_button.isEnabled()  # it can still be taken out of the document

    def test_an_empty_pane_says_so(self, window) -> None:
        from chemsuite.apps.table.tools.generate.models_panel import ModelsPanel

        panel = ModelsPanel(context(window))
        assert "No fine-tuned model" in panel.headline.text()
        assert not panel.forget_button.isEnabled()

    def test_reopening_the_document_shows_the_model_that_was_open(
        self, window, tmp_path: Path
    ) -> None:
        panel, part = self._panel(window, tmp_path)
        part.add(a_model(tmp_path / "other", "later", "Another"))
        panel.show_model("later")
        saved = panel.state()
        assert saved == {"showing": "later"}
        again = type(panel)(context(window))
        again.set_state(saved)
        assert "Another" in again.headline.text()


class TestTheModelRow:
    def _row(self, window, tmp_path: Path):
        from chemsuite.apps.table.tools.generate.model_row import ModelChoice

        ctx = context(window)
        part: TunedModels = ctx.document_part(PART_KEY, TunedModels)
        part.add(a_model(tmp_path / "run"))
        part.add(a_model(tmp_path / "pairs", "pairs", "Pairs", generator="analogs"))
        return ModelChoice(ctx), part

    def test_it_offers_the_stock_prior_and_this_generators_models(
        self, window, tmp_path: Path
    ) -> None:
        row, _part = self._row(window, tmp_path)
        assert row.value() == ""  # the stock prior, until a model is chosen
        assert [row.which.itemText(index) for index in range(row.which.count())] == [
            "Prior (stock)",
            "Series",
        ]
        row.set_generator("analogs")
        assert [row.which.itemText(index) for index in range(row.which.count())] == [
            "Prior (stock)",
            "Pairs",
        ]

    def test_choosing_a_model_names_its_file(self, window, tmp_path: Path) -> None:
        row, part = self._row(window, tmp_path)
        row.set_value(part.find("now").path)
        assert row.value() == str(tmp_path / "run" / "model.prior")
        assert row.problem() == ""

    def test_a_model_whose_file_has_gone_is_refused(self, window, tmp_path: Path) -> None:
        row, part = self._row(window, tmp_path)
        row.set_value(part.find("now").path)
        part.find("now").file.unlink()
        assert "not on this computer" in row.problem()

    def test_a_model_added_while_the_dialog_is_open_is_offered(
        self, window, tmp_path: Path
    ) -> None:
        row, part = self._row(window, tmp_path)
        part.add(a_model(tmp_path / "later", "later", "Later"))
        assert row.which.findData(str(tmp_path / "later" / "model.prior")) > 0
