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
"""A fine-tune's options, the config they render, the split, and the lines a run prints."""

from __future__ import annotations

import math
import tomllib
from pathlib import Path

from chemsuite.apps.table.generate.config import SampleOptions, run_paths
from chemsuite.apps.table.generate.stage import LearnOptions, learn_paths
from chemsuite.apps.table.generate.tune import (
    TuneOptions,
    best_epoch_of,
    checkpoint_for,
    checkpoints_in,
    epoch_of,
    model_file,
    render_smiles,
    render_toml,
    save_every,
    split,
    tune_paths,
)

PRIORS = Path("/priors")


def config_for(options: TuneOptions, folder: Path = Path("/runs/tune")) -> dict:
    """The TOML a fine-tune would be given, parsed back."""
    text = render_toml(options, tune_paths(options, folder, PRIORS, False))
    return tomllib.loads(text)


class TestTheOptions:
    def test_they_survive_being_saved_and_read_back(self) -> None:
        options = TuneOptions(generator="analogs", epochs=30, validation=0.2, save_every=5)
        assert TuneOptions.from_json(options.to_json()) == options

    def test_nonsense_in_a_saved_document_falls_back_to_the_defaults(self) -> None:
        options = TuneOptions.from_json({"generator": "rgroups", "epochs": "lots"})
        assert options == TuneOptions()

    def test_a_generator_that_cannot_be_fine_tuned_is_refused(self) -> None:
        assert "De novo and Analogs" in TuneOptions(generator="rgroups").problem()

    def test_epochs_and_batches_are_checked_before_the_run_starts(self) -> None:
        # REINVENT validates its config after the run has started (phase 0 section 3a).
        assert TuneOptions(epochs=0).problem()
        assert TuneOptions(batch_size=0).problem()
        assert TuneOptions(validation=1.0).problem()
        assert TuneOptions(pair_similarity=0.0).problem()
        assert TuneOptions().problem() == ""

    def test_checkpoints_are_about_ten_over_the_run(self) -> None:
        # Each one is the size of the prior, so saving every epoch is a cost, not a default.
        assert save_every(TuneOptions(epochs=5)) == 1
        assert save_every(TuneOptions(epochs=100)) == 10
        assert save_every(TuneOptions(epochs=100, save_every=3)) == 3


class TestTheConfig:
    def test_a_de_novo_fine_tune_names_its_three_files(self) -> None:
        parameters = config_for(TuneOptions())["parameters"]
        assert parameters["input_model_file"].endswith("reinvent_pubchem.prior")
        assert parameters["output_model_file"].endswith("model.prior")
        assert parameters["smiles_file"].endswith("training.smi")
        assert parameters["num_epochs"] == 20
        assert parameters["sample_batch_size"] >= 100  # the schema refuses less
        assert parameters["num_refs"] == 0
        assert "pairs" not in parameters

    def test_holding_rows_back_names_the_validation_file(self) -> None:
        assert "validation_smiles_file" in config_for(TuneOptions())["parameters"]
        assert "validation_smiles_file" not in config_for(TuneOptions(validation=0.0))["parameters"]

    def test_analogs_is_trained_on_pairs(self) -> None:
        parameters = config_for(TuneOptions(generator="analogs", pair_similarity=0.6))["parameters"]
        assert parameters["input_model_file"].endswith("_dict_voc.prior")
        assert parameters["pairs"]["type"] == "tanimoto"
        assert parameters["pairs"]["lower_threshold"] == 0.6

    def test_the_run_type_is_transfer_learning(self) -> None:
        assert config_for(TuneOptions())["run_type"] == "transfer_learning"

    def test_a_model_already_fine_tuned_can_be_fine_tuned_again(self) -> None:
        options = TuneOptions()
        paths = tune_paths(options, Path("/runs/tune"), PRIORS, False, "/models/series.prior")
        assert paths.input_model.endswith("series.prior")


class TestTheSplit:
    def test_a_tenth_is_held_back_and_nothing_is_in_both(self) -> None:
        molecules = [f"C{index}" for index in range(100)]
        training, held = split(molecules, TuneOptions())
        assert len(held) == 10
        assert len(training) == 90
        assert not set(training) & set(held)
        assert sorted(training + held) == sorted(molecules)

    def test_the_same_molecules_split_the_same_way_every_time(self) -> None:
        molecules = [f"C{index}" for index in range(50)]
        assert split(molecules, TuneOptions()) == split(molecules, TuneOptions())

    def test_it_is_a_sample_rather_than_the_last_rows(self) -> None:
        # A table is usually sorted by something, so holding back its tail would hold back one
        # end of a series rather than a sample of it.
        _training, held = split([f"C{index}" for index in range(100)], TuneOptions())
        assert held != [f"C{index}" for index in range(90, 100)]

    def test_blank_cells_are_skipped(self) -> None:
        training, held = split(["CCO", "", "  ", "CCC"], TuneOptions(validation=0.0))
        assert training == ["CCO", "CCC"]
        assert held == []

    def test_nothing_is_held_back_when_that_was_asked_for_or_there_is_too_little(self) -> None:
        assert split(["CCO", "CCC"], TuneOptions(validation=0.0))[1] == []
        assert split(["CCO"], TuneOptions())[1] == []

    def test_a_smi_file_is_one_molecule_a_line(self) -> None:
        assert render_smiles(["CCO", "CCC"]) == "CCO\nCCC\n"


class TestTheModelFiles:
    def test_a_checkpoint_is_named_as_reinvent_names_it(self, tmp_path: Path) -> None:
        assert checkpoint_for(tmp_path, 7).name == "model.prior.7.chkpt"
        assert model_file(tmp_path).name == "model.prior"

    def test_the_checkpoints_a_run_left_are_found_in_epoch_order(self, tmp_path: Path) -> None:
        for epoch in (2, 10, 1):
            checkpoint_for(tmp_path, epoch).write_text("a model", encoding="utf-8")
        model_file(tmp_path).write_text("a model", encoding="utf-8")
        (tmp_path / "model.prior.notanepoch.chkpt").write_text("junk", encoding="utf-8")
        assert [path.name for path in checkpoints_in(tmp_path)] == [
            "model.prior.1.chkpt",
            "model.prior.2.chkpt",
            "model.prior.10.chkpt",
        ]


class TestTheLinesARunPrints:
    def test_tqdms_own_bar_carries_the_epoch(self) -> None:
        assert epoch_of("Epoch 3|##########|00:12") == 3

    def test_so_does_a_cuda_runs_memory_line(self) -> None:
        assert epoch_of("1882 MiB GPU memory used in epoch 7") == 7

    def test_an_ordinary_line_reports_no_epoch(self) -> None:
        assert epoch_of("Read 180 input SMILES from training.smi") == 0

    def test_the_verdict_names_the_best_epoch_and_its_loss(self) -> None:
        assert best_epoch_of("Best validation loss (0.812) was at epoch 4") == (4, 0.812)

    def test_without_a_validation_set_there_is_no_verdict(self) -> None:
        epoch, loss = best_epoch_of("Finished REINVENT")
        assert epoch == 0
        assert math.isnan(loss)


class TestTheOtherRunTypesUseTheModel:
    def test_sampling_reads_the_fine_tuned_model_instead_of_the_prior(self) -> None:
        options = SampleOptions(model="/models/series.prior")
        assert run_paths(options, Path("/runs"), PRIORS, False).prior.endswith("series.prior")

    def test_a_campaign_starts_its_agent_from_it_and_keeps_the_stock_prior(self) -> None:
        # The prior is what the KL term pulls against: a fine-tuned agent against itself as the
        # prior would have nothing to learn from.
        paths = learn_paths(
            LearnOptions(model="/models/series.prior"), Path("/runs"), PRIORS, False
        )
        assert paths.agent.endswith("series.prior")
        assert paths.prior.endswith("reinvent_pubchem.prior")
