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
"""A whole fine-tune, driven exactly as the Fine-tune dialog drives one.

The stub REINVENT runs chemsuite's own worker script, so the config it is given, the epoch lines
it answers with, the checkpoints it writes and the cancel are all the real paths; only the
training itself is a fake.
"""

from __future__ import annotations

import threading
from pathlib import Path

import pytest

from chemsuite.apps.table.generate.config import Interpreter
from chemsuite.apps.table.generate.runner import GenerateError, tune
from chemsuite.apps.table.generate.tune import TuneOptions, checkpoints_in, model_file
from chemsuite.core.jobs import Cancelled, CancelToken
from tests.apps.table.generate.fake import fake_interpreter, tuning_environment

MOLECULES = [f"CCOC(=O)N{'C' * (index % 5 + 1)}c1ccccc1" for index in range(40)]


@pytest.fixture
def fake(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Interpreter:
    tuning_environment(monkeypatch)
    return Interpreter(str(fake_interpreter(tmp_path / "env")))


@pytest.fixture
def priors(tmp_path: Path) -> Path:
    folder = tmp_path / "priors"
    folder.mkdir()
    for name in (
        "reinvent_pubchem.prior",
        "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior",
    ):
        (folder / name).write_bytes(b"not really a model")
    return folder


def a_fine_tune(fake: Interpreter, priors: Path, folder: Path, count: int = 6, **kwargs):
    """One de novo fine-tune of *count* epochs, as the dialog would run it."""
    options = TuneOptions(generator="denovo", epochs=count, batch_size=4, save_every=2)
    return tune(fake, folder, options, MOLECULES, priors, reuse=False, **kwargs)


class TestAFineTune:
    def test_it_keeps_one_model_and_says_how_the_training_went(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        made = a_fine_tune(fake, priors, tmp_path / "tune")
        assert made.ok
        assert made.model == model_file(tmp_path / "tune")
        assert made.model.is_file()
        assert made.epochs == 6
        assert (made.trained, made.held_back) == (36, 4)
        assert (made.best_epoch, made.best_loss) == (4, 0.812)
        assert made.size > 0

    def test_the_model_kept_is_the_best_epochs_not_the_last(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        # The last epoch of a fine-tune is usually the most overfitted one.
        made = a_fine_tune(fake, priors, tmp_path / "tune")
        assert "after 4 epochs" in made.model.read_text(encoding="utf-8")

    def test_no_other_checkpoint_is_left_behind(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        # Each is the size of the prior, so a long run would otherwise leave gigabytes.
        folder = tmp_path / "tune"
        a_fine_tune(fake, priors, folder)
        assert checkpoints_in(folder) == []

    def test_the_run_leaves_its_config_molecules_and_log_behind(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        folder = tmp_path / "tune"
        a_fine_tune(fake, priors, folder)
        assert "transfer_learning" in (folder / "tune.toml").read_text(encoding="utf-8")
        assert len((folder / "training.smi").read_text(encoding="utf-8").splitlines()) == 36
        assert len((folder / "validation.smi").read_text(encoding="utf-8").splitlines()) == 4
        assert "Starting Transfer Learning" in (folder / "tune.log").read_text(encoding="utf-8")

    def test_every_epoch_is_reported_as_it_happens(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        seen: list[int] = []
        a_fine_tune(fake, priors, tmp_path / "tune", 5, epochs=seen.append)
        assert seen == [1, 2, 3, 4, 5]

    def test_progress_counts_the_epochs_asked_for(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        seen: list[tuple[int, int]] = []
        a_fine_tune(
            fake,
            priors,
            tmp_path / "tune",
            3,
            progress=lambda done, total: seen.append((done, total)),
        )
        assert seen[0] == (0, 3)
        assert seen[-1] == (3, 3)

    def test_holding_nothing_back_leaves_the_last_epochs_model_and_no_verdict(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        folder = tmp_path / "tune"
        options = TuneOptions(generator="denovo", epochs=4, validation=0.0, save_every=2)
        made = tune(fake, folder, options, MOLECULES, priors, reuse=False)
        assert not (folder / "validation.smi").exists()
        assert made.best_epoch == 0
        assert "after 4 epochs" in made.model.read_text(encoding="utf-8")

    def test_analogs_is_fine_tuned_on_pairs(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        folder = tmp_path / "tune"
        options = TuneOptions(generator="analogs", epochs=3, save_every=1)
        assert tune(fake, folder, options, MOLECULES, priors, reuse=False).ok
        assert "pairs.type" in (folder / "tune.toml").read_text(encoding="utf-8")
        assert "training pairs" in (folder / "tune.log").read_text(encoding="utf-8")


class TestWhenItGoesWrong:
    def test_a_failed_fine_tune_is_reported_with_the_end_of_its_log(
        self, fake: Interpreter, priors: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        tuning_environment(monkeypatch, "fail")
        with pytest.raises(GenerateError) as raised:
            a_fine_tune(fake, priors, tmp_path / "tune")
        assert "exit code 1" in str(raised.value)
        assert "asked to fail" in str(raised.value)


class TestCancelling:
    def test_a_stopped_fine_tune_keeps_the_model_it_had_reached(
        self, fake: Interpreter, priors: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        tuning_environment(monkeypatch, "wait")
        cancel = CancelToken()
        reached = threading.Event()
        folder = tmp_path / "tune"

        def stop_after_four(epoch: int) -> None:
            if epoch >= 4:
                reached.set()

        def cancel_once_going() -> None:
            reached.wait(120)
            cancel.cancel()

        threading.Thread(target=cancel_once_going, daemon=True).start()
        with pytest.raises(Cancelled) as raised:
            tune(
                fake,
                folder,
                TuneOptions(generator="denovo", epochs=300, save_every=1),
                MOLECULES,
                priors,
                cancel=cancel,
                epochs=stop_after_four,
                reuse=False,
            )
        kept = raised.value.partial
        assert kept is not None
        assert kept.ok  # a half-trained model is still a model
        assert kept.epochs >= 4
        assert kept.model.is_file()
        assert checkpoints_in(folder) == []
