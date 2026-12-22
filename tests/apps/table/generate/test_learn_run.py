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
"""A whole campaign, driven exactly as the Optimize dialog drives one.

The stub REINVENT runs chemsuite's own worker script, so the config it is given, the per-step log
line it answers with, the summary CSV that grows as it goes and the cancel are all the real paths;
only the network and the molecules are fakes.
"""

from __future__ import annotations

import threading
from pathlib import Path

import pytest

from chemsuite.apps.table.analysis.mpo import Desirability
from chemsuite.apps.table.generate.config import Interpreter
from chemsuite.apps.table.generate.learn import StepLine
from chemsuite.apps.table.generate.objective import ALERTS, DESCRIPTOR, Endpoint, Objective
from chemsuite.apps.table.generate.runner import GenerateError, learn
from chemsuite.apps.table.generate.stage import CHECKPOINT, LearnOptions, spec_file
from chemsuite.core.jobs import Cancelled, CancelToken
from tests.apps.table.generate.fake import RECORDED_ANALOGS, fake_interpreter, learning_environment

SEED = "O=S(=O)(c1cccc2cnccc12)N1CCCNCC1"


@pytest.fixture
def fake(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Interpreter:
    learning_environment(monkeypatch)
    return Interpreter(str(fake_interpreter(tmp_path / "env")))


@pytest.fixture
def priors(tmp_path: Path) -> Path:
    folder = tmp_path / "priors"
    folder.mkdir()
    for name in (
        "libinvent.prior",
        "linkinvent.prior",
        "reinvent_pubchem.prior",
        "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior",
    ):
        (folder / name).write_bytes(b"not really a model")
    return folder


def an_objective() -> Objective:
    return Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1, hard=True)),
        )
    )


def a_campaign(fake: Interpreter, priors: Path, folder: Path, count: int = 4, **kwargs):
    """One de novo campaign of *count* steps, as the dialog would run it."""
    options = LearnOptions(generator="denovo", steps=count, batch_size=4)
    return learn(fake, folder, options, an_objective(), [], priors, reuse=False, **kwargs)


class TestACampaign:
    def test_the_molecules_come_back_best_first(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        made = a_campaign(fake, priors, tmp_path / "rl")
        assert made.steps == 4
        assert made.count
        assert made.columns["Score"] == sorted(made.columns["Score"], reverse=True)
        assert made.invalid == 4  # the fake's batches each hold one molecule that did not parse

    def test_the_run_leaves_its_config_objective_log_and_checkpoint_behind(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        folder = tmp_path / "rl"
        a_campaign(fake, priors, folder)
        assert "staged_learning" in (folder / "learn.toml").read_text(encoding="utf-8")
        assert "chemsuite-objective" in spec_file(folder).read_text(encoding="utf-8")
        assert "Starting Staged Learning" in (folder / "learn.log").read_text(encoding="utf-8")
        assert (folder / CHECKPOINT).is_file()
        assert (folder / "learning_1.csv").is_file()

    def test_every_step_is_reported_as_it_happens(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        seen: list[StepLine] = []
        a_campaign(fake, priors, tmp_path / "rl", 5, steps=seen.append)
        assert [point.step for point in seen] == [1, 2, 3, 4, 5]
        assert seen[-1].score > seen[0].score  # the fake's campaign learns
        assert seen[0].valid == 0.75  # three of its four molecules parsed

    def test_progress_counts_the_steps_asked_for(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        seen: list[tuple[int, int]] = []
        a_campaign(
            fake,
            priors,
            tmp_path / "rl",
            3,
            progress=lambda done, total: seen.append((done, total)),
        )
        assert seen[0] == (0, 3)
        assert seen[-1] == (3, 3)

    def test_a_seeded_campaign_is_given_its_structures(
        self, fake: Interpreter, priors: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        learning_environment(monkeypatch, rows=RECORDED_ANALOGS)
        folder = tmp_path / "rl"
        options = LearnOptions(generator="analogs", steps=3, batch_size=4)
        learn(fake, folder, options, an_objective(), [SEED], priors, reuse=False)
        assert (folder / "seeds.smi").read_text(encoding="utf-8") == f"{SEED}\n"
        text = (folder / "learn.toml").read_text(encoding="utf-8")
        assert "smiles_file" in text
        assert 'sample_strategy = "multinomial"' in text

    def test_inception_writes_the_molecules_the_memory_starts_with(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        folder = tmp_path / "rl"
        options = LearnOptions(steps=3, batch_size=4, inception=20, inception_sample=5)
        learn(
            fake,
            folder,
            options,
            an_objective(),
            [],
            priors,
            reuse=False,
            inception=["c1ccccc1O", "CCO"],
        )
        written = (folder / "inception.smi").read_text(encoding="utf-8")
        assert written.split() == ["c1ccccc1O", "CCO"]
        text = (folder / "learn.toml").read_text(encoding="utf-8")
        assert "[inception]" in text
        assert "memory_size = 20" in text

    def test_no_inception_file_when_the_memory_is_off(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        folder = tmp_path / "rl"
        options = LearnOptions(steps=3, batch_size=4)
        learn(fake, folder, options, an_objective(), [], priors, reuse=False)
        assert not (folder / "inception.smi").exists()
        assert "[inception]" not in (folder / "learn.toml").read_text(encoding="utf-8")


class TestWhenItGoesWrong:
    def test_a_failed_campaign_is_reported_with_the_end_of_its_log(
        self, fake: Interpreter, priors: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        learning_environment(monkeypatch, "fail")
        with pytest.raises(GenerateError) as raised:
            a_campaign(fake, priors, tmp_path / "rl")
        assert "exit code 1" in str(raised.value)
        assert "asked to fail" in str(raised.value)


class TestCancelling:
    def test_a_stopped_campaign_keeps_its_molecules_and_its_checkpoint(
        self, fake: Interpreter, priors: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        learning_environment(monkeypatch, "wait")
        cancel = CancelToken()
        third = threading.Event()
        folder = tmp_path / "rl"

        def stop_after_three(line: StepLine) -> None:
            if line.step >= 3:
                third.set()

        def cancel_once_going() -> None:
            third.wait(120)
            cancel.cancel()

        threading.Thread(target=cancel_once_going, daemon=True).start()
        with pytest.raises(Cancelled) as raised:
            learn(
                fake,
                folder,
                LearnOptions(generator="denovo", steps=300, batch_size=4),
                an_objective(),
                [],
                priors,
                cancel=cancel,
                steps=stop_after_three,
                reuse=False,
            )
        kept = raised.value.partial
        assert kept is not None
        assert kept.count  # unlike sampling, a cancelled campaign keeps what it made
        assert kept.steps >= 3
        assert (folder / CHECKPOINT).is_file()
