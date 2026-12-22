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
"""The worker script, driven exactly as chemsuite drives the real one."""

from __future__ import annotations

import threading
from pathlib import Path

import pytest

from chemsuite.apps.table.generate.config import Interpreter, SampleOptions
from chemsuite.apps.table.generate.runner import GenerateError, Worker, probe, sample
from chemsuite.apps.table.generate.worker import ARGS, BOOT, SCRIPT
from chemsuite.core.jobs import Cancelled, CancelToken
from tests.apps.table.generate.fake import (
    RECORDED_ANALOGS,
    VERSION,
    fake_interpreter,
    recorded_environment,
)

SEED = "O=S(=O)(c1cccc2cnccc12)N1CCCNCC1"


@pytest.fixture
def fake(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Interpreter:
    """An interpreter that runs chemsuite's own worker script against a stub REINVENT."""
    recorded_environment(monkeypatch)
    return Interpreter(str(fake_interpreter(tmp_path / "env")))


@pytest.fixture
def priors(tmp_path: Path) -> Path:
    """A priors folder holding every file, so nothing is reported missing."""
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


class TestTheScript:
    def test_it_is_isolated_so_it_sees_only_its_own_environment(self) -> None:
        assert ARGS == ("-I", "-c")

    def test_it_imports_nothing_of_reinvents(self) -> None:
        assert "import reinvent" not in SCRIPT
        assert "import torch" not in SCRIPT

    def test_it_reaches_reinvents_entry_point_without_a_script_on_the_path(self) -> None:
        assert BOOT in SCRIPT
        assert "main_script()" in BOOT


class TestStarting:
    def test_the_worker_answers_with_reinvents_version(self, fake: Interpreter) -> None:
        worker = Worker(fake)
        try:
            reply = worker.hello()
        finally:
            worker.close()
        assert reply["ok"]
        assert reply["version"] == VERSION

    def test_the_test_button_reports_the_version(self, fake: Interpreter) -> None:
        ok, message = probe(fake)
        assert ok
        assert message == VERSION

    def test_an_interpreter_that_cannot_start_is_reported(self, tmp_path: Path) -> None:
        ok, message = probe(Interpreter(str(tmp_path / "no-such-python")))
        assert not ok
        assert "Could not start" in message

    def test_nothing_configured_is_reported_without_starting_anything(self) -> None:
        assert probe(None) == (False, "Not set.")
        assert probe(Interpreter("  ")) == (False, "Not set.")


class TestSampling:
    def test_de_novo_molecules_come_back_as_rows(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        made = sample(
            fake,
            tmp_path / "run",
            SampleOptions(generator="denovo", per_input=4),
            [],
            priors,
            reuse=False,
        )
        assert made.count == 3  # one of the four recorded rows did not parse
        assert made.invalid == 1
        assert made.columns["Structure"][0].startswith("COCC(=O)")

    def test_the_run_leaves_its_config_and_log_behind(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        folder = tmp_path / "run"
        sample(fake, folder, SampleOptions(generator="denovo"), [], priors, reuse=False)
        assert (folder / "run.toml").is_file()
        assert "Starting Sampling" in (folder / "run.log").read_text(encoding="utf-8")
        assert (folder / "sampled.csv").is_file()

    def test_a_seeded_generator_is_given_its_seeds(
        self, fake: Interpreter, priors: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        recorded_environment(monkeypatch, RECORDED_ANALOGS)
        folder = tmp_path / "run"
        made = sample(fake, folder, SampleOptions(generator="analogs"), [SEED], priors, reuse=False)
        assert (folder / "seeds.smi").read_text(encoding="utf-8") == f"{SEED}\n"
        assert made.columns["Input Structure"][0] == SEED
        assert "Tanimoto" in made.columns

    def test_the_seed_itself_is_not_handed_back_as_a_new_molecule(
        self, fake: Interpreter, priors: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # Beamsearch always returns the input as its own top hit (phase 0 section 4a).
        recorded_environment(monkeypatch, RECORDED_ANALOGS)
        made = sample(
            fake,
            tmp_path / "run",
            SampleOptions(generator="analogs", strategy="beamsearch"),
            [SEED],
            priors,
            reuse=False,
        )
        assert made.same_as_input == 1
        assert SEED not in made.columns["Structure"]

    def test_it_can_be_kept_when_asked_for(
        self, fake: Interpreter, priors: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        recorded_environment(monkeypatch, RECORDED_ANALOGS)
        made = sample(
            tmp_path and fake,
            tmp_path / "run",
            SampleOptions(generator="analogs", drop_input=False),
            [SEED],
            priors,
            reuse=False,
        )
        assert made.same_as_input == 0
        assert SEED in made.columns["Structure"]

    def test_the_log_is_passed_on_as_it_arrives(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        seen: list[str] = []
        sample(
            fake,
            tmp_path / "run",
            SampleOptions(generator="denovo"),
            [],
            priors,
            messages=seen.append,
            reuse=False,
        )
        assert any("Starting Sampling" in text for text in seen)

    def test_progress_ends_at_what_was_made(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        seen: list[tuple[int, int]] = []
        made = sample(
            fake,
            tmp_path / "run",
            SampleOptions(generator="denovo"),
            [],
            priors,
            progress=lambda done, total: seen.append((done, total)),
            reuse=False,
        )
        assert seen[0] == (0, 0)  # a run is one unit of unknown length
        assert seen[-1] == (made.count, made.count)


class TestWhenItGoesWrong:
    def test_a_failed_run_is_reported_with_the_end_of_its_log(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        with pytest.raises(GenerateError) as raised:
            sample(
                fake,
                tmp_path / "run",
                SampleOptions(generator="analogs"),
                ["FAIL"],
                priors,
                reuse=False,
            )
        assert "exit code 1" in str(raised.value)
        assert "asked to fail" in str(raised.value)

    def test_a_run_that_dies_outright_is_reported(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        with pytest.raises(GenerateError):
            sample(
                fake,
                tmp_path / "run",
                SampleOptions(generator="analogs"),
                ["CRASH"],
                priors,
                reuse=False,
            )

    def test_an_error_in_the_log_is_not_taken_for_failure(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        # Every real run logs ERROR for a prior whose embedded hash is stale (phase 0 section 5a).
        folder = tmp_path / "run"
        made = sample(fake, folder, SampleOptions(generator="denovo"), [], priors, reuse=False)
        assert "has invalid hash" in (folder / "run.log").read_text(encoding="utf-8")
        assert made.count == 3


class TestCancelling:
    def test_a_cancelled_run_keeps_the_molecules_it_had_written(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        cancel = CancelToken()
        started = threading.Event()

        def stop_once_running(text: str) -> None:
            if "Collected" in text:
                started.set()

        def cancel_once_started() -> None:
            started.wait(60)
            cancel.cancel()

        threading.Thread(target=cancel_once_started, daemon=True).start()
        with pytest.raises(Cancelled) as raised:
            sample(
                fake,
                tmp_path / "run",
                SampleOptions(generator="analogs"),
                ["PARTIAL"],
                priors,
                cancel=cancel,
                messages=stop_once_running,
                reuse=False,
            )
        partial = raised.value.partial
        assert partial is not None
        assert partial.count == 2  # the rows written before the stop, out of four recorded
        assert partial.columns["Structure"]

    def test_a_cancel_before_anything_is_written_still_ends_cleanly(
        self, fake: Interpreter, priors: Path, tmp_path: Path
    ) -> None:
        cancel = CancelToken()
        cancel.cancel()
        with pytest.raises(Cancelled) as raised:
            sample(
                fake,
                tmp_path / "run",
                SampleOptions(generator="analogs"),
                ["SLOW"],
                priors,
                cancel=cancel,
                reuse=False,
            )
        partial = raised.value.partial
        assert partial is not None
        assert partial.count == 0
