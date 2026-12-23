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
"""The scorer REINVENT runs, through a real pipe.

REINVENT's end of this cannot be tested — it is not installed on CI — so the contract is tested
from the other side: the program is run as REINVENT runs it, with SMILES on stdin, and what it
prints is held to the four rules in :mod:`chemsuite.apps.table.generate.score`. Each rule is a way a
campaign of hours dies, so each one has a test of its own.

:func:`chemsuite.apps.table.generate.score.main` is never called in process: it points fd 1 at
stderr, which would take pytest's own capture with it.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from chemsuite.apps.table.column_math.mpo import Desirability
from chemsuite.apps.table.generate.objective import ALERTS, DESCRIPTOR, Endpoint, Objective
from chemsuite.apps.table.generate.score import (
    VALUE_SUFFIX,
    blank_payload,
    payload_for,
    read_smiles,
)

MODULE = "chemsuite.apps.table.generate.score"
#: a batch as a generator really produces one: good molecules, nonsense, and a blank
BATCH = ["CCO", "c1ccccc1O", "not a molecule", ""]


def an_objective() -> Objective:
    return Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1, hard=True)),
        )
    )


def spec_at(folder: Path, objective: Objective | None = None) -> Path:
    path = folder / "objective.json"
    path.write_text((objective or an_objective()).to_json(), encoding="utf-8")
    return path


def run_scorer(args: list[str], smiles: list[str]) -> subprocess.CompletedProcess:
    """The scorer, run the way ``ExternalProcess`` runs it: argv, then SMILES on stdin."""
    return subprocess.run(
        [sys.executable, "-I", "-m", MODULE, *args],
        input="\n".join(smiles),
        capture_output=True,
        text=True,
        check=False,
    )


def payload_of(done: subprocess.CompletedProcess) -> dict:
    data = json.loads(done.stdout)
    assert data["version"] == 1
    return data["payload"]


class TestReadingTheBatch:
    def test_the_batch_keeps_its_length(self) -> None:
        assert read_smiles("CCO\n\nc1ccccc1") == ["CCO", "", "c1ccccc1"]

    def test_a_trailing_newline_means_the_last_molecule_is_empty(self) -> None:
        """REINVENT joins its batch with newlines and adds none at the end, so a trailing one
        is a molecule — an empty one, which a generator does produce. Dropping it would leave
        the reply a value short and end the run on a mismatch."""
        assert read_smiles("CCO\nCCN\n") == ["CCO", "CCN", ""]

    def test_nothing_at_all_is_an_empty_batch(self) -> None:
        assert read_smiles("") == []


@pytest.fixture(scope="module")
def scored_batch(tmp_path_factory) -> dict:
    """One real run of the scorer over :data:`BATCH`, read by the tests below."""
    done = run_scorer([str(spec_at(tmp_path_factory.mktemp("score")))], BATCH)
    assert done.returncode == 0, done.stderr
    return payload_of(done)


class TestThePayload:
    def test_each_endpoint_is_a_property_with_its_value_beside_it(self, scored_batch) -> None:
        assert sorted(scored_batch) == [
            "PAINS",
            "PAINS" + VALUE_SUFFIX,
            "QED",
            "QED" + VALUE_SUFFIX,
        ]

    def test_every_value_is_a_list_as_long_as_the_batch(self, scored_batch) -> None:
        # rule 2: REINVENT zips the metadata, so a scalar kills the run several frames deep
        for name, part in scored_batch.items():
            assert isinstance(part, list), name
            assert len(part) == len(BATCH), name

    def test_no_score_is_ever_missing(self, scored_batch) -> None:
        # rule 3: a molecule nothing can be computed for is worth nothing, not unknown
        for name in ("QED", "PAINS"):
            assert all(isinstance(value, float) for value in scored_batch[name])
            assert scored_batch[name][2:] == [0.0, 0.0]

    def test_a_raw_value_that_could_not_be_computed_is_null(self, scored_batch) -> None:
        assert scored_batch["QED" + VALUE_SUFFIX][2:] == [None, None]
        assert scored_batch["QED" + VALUE_SUFFIX][0] == pytest.approx(0.4068, abs=1e-3)

    def test_the_scores_are_desirabilities(self, scored_batch) -> None:
        assert scored_batch["QED"][0] == pytest.approx((0.4068 - 0.3) / 0.6, abs=1e-3)
        assert scored_batch["PAINS"][0] == 1.0

    def test_nothing_but_the_payload_reaches_stdout(self, tmp_path: Path) -> None:
        # rule 4: one line of JSON, whatever RDKit or a library printed on the way
        done = run_scorer([str(spec_at(tmp_path))], ["c1ccccc1[N+](=O)[O-]"])
        assert done.stdout.count("\n") == 1
        assert json.loads(done.stdout)["payload"]["QED"]


class TestTheHeaderNeverChanges:
    """REINVENT's ``RLCSVReporter.submit`` raises ``CSV header changed between steps`` if one
    batch's keys differ from the last's, so a batch that fails must answer with the same keys."""

    def test_a_failed_batch_answers_with_the_keys_a_scored_one_would(self) -> None:
        objective = an_objective()
        scored = payload_for(objective, ["CCO", "c1ccccc1"])
        blank = blank_payload(objective.names, 2)

        assert list(blank) == list(scored)

    def test_a_failed_batch_scores_nothing_without_leaving_a_value_missing(self) -> None:
        blank = blank_payload(an_objective().names, 3)

        assert blank["QED"] == [0.0, 0.0, 0.0]
        assert blank["QED" + VALUE_SUFFIX] == [None, None, None]


class TestWhenSomethingIsWrong:
    """Rule 1: this program never exits non-zero, whatever happened."""

    def test_a_spec_that_is_not_there(self, tmp_path: Path) -> None:
        done = run_scorer([str(tmp_path / "gone.json")], BATCH)

        assert done.returncode == 0
        assert payload_of(done) == {}
        assert "chemsuite score:" in done.stderr

    def test_a_spec_that_is_not_an_objective(self, tmp_path: Path) -> None:
        path = tmp_path / "objective.json"
        path.write_text('{"format": "chemsuite-mpo"}', encoding="utf-8")
        done = run_scorer([str(path)], BATCH)

        assert done.returncode == 0
        assert payload_of(done) == {}
        assert "not a chemsuite objective" in done.stderr

    def test_no_spec_at_all(self) -> None:
        done = run_scorer([], BATCH)

        assert done.returncode == 0
        assert payload_of(done) == {}
        assert "usage:" in done.stderr

    def test_an_endpoint_that_cannot_be_computed(self, tmp_path: Path) -> None:
        """An objective is refused as a whole rather than scored in part."""
        refused = Objective(
            (
                Endpoint(DESCRIPTOR, "QED", Desirability("QED")),
                Endpoint(DESCRIPTOR, "CNS_MPO", Desirability("CNS MPO")),
            )
        )
        done = run_scorer([str(spec_at(tmp_path, refused))], BATCH)

        assert done.returncode == 0
        assert payload_of(done) == {}
        assert "seconds a molecule" in done.stderr

    def test_an_empty_batch(self, tmp_path: Path) -> None:
        done = run_scorer([str(spec_at(tmp_path))], [])

        assert done.returncode == 0
        assert payload_of(done) == {"QED": [], "QED value": [], "PAINS": [], "PAINS value": []}
