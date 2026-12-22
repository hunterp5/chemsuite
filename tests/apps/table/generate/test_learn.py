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
"""Following a campaign: its log line, and the molecules its summary CSV holds.

The log line asserted here is the one this project's own REINVENT install writes, copied from a
run under ``~/reinvent/runs``, not a guess at the format.
"""

from __future__ import annotations

import math
from pathlib import Path

from chemsuite.apps.table.generate.learn import (
    LearnResult,
    StepLine,
    read_learned,
    step_of,
    summary,
)

LINE = "08:38:43 <INFO> Score: 0.59 Agent NLL: 36.17 Valid:  98% Step: 1"
HEADER = "Agent,Prior,Target,Score,SMILES,SMILES_state,QED,QED (raw),step"


def written(folder: Path, rows: list[str], header: str = HEADER) -> Path:
    path = folder / "learning_1.csv"
    path.write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")
    return path


class TestTheLogLine:
    def test_a_real_step_line_is_read_whole(self) -> None:
        assert step_of(LINE) == StepLine(step=1, score=0.59, nll=36.17, valid=0.98)

    def test_validity_is_a_fraction_not_a_percentage(self) -> None:
        found = step_of("Score: 0.70 Agent NLL: 30.00 Valid: 100% Step: 12")
        assert found is not None
        assert found.valid == 1.0

    def test_a_line_without_a_score_is_not_a_step(self) -> None:
        # Sampling logs "Step:" lines of its own, and the worker forwards those too.
        assert step_of("Step: still going") is None
        assert step_of("Starting Staged Learning") is None

    def test_what_the_line_leaves_out_is_not_a_number(self) -> None:
        found = step_of("Score: 0.42 Step: 7")
        assert found is not None
        assert found.step == 7
        assert math.isnan(found.nll)
        assert math.isnan(found.valid)

    def test_a_point_round_trips_through_the_document(self) -> None:
        point = StepLine(step=4, score=0.5, nll=31.0, valid=0.95)
        assert StepLine.from_json(point.to_json()) == point

    def test_nonsense_from_a_document_is_not_a_point(self) -> None:
        assert StepLine.from_json("step 4") is None
        assert StepLine.from_json([]) is None
        assert StepLine.from_json(["x", 1]) is None

    def test_a_point_saved_without_its_extras_comes_back(self) -> None:
        found = StepLine.from_json([3, 0.4])
        assert found is not None
        assert (found.step, found.score) == (3, 0.4)
        assert math.isnan(found.nll)


class TestReadingTheMolecules:
    def test_nothing_written_is_an_empty_result_not_an_error(self, tmp_path: Path) -> None:
        assert read_learned(tmp_path / "gone.csv") == LearnResult()
        blank = tmp_path / "blank.csv"
        blank.write_text("", encoding="utf-8")
        assert read_learned(blank).count == 0
        assert read_learned(written(tmp_path, [])).count == 0

    def test_the_best_molecule_comes_first(self, tmp_path: Path) -> None:
        path = written(
            tmp_path,
            [
                "39.0,38.0,36.0,0.400,CCO,1,0.4,4.0,1",
                "38.0,38.0,36.0,0.900,CCN,1,0.9,9.0,2",
                "37.0,38.0,36.0,0.600,CCC,1,0.6,6.0,3",
            ],
        )
        made = read_learned(path)
        assert made.columns["Structure"] == ["CCN", "CCC", "CCO"]
        assert made.best == 0.9
        assert made.steps == 3

    def test_a_molecule_sampled_again_is_kept_once_at_its_best(self, tmp_path: Path) -> None:
        path = written(
            tmp_path,
            [
                "39.0,38.0,36.0,0.400,CCO,1,0.4,4.0,1",
                "38.0,38.0,36.0,0.800,CCO,1,0.8,8.0,2",
                "37.0,38.0,36.0,0.500,CCN,1,0.5,5.0,3",
            ],
        )
        made = read_learned(path)
        assert made.columns["Structure"] == ["CCO", "CCN"]
        assert made.columns["Score"] == ["0.800", "0.500"]
        assert made.duplicates == 1
        assert made.sampled == 3

    def test_a_molecule_that_did_not_parse_is_left_out(self, tmp_path: Path) -> None:
        path = written(
            tmp_path,
            [
                "39.0,38.0,36.0,0.400,CCO,1,0.4,4.0,1",
                "38.0,38.0,36.0,0.000,BROKEN,0,0.0,0.0,1",
            ],
        )
        made = read_learned(path)
        assert made.count == 1
        assert made.invalid == 1
        assert "SMILES_state" not in made.columns

    def test_only_the_best_are_kept_when_a_limit_is_given(self, tmp_path: Path) -> None:
        rows = [f"39.0,38.0,36.0,{0.1 * i:.3f},C{'C' * i}O,1,0.4,4.0,{i}" for i in range(1, 7)]
        made = read_learned(written(tmp_path, rows), limit=2)
        assert made.count == 2
        assert made.columns["Score"] == ["0.600", "0.500"]
        assert made.sampled == 6  # what the run sampled is still reported

    def test_the_columns_are_named_for_the_table(self, tmp_path: Path) -> None:
        made = read_learned(written(tmp_path, ["39.0,38.0,36.0,0.4,CCO,1,0.4,4.0,1"]))
        assert list(made.columns) == [
            "Agent NLL",
            "Prior NLL",
            "Target NLL",
            "Score",
            "Structure",
            "QED",
            "QED (raw)",
            "Step",
        ]
        assert made.structures == ("Structure",)

    def test_a_molecule_with_no_score_sorts_last(self, tmp_path: Path) -> None:
        path = written(
            tmp_path,
            [
                "39.0,38.0,36.0,,CCO,1,0.4,4.0,1",
                "38.0,38.0,36.0,0.100,CCN,1,0.1,1.0,2",
            ],
        )
        assert read_learned(path).columns["Structure"] == ["CCN", "CCO"]


class TestTheSummaryLine:
    def test_a_finished_campaign_says_what_it_kept(self) -> None:
        result = LearnResult(columns={"Structure": ["CCO"]}, sampled=64, steps=25, best=0.84)
        assert summary(result, 25) == "25 steps, 1 molecule kept of 64 sampled, best molecule 0.840"

    def test_a_stopped_campaign_says_how_far_it_got(self) -> None:
        result = LearnResult(columns={"Structure": ["CCO"]}, sampled=12, steps=3)
        assert summary(result, 25).startswith("3 of 25 steps")
