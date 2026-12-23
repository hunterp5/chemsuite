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
"""The staged-learning config: a chemsuite objective as one of REINVENT's scoring components.

The shape asserted here is the one ``docs/generate/phase0.md`` §4b ran end to end, not a reading
of REINVENT's documentation — its own example configs do not validate against its schema (§3a).
"""

from __future__ import annotations

import shlex
import sys
import tomllib
from pathlib import Path

import pytest

from chemsuite.apps.table.column_math.mpo import Desirability
from chemsuite.apps.table.generate.objective import ALERTS, DESCRIPTOR, Endpoint, Objective
from chemsuite.apps.table.generate.stage import (
    SCORER,
    LearnOptions,
    learn_paths,
    render_toml,
    scorer_args,
    spec_file,
    summary_csv,
)

FOLDER = Path("/runs/now")
PRIORS = Path("/priors")
#: a WSL run translates Windows paths, so those tests need Windows ones to translate
WIN_FOLDER = Path("C:/runs/now")
WIN_PRIORS = Path("C:/priors")
windows_only = pytest.mark.skipif(sys.platform != "win32", reason="a WSL path is Windows-only")


def an_objective(method: str = "geometric") -> Objective:
    return Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9, weight=2.0)),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1, hard=True)),
        ),
        method,
    )


def toml_of(
    options: LearnOptions | None = None, *, wsl: bool = False, method: str = "geometric"
) -> dict:
    """The rendered config, parsed, so a test reads values rather than text."""
    options = options or LearnOptions()
    folder, priors = (WIN_FOLDER, WIN_PRIORS) if wsl else (FOLDER, PRIORS)
    paths = learn_paths(options, folder, priors, wsl)
    return tomllib.loads(render_toml(options, paths, an_objective(method)))


def endpoints_of(config: dict) -> list[dict]:
    component = config["stage"][0]["scoring"]["component"][0]
    return component["ExternalProcess"]["endpoint"]


class TestTheOptions:
    def test_the_defaults_round_trip_through_json(self) -> None:
        assert LearnOptions.from_json(LearnOptions().to_json()) == LearnOptions()

    def test_nonsense_falls_back_field_by_field(self) -> None:
        said = {"steps": "many", "sigma": None, "strategy": "wishful", "batch_size": True}
        assert LearnOptions.from_json(said) == LearnOptions()

    def test_anything_that_is_not_an_object_is_the_defaults(self) -> None:
        assert LearnOptions.from_json(None) == LearnOptions()

    @pytest.mark.parametrize(
        ("options", "says"),
        [
            (LearnOptions(steps=0), "at least one step"),
            (LearnOptions(steps=10, min_steps=20), "more than the largest"),
            (LearnOptions(max_score=0.0), "above 0 and at most 1"),
            (LearnOptions(max_score=1.5), "above 0 and at most 1"),
            (LearnOptions(batch_size=0), "at least one molecule"),
            (LearnOptions(sigma=0), "Sigma is above 0"),
            (LearnOptions(rate=0), "learning rate is above 0"),
            (
                LearnOptions(filter_kind="IdenticalMurckoScaffold", bucket_size=0),
                "at least one molecule per scaffold",
            ),
            (
                LearnOptions(filter_kind="IdenticalMurckoScaffold", minscore=1.5),
                "between 0 and 1",
            ),
            (LearnOptions(limit=-1), "0 (all of them) or more"),
        ],
    )
    def test_what_cannot_be_run_is_said_before_the_run_starts(
        self, options: LearnOptions, says: str
    ) -> None:
        # REINVENT validates its config after the run has started, so a bad number would read
        # as a crash (phase 0 section 3a)
        assert says in options.problem()

    def test_the_defaults_can_be_run(self) -> None:
        assert LearnOptions().problem() == ""


class TestTheConfig:
    def test_it_is_a_staged_learning_run(self) -> None:
        config = toml_of()

        assert config["run_type"] == "staged_learning"
        assert config["parameters"]["use_checkpoint"] is False
        assert config["parameters"]["batch_size"] == 64

    def test_the_agent_starts_as_a_copy_of_the_prior(self) -> None:
        parameters = toml_of()["parameters"]

        assert parameters["prior_file"].endswith("reinvent_pubchem.prior")
        assert parameters["agent_file"] == parameters["prior_file"]

    def test_the_learning_strategy_is_written_whole(self) -> None:
        strategy = toml_of(LearnOptions(strategy="dap", sigma=96, rate=0.0002))["learning_strategy"]

        assert strategy == {"type": "dap", "sigma": 96.0, "rate": 0.0002}

    def test_the_stage_carries_its_own_ending(self) -> None:
        stage = toml_of(LearnOptions(steps=250, min_steps=10, max_score=0.8))["stage"][0]

        assert stage["termination"] == "simple"
        assert (stage["min_steps"], stage["max_steps"]) == (10, 250)
        assert stage["max_score"] == 0.8
        assert stage["chkpt_file"].endswith("learning.chkpt")

    def test_a_prior_that_was_not_trained_on_randomized_smiles_is_not_asked_to_be(self) -> None:
        # Mol2Mol warns and overrides us (phase 0 section 4a)
        assert "randomize_smiles" not in toml_of(LearnOptions(generator="analogs"))["parameters"]
        assert "randomize_smiles" in toml_of(LearnOptions(generator="denovo"))["parameters"]

    def test_a_seeded_generator_is_told_where_its_structures_are(self) -> None:
        parameters = toml_of(LearnOptions(generator="analogs"))["parameters"]

        assert Path(parameters["smiles_file"]).name == "seeds.smi"
        assert parameters["sample_strategy"] == "multinomial"

    def test_de_novo_is_given_no_structures_at_all(self) -> None:
        parameters = toml_of(LearnOptions(generator="denovo"))["parameters"]

        assert "smiles_file" not in parameters
        assert "sample_strategy" not in parameters

    def test_only_the_transformer_models_take_a_sampling_strategy(self) -> None:
        parameters = toml_of(LearnOptions(generator="rgroups"))["parameters"]

        assert Path(parameters["smiles_file"]).name == "seeds.smi"
        assert "sample_strategy" not in parameters

    def test_no_diversity_filter_is_written_unless_one_is_asked_for(self) -> None:
        assert "diversity_filter" not in toml_of()
        found = toml_of(
            LearnOptions(filter_kind="IdenticalMurckoScaffold", bucket_size=10, minscore=0.5)
        )["diversity_filter"]

        assert found == {
            "type": "IdenticalMurckoScaffold",
            "bucket_size": 10,
            "minscore": 0.5,
        }

    def test_the_summary_csv_is_where_the_runner_will_look_for_it(self) -> None:
        prefix = toml_of()["parameters"]["summary_csv_prefix"]

        assert Path(prefix).name == "learning"
        assert summary_csv(FOLDER).name == "learning_1.csv"


class TestTheScoringBlock:
    def test_chemsuite_is_one_component_with_an_endpoint_per_property(self) -> None:
        config = toml_of()

        assert config["stage"][0]["scoring"]["type"] == "geometric_mean"
        assert len(config["stage"][0]["scoring"]["component"]) == 1
        assert [item["name"] for item in endpoints_of(config)] == ["QED", "PAINS"]

    def test_the_method_chooses_reinvents_own_aggregator(self) -> None:
        assert toml_of(method="arithmetic")["stage"][0]["scoring"]["type"] == "arithmetic_mean"

    def test_each_endpoints_weight_is_the_profiles(self) -> None:
        assert [item["weight"] for item in endpoints_of(toml_of())] == [2.0, 1.0]

    def test_the_property_is_the_endpoints_name(self) -> None:
        for item in endpoints_of(toml_of()):
            assert item["params"]["property"] == item["name"]

    def test_every_endpoint_names_the_same_program(self) -> None:
        """The component raises if two endpoints disagree on the executable or its arguments."""
        asked = {
            (item["params"]["executable"], item["params"]["args"])
            for item in endpoints_of(toml_of())
        }

        assert len(asked) == 1

    def test_the_program_is_chemsuites_own_interpreter_and_the_scorer(self) -> None:
        params = endpoints_of(toml_of())[0]["params"]

        assert params["executable"] == sys.executable
        assert shlex.split(params["args"]) == ["-I", "-m", SCORER, str(spec_file(FOLDER))]

    @pytest.mark.parametrize(
        "spec",
        [
            r"C:\Users\a chemist\runs\now\objective.json",
            "/home/a chemist/runs/now/objective.json",
            "/runs/now/objective.json",
        ],
    )
    def test_the_path_survives_reinvents_posix_split(self, spec: str) -> None:
        """REINVENT splits ``args`` with shlex, which is POSIX even on Windows: a backslash or a
        space in the path has to come back out exactly as it went in, on either platform."""
        assert shlex.split(scorer_args(spec)) == ["-I", "-m", SCORER, spec]

    @windows_only
    def test_a_wsl_run_sees_the_app_across_the_boundary_but_keeps_its_own_path(self) -> None:
        """The asymmetry phase 0 section 6a measured: REINVENT resolves the executable, so that
        is a WSL path, while the Windows interpreter resolves its own argument."""
        params = endpoints_of(toml_of(wsl=True))[0]["params"]

        assert params["executable"].startswith("/mnt/")
        assert params["executable"].endswith("python.exe")
        assert shlex.split(params["args"])[-1].startswith("C:\\")

    @windows_only
    def test_a_wsl_run_keeps_reinvents_own_files_on_its_own_side(self) -> None:
        config = toml_of(wsl=True)

        assert config["parameters"]["prior_file"].startswith("/mnt/")
        assert config["stage"][0]["chkpt_file"].startswith("/mnt/")


class TestTheDiversityFilters:
    """All five of REINVENT's, each written with only the settings it reads."""

    def block_of(self, **kwargs) -> dict:
        options = LearnOptions(**kwargs)
        paths = learn_paths(options, FOLDER, PRIORS, False)
        return tomllib.loads(render_toml(options, paths, an_objective()))["diversity_filter"]

    def test_no_filter_writes_no_block(self) -> None:
        options = LearnOptions()
        paths = learn_paths(options, FOLDER, PRIORS, False)
        assert "diversity_filter" not in tomllib.loads(render_toml(options, paths, an_objective()))

    def test_a_scaffold_filter_takes_a_bucket_and_a_threshold(self) -> None:
        found = self.block_of(filter_kind="IdenticalMurckoScaffold", bucket_size=10, minscore=0.5)
        assert found == {
            "type": "IdenticalMurckoScaffold",
            "bucket_size": 10,
            "minscore": 0.5,
        }

    def test_scaffold_similarity_takes_a_similarity_too(self) -> None:
        found = self.block_of(filter_kind="ScaffoldSimilarity", minsimilarity=0.7)
        assert found["minsimilarity"] == 0.7
        assert found["bucket_size"] == 25

    def test_penalize_same_smiles_takes_neither_bucket_nor_threshold(self) -> None:
        """REINVENT's own validation says it needs neither, so writing them would mislead."""
        found = self.block_of(filter_kind="PenalizeSameSmiles", penalty_multiplier=0.25)
        assert found == {
            "type": "PenalizeSameSmiles",
            "penalty_multiplier": 0.25,
            "penalty_function": "Step",
        }

    def test_bitbirch_takes_its_clustering_settings(self) -> None:
        found = self.block_of(
            filter_kind="BitBirchDiversityFilter", merge_threshold=0.8, branching_factor=100
        )
        assert found["merge_threshold"] == 0.8
        assert found["branching_factor"] == 100
        assert found["bucket_size"] == 25

    def test_each_filters_own_numbers_are_checked_before_the_run(self) -> None:
        assert (
            "between 0 and 1"
            in LearnOptions(filter_kind="ScaffoldSimilarity", minsimilarity=2.0).problem()
        )
        assert (
            "repeated molecule"
            in LearnOptions(filter_kind="PenalizeSameSmiles", penalty_multiplier=-1.0).problem()
        )
        assert (
            "branching factor"
            in LearnOptions(filter_kind="BitBirchDiversityFilter", branching_factor=0).problem()
        )

    def test_a_setting_the_chosen_filter_ignores_is_not_checked(self) -> None:
        """PenalizeSameSmiles reads no bucket, so a nonsense one cannot block the run."""
        assert LearnOptions(filter_kind="PenalizeSameSmiles", bucket_size=0).problem() == ""


class TestInception:
    def test_it_is_off_by_default(self) -> None:
        options = LearnOptions()
        paths = learn_paths(options, FOLDER, PRIORS, False)
        assert "inception" not in tomllib.loads(render_toml(options, paths, an_objective()))
        assert paths.inception == ""

    def test_a_memory_writes_the_block_and_names_the_file(self) -> None:
        options = LearnOptions(inception=50, inception_sample=10)
        paths = learn_paths(options, FOLDER, PRIORS, False)
        found = tomllib.loads(render_toml(options, paths, an_objective()))["inception"]
        assert found["memory_size"] == 50
        assert found["sample_size"] == 10
        assert found["smiles_file"].endswith("inception.smi")

    def test_the_sample_never_exceeds_the_memory(self) -> None:
        """REINVENT validates it, and would do so only after the run had started."""
        options = LearnOptions(inception=5, inception_sample=50)
        paths = learn_paths(options, FOLDER, PRIORS, False)
        found = tomllib.loads(render_toml(options, paths, an_objective()))["inception"]
        assert found["sample_size"] == 5

    def test_sampling_more_than_the_memory_holds_is_refused(self) -> None:
        said = LearnOptions(inception=5, inception_sample=50).problem()
        assert "more molecules than it holds" in said


class TestCarryingACampaignOn:
    def test_a_fresh_campaign_does_not_use_a_checkpoint(self) -> None:
        options = LearnOptions()
        paths = learn_paths(options, FOLDER, PRIORS, False)
        found = tomllib.loads(render_toml(options, paths, an_objective()))["parameters"]
        assert found["use_checkpoint"] is False

    def test_a_checkpoint_becomes_the_agent(self) -> None:
        """REINVENT reads the agent out of the checkpoint, and ``use_checkpoint`` brings the
        diversity filter's memory back with it."""
        checkpoint = "/runs/before/learning.chkpt"
        options = LearnOptions(continue_from=checkpoint)
        paths = learn_paths(options, FOLDER, PRIORS, False)
        found = tomllib.loads(render_toml(options, paths, an_objective()))["parameters"]
        assert found["use_checkpoint"] is True
        assert found["agent_file"] == checkpoint
        # the prior is still the prior: that is what the run's KL term pulls against
        assert found["prior_file"].endswith("reinvent_pubchem.prior")

    def test_a_checkpoint_outranks_a_fine_tuned_model(self) -> None:
        options = LearnOptions(model="/models/mine.prior", continue_from="/runs/b/learning.chkpt")
        paths = learn_paths(options, FOLDER, PRIORS, False)
        assert paths.agent == "/runs/b/learning.chkpt"


class TestTheSmallestNumberOfSteps:
    def test_a_one_step_campaign_asks_for_no_minimum(self) -> None:
        """REINVENT needs min_steps strictly below max_steps, so 1 and 1 is a config it
        rejects once the run has started (``SectionStage.min_steps_lt_max_steps``)."""
        options = LearnOptions(steps=1)
        paths = learn_paths(options, FOLDER, PRIORS, False)
        found = tomllib.loads(render_toml(options, paths, an_objective()))["stage"][0]
        assert found["min_steps"] == 0
        assert found["max_steps"] == 1

    def test_a_longer_campaign_keeps_its_minimum(self) -> None:
        options = LearnOptions(steps=100, min_steps=10)
        paths = learn_paths(options, FOLDER, PRIORS, False)
        found = tomllib.loads(render_toml(options, paths, an_objective()))["stage"][0]
        assert found["min_steps"] == 10
