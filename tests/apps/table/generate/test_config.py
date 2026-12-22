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
"""The interpreter REINVENT runs in, and the TOML chemsuite writes for it."""

from __future__ import annotations

import sys
import tomllib
from pathlib import Path, PurePosixPath

import pytest

from chemsuite.apps.table.generate import config, priors
from chemsuite.apps.table.generate.config import (
    GENERATORS,
    PYTHON_TOOL,
    WSL_EXE_TOOL,
    WSL_TOOL,
    SampleOptions,
    generator_for,
    inception_problem,
    interpreter,
    native_python,
    ready_problem,
    render_seeds,
    render_toml,
    run_paths,
    seed_problem,
    wsl_file,
    wsl_launcher,
    wsl_python,
)
from chemsuite.core.settings import Settings

ANALOG = "O=S(=O)(c1cccc2cnccc12)N1CCCNCC1"  # CHEMBL38380, the phase 0 reference seed
windows_only = pytest.mark.skipif(sys.platform != "win32", reason="a WSL path is Windows-only")


def toml_of(options: SampleOptions, *, wsl: bool = False) -> dict:
    """The rendered config, parsed, so a test reads values rather than text."""
    paths = run_paths(options, Path("/runs/now"), Path("/priors"), wsl)
    return tomllib.loads(render_toml(options, paths))


class TestTheGenerators:
    def test_there_are_four_and_each_has_a_pinned_prior(self) -> None:
        assert [item.key for item in GENERATORS] == ["analogs", "rgroups", "linker", "denovo"]
        for item in GENERATORS:
            assert item.prior in priors.PRIOR_BY_NAME, item.prior

    def test_every_prior_a_generator_needs_is_one_we_download(self) -> None:
        wanted = {item.prior for item in GENERATORS}
        assert wanted == {item.name for item in priors.NEEDED}

    def test_each_one_is_labeled_with_the_model_reinvent_calls_it(self) -> None:
        # So a chemist reading REINVENT's own configs, logs or papers can tell which is which.
        assert {item.key: item.label for item in GENERATORS} == {
            "analogs": "Analogs (Mol2Mol)",
            "rgroups": "R-groups (LibInvent)",
            "linker": "Linker (LinkInvent)",
            "denovo": "De novo (Reinvent)",
        }

    def test_an_unknown_key_is_an_error_rather_than_a_default(self) -> None:
        with pytest.raises(KeyError):
            generator_for("pepinvent")


class TestTheSamplingConfig:
    def test_de_novo_needs_no_seed_file(self) -> None:
        body = toml_of(SampleOptions(generator="denovo"))
        assert body["run_type"] == "sampling"
        assert "smiles_file" not in body["parameters"]
        assert body["parameters"]["model_file"].endswith("reinvent_pubchem.prior")

    @pytest.mark.parametrize("key", ["analogs", "rgroups", "linker"])
    def test_every_other_generator_is_given_its_seeds(self, key: str) -> None:
        body = toml_of(SampleOptions(generator=key))
        assert body["parameters"]["smiles_file"].endswith("seeds.smi")

    def test_the_count_and_uniqueness_reach_the_config(self) -> None:
        body = toml_of(SampleOptions(generator="denovo", per_input=250, unique=False))
        assert body["parameters"]["num_smiles"] == 250
        assert body["parameters"]["unique_molecules"] is False

    def test_a_count_below_one_is_lifted_rather_than_written(self) -> None:
        assert toml_of(SampleOptions(generator="denovo", per_input=0))["parameters"]["num_smiles"]

    @pytest.mark.parametrize("device", ["auto", "cuda", "cpu"])
    def test_the_device_is_never_in_the_config(self, device: str) -> None:
        # It goes on the command line instead: phase 0 only ever saw "cuda:0" accepted here.
        assert "device" not in toml_of(SampleOptions(generator="denovo", device=device))


class TestWhatTheSchemaRefuses:
    """Phase 0 §3a and §4a: keys REINVENT rejects, or overrides with a warning."""

    def test_analogs_never_ask_for_randomized_smiles(self) -> None:
        # The Mol2Mol model was not trained with them: REINVENT warns and turns it off itself.
        body = toml_of(SampleOptions(generator="analogs", randomize=True))
        assert "randomize_smiles" not in body["parameters"]

    @pytest.mark.parametrize("key", ["rgroups", "linker", "denovo"])
    def test_the_models_trained_with_them_do(self, key: str) -> None:
        body = toml_of(SampleOptions(generator=key, randomize=True))
        assert body["parameters"]["randomize_smiles"] is True

    def test_only_analogs_get_a_sampling_strategy(self) -> None:
        assert "sample_strategy" in toml_of(SampleOptions(generator="analogs"))["parameters"]
        assert "sample_strategy" not in toml_of(SampleOptions(generator="rgroups"))["parameters"]

    def test_beamsearch_is_deterministic_so_takes_no_temperature(self) -> None:
        body = toml_of(SampleOptions(generator="analogs", strategy="beamsearch"))
        assert body["parameters"]["sample_strategy"] == "beamsearch"
        assert "temperature" not in body["parameters"]

    def test_multinomial_carries_its_temperature(self) -> None:
        body = toml_of(SampleOptions(generator="analogs", strategy="multinomial", temperature=0.8))
        assert body["parameters"]["temperature"] == pytest.approx(0.8)


class TestPathsInTheConfig:
    def test_a_windows_path_survives_as_a_toml_string(self) -> None:
        paths = config.RunPaths(prior=r"C:\priors\libinvent.prior", output=r"C:\runs\out.csv")
        body = tomllib.loads(render_toml(SampleOptions(generator="denovo"), paths))
        assert body["parameters"]["model_file"] == r"C:\priors\libinvent.prior"

    @windows_only
    def test_a_wsl_run_is_given_mounted_paths(self) -> None:
        paths = run_paths(
            SampleOptions(generator="analogs"), Path(r"C:\runs\now"), Path(r"C:\priors"), True
        )
        assert paths.prior.startswith("/mnt/c/priors/")
        assert paths.output == "/mnt/c/runs/now/sampled.csv"
        assert paths.seeds == "/mnt/c/runs/now/seeds.smi"

    def test_a_native_run_keeps_the_paths_it_was_given(self) -> None:
        assert wsl_file(PurePosixPath("/priors/x.prior"), False) == "/priors/x.prior"

    def test_a_wsl_run_translates_them(self) -> None:
        assert wsl_file(r"C:\priors\x.prior", True) == "/mnt/c/priors/x.prior"

    def test_de_novo_is_given_no_seed_path_at_all(self) -> None:
        paths = run_paths(SampleOptions(generator="denovo"), Path("/r"), Path("/p"), False)
        assert paths.seeds == ""


class TestSeeds:
    def test_de_novo_needs_nothing(self) -> None:
        assert seed_problem(generator_for("denovo"), []) == ""

    def test_the_others_need_structures(self) -> None:
        assert "no structures" in seed_problem(generator_for("analogs"), [])

    def test_analogs_take_any_structure(self) -> None:
        assert seed_problem(generator_for("analogs"), [ANALOG]) == ""

    def test_r_groups_need_an_attachment_point(self) -> None:
        good = "[*:0]Cc2ccc1cncc(C[*:1])c1c2"
        assert seed_problem(generator_for("rgroups"), [good]) == ""
        problem = seed_problem(generator_for("rgroups"), [ANALOG])
        assert "attachment point" in problem

    @pytest.mark.parametrize(
        "scaffold",
        [
            "[*:1]c1ccc(C(=O)N)cc1",  # one point, as the sketcher numbers them
            "[*:0]c1ccc(C(=O)N)cc1",  # one point, as phase 0 numbered them
            "[*]c1ccc(C(=O)N)cc1",  # one point, unnumbered
            "[*:1]c1ccc(C(=O)N[*:2])c([*:3])c1",  # three points
        ],
    )
    def test_one_attachment_point_is_enough_and_three_are_fine(self, scaffold: str) -> None:
        """Measured against REINVENT 4.9.34 (``docs/generate/phase0.md`` §4d): LibInvent grows
        one substituent off a fixed core, and fits three where three are marked. The old
        two-point floor was chemsuite's own."""
        assert seed_problem(generator_for("rgroups"), [scaffold]) == ""

    def test_a_linker_needs_two_warheads(self) -> None:
        assert seed_problem(generator_for("linker"), ["Oc1cncc(*)c1|*c1ccoc1"]) == ""
        assert "two warheads" in seed_problem(generator_for("linker"), ["Oc1cncc(*)c1"])

    def test_the_problem_says_how_many_rows_are_wrong(self) -> None:
        seeds = ["[*:0]Cc1ccccc1[*:1]", ANALOG, ANALOG]
        assert seed_problem(generator_for("rgroups"), seeds).startswith("2 of 3 structures")

    def test_one_bad_structure_reads_as_one(self) -> None:
        assert seed_problem(generator_for("rgroups"), [ANALOG]).startswith("The structure has")

    def test_the_seed_file_is_one_structure_per_line(self) -> None:
        assert render_seeds(["CCO", "c1ccccc1"]) == "CCO\nc1ccccc1\n"
        assert render_seeds([]) == ""


class TestWhichInterpreter:
    def test_nothing_configured_is_reported_rather_than_guessed(self) -> None:
        settings = Settings()
        assert interpreter(settings) is None
        assert "not set up" in ready_problem(settings)

    def test_the_app_s_own_interpreter_is_refused(self) -> None:
        settings = Settings(tool_paths={PYTHON_TOOL: sys.executable})
        assert "its own environment" in ready_problem(settings)

    def test_a_native_interpreter_is_used_as_it_is(self, tmp_path: Path) -> None:
        python = tmp_path / "python"
        python.write_text("", encoding="utf-8")
        found = interpreter(Settings(tool_paths={PYTHON_TOOL: str(python)}))
        assert found is not None
        assert not found.wsl
        assert found.python == str(python)

    def test_an_unconfigured_native_path_is_not_looked_up_on_the_path(self) -> None:
        # The ``python`` on PATH is almost never the REINVENT environment.
        assert native_python(Settings()) == ""

    def test_a_missing_native_file_is_not_an_interpreter(self, tmp_path: Path) -> None:
        settings = Settings(tool_paths={PYTHON_TOOL: str(tmp_path / "gone")})
        assert native_python(settings) == ""

    @windows_only
    def test_the_wsl_interpreter_is_used_when_no_native_one_is_set(self) -> None:
        settings = Settings(tool_paths={WSL_TOOL: "/home/hp/env/bin/python"})
        found = interpreter(settings)
        assert found is not None
        assert found.wsl
        assert found.python == "/home/hp/env/bin/python"
        assert ready_problem(settings) == ""

    @windows_only
    def test_a_wsl_interpreter_picked_through_browse_loses_its_share(self) -> None:
        settings = Settings(tool_paths={WSL_TOOL: r"\\wsl.localhost\Ubuntu\home\hp\py"})
        assert wsl_python(settings) == "/home/hp/py"

    @windows_only
    def test_a_native_interpreter_wins_over_a_wsl_one(self, tmp_path: Path) -> None:
        python = tmp_path / "python.exe"
        python.write_text("", encoding="utf-8")
        settings = Settings(tool_paths={PYTHON_TOOL: str(python), WSL_TOOL: "/home/hp/py"})
        found = interpreter(settings)
        assert found is not None
        assert not found.wsl

    def test_the_launcher_falls_back_to_wsl_exe(self) -> None:
        assert wsl_launcher(Settings()) == "wsl.exe"
        assert wsl_launcher(Settings(tool_paths={WSL_EXE_TOOL: r"C:\wsl.exe"})) == r"C:\wsl.exe"

    def test_a_dialog_s_unsaved_text_wins_while_it_is_open(self, tmp_path: Path) -> None:
        python = tmp_path / "python"
        python.write_text("", encoding="utf-8")
        settings = Settings(tool_paths={PYTHON_TOOL: str(tmp_path / "saved")})
        assert native_python(settings, str(python)) == str(python)


class TestRememberingTheOptions:
    def test_they_survive_a_round_trip(self) -> None:
        options = SampleOptions(
            generator="linker",
            per_input=42,
            unique=False,
            randomize=False,
            strategy="beamsearch",
            temperature=0.5,
            device="cpu",
            drop_input=False,
        )
        assert SampleOptions.from_json(options.to_json()) == options

    def test_nothing_saved_gives_the_defaults(self) -> None:
        assert SampleOptions.from_json(None) == SampleOptions()
        assert SampleOptions.from_json({}) == SampleOptions()

    def test_a_value_that_makes_no_sense_falls_back_to_its_default(self) -> None:
        blank = SampleOptions()
        saved = {
            "generator": "pepinvent",
            "per_input": "many",
            "strategy": "greedy",
            "device": "tpu",
            "temperature": True,
            "unique": "yes",
        }
        options = SampleOptions.from_json(saved)
        assert options.generator == blank.generator
        assert options.per_input == blank.per_input
        assert options.strategy == blank.strategy
        assert options.device == blank.device
        assert options.temperature == blank.temperature
        assert options.unique == blank.unique

    def test_a_whole_number_temperature_is_taken_as_one(self) -> None:
        assert SampleOptions.from_json({"temperature": 1}).temperature == pytest.approx(1.0)


class TestInceptionsMolecules:
    """A structure the prior cannot spell kills the run inside start-up, so it is caught here."""

    def test_an_empty_memory_is_refused(self) -> None:
        assert "no structures" in inception_problem([])

    def test_whole_molecules_are_fine(self) -> None:
        assert inception_problem(["CCO", "c1ccccc1O"]) == ""

    def test_an_attachment_point_is_refused(self) -> None:
        said = inception_problem(["c1ccccc1O", "Oc1cncc([*])c1"])
        assert "markup" in said and "1 of 2" in said

    def test_a_warhead_pair_is_refused(self) -> None:
        """The table a Linker run fills is exactly what a chemist would point inception at."""
        assert "markup" in inception_problem(["Oc1cncc(*)c1|*c1ccoc1"])
