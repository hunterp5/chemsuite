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
"""Reading a run's CSV, whose header REINVENT does not document."""

from __future__ import annotations

from pathlib import Path

import pytest

from chemsuite.apps.table.generate.config import generator_for
from chemsuite.apps.table.generate.result import read_csv

DENOVO = generator_for("denovo")
ANALOGS = generator_for("analogs")


def written(folder: Path, text: str) -> Path:
    path = folder / "sampled.csv"
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


class TestNothingToRead:
    def test_a_run_that_wrote_no_file_gives_no_rows(self, tmp_path: Path) -> None:
        made = read_csv(tmp_path / "never-written.csv", DENOVO)
        assert made.count == 0
        assert made.columns == {}

    def test_an_empty_file_gives_no_rows(self, tmp_path: Path) -> None:
        assert read_csv(written(tmp_path, ""), DENOVO).count == 0

    def test_a_header_with_no_rows_under_it_gives_no_rows(self, tmp_path: Path) -> None:
        made = read_csv(written(tmp_path, "SMILES,SMILES_state,NLL\n"), DENOVO)
        assert made.count == 0
        assert made.columns == {"Structure": [], "NLL": []}

    def test_a_file_of_blank_lines_gives_no_rows(self, tmp_path: Path) -> None:
        assert read_csv(written(tmp_path, "\n\n\n"), DENOVO).count == 0


class TestTheHeaderIsRead:
    def test_reinvents_names_become_the_tables(self, tmp_path: Path) -> None:
        body = "SMILES,SMILES_state,Input_SMILES,Tanimoto,NLL\nCCO,1,CCC,0.5,1.2\n"
        made = read_csv(written(tmp_path, body), ANALOGS)
        assert list(made.columns) == ["Structure", "Input Structure", "Tanimoto", "NLL"]

    def test_the_validity_flag_is_used_and_not_shown(self, tmp_path: Path) -> None:
        made = read_csv(written(tmp_path, "SMILES,SMILES_state\nCCO,1\n"), DENOVO)
        assert "SMILES_state" not in made.columns

    def test_a_column_we_do_not_know_is_kept_under_its_own_name(self, tmp_path: Path) -> None:
        # Pepinvent writes a variable number of Filler_N columns; nothing is silently dropped.
        body = "SMILES,SMILES_state,Filler_1,Filler_2\nCCO,1,a,b\n"
        made = read_csv(written(tmp_path, body), DENOVO)
        assert made.columns["Filler_1"] == ["a"]
        assert made.columns["Filler_2"] == ["b"]

    def test_the_structure_columns_are_named_for_the_table(self, tmp_path: Path) -> None:
        body = "SMILES,SMILES_state,Input_SMILES\nCCO,1,CCC\n"
        made = read_csv(written(tmp_path, body), ANALOGS)
        assert made.structures == ("Structure", "Input Structure")

    def test_a_run_without_an_input_column_has_one_structure_column(self, tmp_path: Path) -> None:
        made = read_csv(written(tmp_path, "SMILES,SMILES_state\nCCO,1\n"), DENOVO)
        assert made.structures == ("Structure",)

    def test_a_missing_cell_reads_as_empty_rather_than_none(self, tmp_path: Path) -> None:
        made = read_csv(written(tmp_path, "SMILES,SMILES_state,NLL\nCCO,1\n"), DENOVO)
        assert made.columns["NLL"] == [""]


class TestWhatIsDropped:
    def test_a_molecule_reinvent_could_not_parse_goes(self, tmp_path: Path) -> None:
        body = "SMILES,SMILES_state\nCCO,1\nc1ccccc1BROKEN,0\nCCC,1\n"
        made = read_csv(written(tmp_path, body), DENOVO)
        assert made.columns["Structure"] == ["CCO", "CCC"]
        assert made.invalid == 1

    def test_a_molecule_identical_to_its_seed_goes(self, tmp_path: Path) -> None:
        body = "SMILES,SMILES_state,Input_SMILES\nCCO,1,CCO\nCCC,1,CCO\n"
        made = read_csv(written(tmp_path, body), ANALOGS)
        assert made.columns["Structure"] == ["CCC"]
        assert made.same_as_input == 1

    def test_it_is_kept_when_the_chemist_asks(self, tmp_path: Path) -> None:
        body = "SMILES,SMILES_state,Input_SMILES\nCCO,1,CCO\nCCC,1,CCO\n"
        made = read_csv(written(tmp_path, body), ANALOGS, drop_input=False)
        assert made.columns["Structure"] == ["CCO", "CCC"]
        assert made.same_as_input == 0

    def test_whitespace_does_not_hide_an_identical_molecule(self, tmp_path: Path) -> None:
        body = "SMILES,SMILES_state,Input_SMILES\n CCO ,1,CCO\n"
        made = read_csv(written(tmp_path, body), ANALOGS)
        assert made.same_as_input == 1

    def test_a_row_with_no_seed_is_never_called_identical(self, tmp_path: Path) -> None:
        body = "SMILES,SMILES_state,Input_SMILES\nCCO,1,\n"
        made = read_csv(written(tmp_path, body), ANALOGS)
        assert made.count == 1
        assert made.same_as_input == 0

    def test_a_generator_writing_no_validity_flag_is_taken_at_its_word(
        self, tmp_path: Path
    ) -> None:
        made = read_csv(written(tmp_path, "SMILES,NLL\nCCO,1.2\n,3.4\n"), DENOVO)
        assert made.columns["Structure"] == ["CCO"]  # the blank one is still not a molecule

    @pytest.mark.parametrize("flag", ["0", "", "2", "yes"])
    def test_only_a_state_of_one_counts_as_parsed(self, tmp_path: Path, flag: str) -> None:
        made = read_csv(written(tmp_path, f"SMILES,SMILES_state\nCCO,{flag}\n"), DENOVO)
        assert made.count == 0
        assert made.invalid == 1
