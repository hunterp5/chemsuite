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
"""The prior files: what is pinned, and what counts as present."""

from __future__ import annotations

from pathlib import Path

import pytest

from chemsuite.apps.table.generate import priors
from chemsuite.apps.table.generate.config import PRIORS_TOOL, generator_for
from chemsuite.apps.table.generate.priors import (
    APPROX_BYTES,
    NEEDED,
    PRIORS,
    RECORD,
    PriorFile,
    missing,
    prior_for,
    priors_folder,
)
from chemsuite.core.settings import Settings


class TestThePins:
    """Phase 0 §2a fetched all seven and verified them; these are those numbers."""

    def test_the_record_is_the_v2_one(self) -> None:
        assert RECORD == 20701824

    def test_all_seven_files_are_pinned(self) -> None:
        assert len(PRIORS) == 7
        assert len({item.name for item in PRIORS}) == 7

    @pytest.mark.parametrize("item", PRIORS, ids=lambda item: item.name)
    def test_every_pin_is_a_size_and_two_digests(self, item) -> None:
        assert item.size > 20_000_000  # the smallest is reinvent_pubchem at 23.5 MB
        assert len(item.md5) == 32
        assert len(item.sha256) == 64
        assert item.md5 == item.md5.lower().strip()
        assert item.sha256 == item.sha256.lower().strip()
        assert int(item.md5, 16) >= 0  # hexadecimal, not a stray character
        assert int(item.sha256, 16) >= 0

    def test_the_four_used_ones_are_what_we_fetch(self) -> None:
        assert {item.name for item in NEEDED} == {
            "libinvent.prior",
            "linkinvent.prior",
            "pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior",
            "reinvent_pubchem.prior",
        }

    def test_the_three_recorded_but_unused_ones_are_marked(self) -> None:
        unused = {item.name for item in PRIORS if not item.used}
        assert unused == {
            "pepinvent.prior",
            "libinvent_transformer_pubchem.prior",
            "linkinvent_transformer_pubchem.prior",
        }

    def test_the_download_is_about_three_hundred_megabytes(self) -> None:
        assert 290_000_000 < APPROX_BYTES < 300_000_000

    def test_each_url_is_https_on_zenodo(self) -> None:
        for item in PRIORS:
            assert item.url.startswith(f"https://zenodo.org/records/{RECORD}/files/")
            assert item.name in item.url


#: stand-ins, so a test writes a few bytes instead of the real 294 MB
SMALL = (
    PriorFile("one.prior", 4, "0" * 32, "0" * 64),
    PriorFile("two.prior", 6, "1" * 32, "1" * 64),
)


@pytest.fixture
def small(monkeypatch: pytest.MonkeyPatch) -> tuple[PriorFile, ...]:
    monkeypatch.setattr(priors, "NEEDED", SMALL)
    return SMALL


class TestWhatIsMissing:
    def test_an_empty_folder_is_missing_everything_needed(self, tmp_path: Path) -> None:
        assert [item.name for item in missing(tmp_path)] == [item.name for item in NEEDED]

    def test_a_folder_with_every_needed_file_is_complete(self, tmp_path: Path, small) -> None:
        for item in small:
            (tmp_path / item.name).write_bytes(b"\0" * item.size)
        assert missing(tmp_path) == []

    def test_a_file_of_the_wrong_size_is_missing(self, tmp_path: Path, small) -> None:
        for item in small:
            (tmp_path / item.name).write_bytes(b"\0" * item.size)
        (tmp_path / small[0].name).write_bytes(b"\0" * (small[0].size - 1))
        assert [item.name for item in missing(tmp_path)] == [small[0].name]

    def test_a_folder_in_place_of_the_file_is_missing(self, tmp_path: Path, small) -> None:
        (tmp_path / small[0].name).mkdir()
        assert small[0].name in {item.name for item in missing(tmp_path)}

    def test_an_unused_prior_is_never_asked_for(self, tmp_path: Path) -> None:
        absent = {item.name for item in missing(tmp_path)}
        assert "pepinvent.prior" not in absent


class TestWhereAPriorIs:
    def test_a_generator_points_at_its_file(self, tmp_path: Path) -> None:
        assert prior_for(generator_for("rgroups"), tmp_path) == tmp_path / "libinvent.prior"

    def test_analogs_use_the_pubchem_model_the_public_record_holds(self, tmp_path: Path) -> None:
        # The five mol2mol_*_similarity priors REINVENT's examples name are not published.
        found = prior_for(generator_for("analogs"), tmp_path)
        assert found.name.startswith("pubchem_ecfp4")


class TestThePriorsFolder:
    def test_it_falls_back_to_the_app_s_own_cache(self, tmp_path: Path) -> None:
        assert priors_folder(Settings(), tmp_path) == tmp_path

    def test_a_configured_folder_wins(self, tmp_path: Path) -> None:
        settings = Settings(tool_paths={PRIORS_TOOL: str(tmp_path / "mine")})
        assert priors_folder(settings, tmp_path) == tmp_path / "mine"

    def test_a_dialog_s_unsaved_text_wins_while_it_is_open(self, tmp_path: Path) -> None:
        settings = Settings(tool_paths={PRIORS_TOOL: str(tmp_path / "saved")})
        assert priors_folder(settings, tmp_path, str(tmp_path / "typed")) == tmp_path / "typed"
