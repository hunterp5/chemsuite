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
"""The shipped family data: pinned, credited, and numbered as it claims."""

from __future__ import annotations

import hashlib

import numpy as np
import pytest

from chemsuite.macromolecule.families import data


@pytest.mark.parametrize("key", list(data.SHA256))
def test_each_file_is_the_one_pinned(key) -> None:
    digest = hashlib.sha256((data.DATA / f"{key}.json").read_bytes()).hexdigest()
    assert digest == data.SHA256[key]


def test_the_notice_credits_pfam_and_reproduces_uniprots_statement() -> None:
    notice = (data.DATA / "NOTICE.txt").read_text(encoding="utf-8")
    assert "(CC0 1.0)" in notice
    assert "PF00069.32" in notice and "PF07714.24" in notice
    assert "provided that this copyright\n    statement is reproduced with each copy" in notice
    assert "P05132" in notice


def test_pka_numbering_is_the_literature_numbering() -> None:
    # UniProt counts PKA's initial Met, so the 0-based index is the literature number
    reference = data.load("kinase").reference
    assert reference[72] == "K" and reference[91] == "E" and reference[120] == "M"
    assert reference[121:124] == "EYV"
    assert reference[164:167] == "YRD"
    assert reference[184:187] == "DFG"
    assert reference[206:209] == "APE"


def test_every_profile_places_the_anchors_on_their_own_letters() -> None:
    family = data.load("kinase")
    letters = data.matrices.matrix().letters
    for profile in family.profiles:
        for number, letter in ((72, "K"), (91, "E"), (166, "D"), (184, "D"), (186, "G")):
            (column,) = np.flatnonzero(profile.ref_number == number)
            best = letters[int(np.argmax(profile.scores[column, :20]))]
            assert best == letter, (profile.name, number)


def test_region_numbers_are_on_every_profile_but_pka_inserts() -> None:
    family = data.load("kinase")
    for profile in family.profiles:
        placed = set(profile.ref_number.tolist())
        for region in family.regions:
            lost = [n for n in region.numbers if n not in placed]
            assert len(lost) <= 1, (profile.name, region.key, lost)


def test_an_evalue_grows_with_the_chain() -> None:
    profile = data.load("kinase").profiles[0]
    assert profile.evalue(60.0, 4000) > profile.evalue(60.0, 400)
    assert profile.evalue(80.0, 400) < profile.evalue(60.0, 400)


def test_a_file_of_another_format_is_refused(tmp_path, monkeypatch) -> None:
    text = (data.DATA / "kinase.json").read_text(encoding="utf-8")
    (tmp_path / "kinase.json").write_text(
        text.replace('"format":1', '"format":99', 1), encoding="utf-8"
    )
    monkeypatch.setattr(data, "DATA", tmp_path)
    data.load.cache_clear()
    try:
        with pytest.raises(ValueError, match="format 99"):
            data.load("kinase")
    finally:
        data.load.cache_clear()
