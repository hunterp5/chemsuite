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
from chemsuite.macromolecule.families.model import SEGMENT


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


def test_gpcr_anchors_are_the_receptors_most_conserved_residues() -> None:
    family = data.load("gpcr_a")
    letters = "".join(family.reference[x50 - family.offset]
                      for x50, _, _ in family.generic.values())  # fmt: skip
    assert letters == "NDRWPPP"  # N1.50, D2.50, R3.50, W4.50, P5.50, P6.50, P7.50
    (profile,) = family.profiles
    assert {x50 for x50, _, _ in family.generic.values()} <= set(profile.ref_number.tolist())
    # a long ICL3 costs little to cross, a residue slipped into a helix the full price
    assert profile.insert_extend.min() < 0.1 and profile.insert_extend.max() == family.gap_extend


def test_a_class_b_receptor_would_not_pass_as_class_a() -> None:
    # GLP1R scores 4e-6 and VIPR2 8e-7 against the class A profile (f4-review)
    assert data.load("gpcr_a").threshold < 1e-8 < data.load("kinase").threshold


def test_the_other_gpcr_classes_are_counted_from_their_own_x50s() -> None:
    letters = {}
    for key in ("gpcr_b1", "gpcr_b2", "gpcr_c", "gpcr_f"):
        family = data.load(key)
        assert "class" in family.numbering  # 3.50 is another residue in each class
        letters[key] = "".join(family.reference[x50 - family.offset]
                               for x50, _, _ in family.generic.values())  # fmt: skip
    assert letters == {
        "gpcr_b1": "SHEWNGGV",
        "gpcr_b2": "SHEYNGG",
        "gpcr_c": "GYKLLWP",
        "gpcr_f": "TCWWPCIT",
    }


@pytest.mark.parametrize("key", list(data.SHA256))
def test_every_region_number_is_on_the_profile(key) -> None:
    """All but one or two residues of a stretch: a landmark off it could never be found."""
    family = data.load(key)
    placed = set().union(*(p.ref_number.tolist() for p in family.profiles))
    for region in family.regions:
        if region.segment or region.between:
            continue
        lost = [n for n in region.numbers if n not in placed]
        assert not lost if region.kind != SEGMENT else len(lost) <= len(region.numbers) // 3, (
            region.key, lost)  # fmt: skip


def test_the_notice_credits_alphafold_for_each_profile_made_from_its_models() -> None:
    notice = (data.DATA / "NOTICE.txt").read_text(encoding="utf-8")
    credit = notice[: notice.index("AlphaFold DB models")].rsplit("\n\n", 1)[-1]
    assert all(f"{key}.json" in credit for key in ("nr_lbd", "trypsin", "vft", "ras"))


def test_the_notice_credits_gpcrdb() -> None:
    notice = (data.DATA / "NOTICE.txt").read_text(encoding="utf-8")
    assert "GPCRdb" in notice
    for reference in (
        "P07550",
        "P43220",
        "Q9HAR2",
        "P41594",
        "Q99835",
        "P03372",
        "P00766",
        "P00784",
        "P00791",
    ):
        assert reference in notice
    assert "AlphaFold" in notice  # the LBD's and trypsin's alignments are from its models
    assert "Creative Commons Attribution 4.0 International licence" in notice


@pytest.mark.parametrize("key", list(data.SHA256))
def test_no_region_lies_wholly_under_smaller_ones(key) -> None:
    """Its color would never be seen."""
    regions = [r for r in data.load(key).regions if not r.segment and not r.between]
    for region in regions:
        mine = set(region.numbers)
        above = [set(r.numbers) for r in regions if len(r.numbers) < len(mine)]
        assert mine - set().union(*above), region.key
