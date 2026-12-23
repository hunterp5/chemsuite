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
"""MOE ``.ph4`` and LigandScout ``.pml``: what survives a round trip, and what cannot.

The formats are clean-room from the facts in ``docs/pharmacophore/h4-formats.md``; no vendor has
read one of our files, so our own reader is the acceptance test. Every fixture here is
chemsuite's own text — no third-party file is committed.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from chemsuite.apps.viewer.pharmacophore import receptor
from chemsuite.chem.pharmacophore import formats
from chemsuite.chem.pharmacophore.formats import ph4, pml
from chemsuite.chem.pharmacophore.model import (
    ACCEPTOR,
    ANY_DIRECTION,
    DONOR,
    FROM_FILE,
    HALOGEN,
    HYDROPHOBE,
    METAL,
    NEGATIVE,
    POSITIVE,
    RING,
    TYPES,
    Exclusion,
    Feature,
    Hypothesis,
)

FORMATS = ("ph4", "pml")


def every_type() -> Hypothesis:
    """One feature of each of the eight types, four of them directed, with an exclusion
    sphere."""
    return Hypothesis(
        name="5GNK 80U",
        features=(
            Feature.make(ACCEPTOR, (1.0, 2.0, 3.0), (0.0, 0.0, 1.0)),
            Feature.make(DONOR, (4.5, 2.25, -1.0), (1.0, 0.0, 0.0), optional=True),
            Feature.make(HYDROPHOBE, (0.0, 3.0, 0.0), weight=2.5),
            Feature.make(NEGATIVE, (2.0, 2.0, 2.0)),
            Feature.make(POSITIVE, (-3.0, 1.0, 0.5)),
            Feature.make(RING, (1.0, 1.0, 1.0), (0.0, 1.0, 0.0)),
            Feature.make(METAL, (5.0, 5.0, 5.0)),
            Feature.make(HALOGEN, (6.0, 1.0, 2.0), (0.0, 0.0, -1.0)),
        ),
        exclusions=(Exclusion.make((9.0, 9.0, 9.0), 1.3),),
        required=4,
    )


def _of(hypothesis: Hypothesis, kind: str) -> Feature | None:
    for feature in hypothesis.features:
        if feature.kind == kind:
            return feature
    return None


@pytest.mark.parametrize("fmt", FORMATS)
def test_a_round_trip_keeps_every_center_tolerance_and_direction(fmt):
    text, _ = formats.write_text(every_type(), fmt)
    back = formats.read_text(text, fmt)
    dropped = {"ph4": HALOGEN, "pml": METAL}[fmt]
    for feature in every_type().features:
        found = _of(back, feature.kind)
        if feature.kind == dropped:
            assert found is None, f"{fmt} cannot hold {feature.kind} and should have dropped it"
            continue
        assert found is not None, f"{fmt} lost the {feature.kind} feature"
        assert found.point == pytest.approx(feature.point, abs=1e-5)
        assert found.tolerance == pytest.approx(feature.tolerance, abs=1e-5)
        assert found.directed is feature.directed
        if feature.directed:
            assert found.vector == pytest.approx(feature.vector, abs=1e-5)


@pytest.mark.parametrize("fmt", FORMATS)
def test_a_round_trip_keeps_the_exclusion_spheres(fmt):
    text, _ = formats.write_text(every_type(), fmt)
    back = formats.read_text(text, fmt)
    assert len(back.exclusions) == 1
    assert back.exclusions[0].point == pytest.approx((9.0, 9.0, 9.0), abs=1e-5)
    assert back.exclusions[0].radius == pytest.approx(1.3, abs=1e-5)


def test_a_ph4_leaves_out_the_halogen_bond_and_says_so():
    text, notes = formats.write_text(every_type(), "ph4")
    assert "XB" not in text
    assert len(notes) == 1
    assert "halogen" in notes[0]


def test_a_pml_leaves_out_the_metal_and_says_so():
    text, notes = formats.write_text(every_type(), "pml")
    assert "ML" not in text
    assert len(notes) == 1
    assert "metal" in notes[0]


def test_a_hypothesis_of_one_type_each_writes_no_note_about_what_it_has():
    only = Hypothesis(features=(Feature.make(HYDROPHOBE, (0.0, 0.0, 0.0)),))
    for fmt in FORMATS:
        _, notes = formats.write_text(only, fmt)
        assert notes == ()


@pytest.mark.parametrize("fmt", FORMATS)
def test_a_switched_off_direction_is_written_as_no_direction(fmt):
    """``ANY_DIRECTION`` means the matcher asks nothing of the vector, so a cone would be a
    lie — the one trap H3 wrote down for H4 (``Feature.directed``, not ``direction is not
    None``)."""
    off = Feature.make(ACCEPTOR, (1.0, 0.0, 0.0), (0.0, 0.0, 1.0))
    off = replace(off, angle=off.angle + ANY_DIRECTION)
    text, _ = formats.write_text(Hypothesis(features=(off,)), fmt)
    assert "PiN" not in text and "Acc2" not in text
    assert "vector" not in text
    back = formats.read_text(text, fmt)
    assert back.features[0].direction is None


def test_a_ph4_carries_the_partial_match_count_as_matchsize():
    text, _ = formats.write_text(every_type(), "ph4")
    assert "matchsize i 4" in text
    assert formats.read_text(text, "ph4").required == 4
    everything, _ = formats.write_text(Hypothesis(required=None), "ph4")
    assert "matchsize i 0" in everything
    assert formats.read_text(everything, "ph4").required is None


def test_a_pml_carries_optional_and_weight_which_a_ph4_cannot():
    text, _ = formats.write_text(every_type(), "pml")
    back = formats.read_text(text, "pml")
    assert _of(back, DONOR).optional is True
    assert _of(back, HYDROPHOBE).weight == pytest.approx(2.5)
    plain = formats.read_text(formats.write_text(every_type(), "ph4")[0], "ph4")
    assert _of(plain, DONOR).optional is False
    assert _of(plain, HYDROPHOBE).weight == pytest.approx(1.0)


@pytest.mark.parametrize("fmt", FORMATS)
def test_a_disabled_feature_is_written_by_neither_format(fmt):
    """What ``Feature.disabled`` means: ignored by the matcher and by every export."""
    one = Feature.make(HYDROPHOBE, (0.0, 0.0, 0.0))
    kept = Hypothesis(features=(one, Feature.make(ACCEPTOR, (3.0, 0.0, 0.0), disabled=True)))
    back = formats.read_text(formats.write_text(kept, fmt)[0], fmt)
    assert [f.kind for f in back.features] == [HYDROPHOBE]


def test_a_directed_ring_writes_its_normal_as_a_projected_point():
    """An ``Aro`` with no ``PiN`` after it turns into a hydrophobe in Phase, so the normal must
    be written (h4-formats.md §1)."""
    ring = Hypothesis(features=(Feature.make(RING, (1.0, 1.0, 1.0), (0.0, 1.0, 0.0)),))
    text, _ = formats.write_text(ring, "ph4")
    expressions = [line.split()[0] for line in text.splitlines() if line[:1].isalpha()][1:]
    assert expressions == ["Aro", "PiN"]


def test_a_projected_point_follows_its_own_feature():
    text, _ = formats.write_text(every_type(), "ph4")
    expressions = [line.split()[0] for line in text.splitlines() if line[:1].isalpha()][1:]
    for parent, projected in (("Acc", "Acc2"), ("Don", "Don2"), ("Aro", "PiN")):
        assert expressions.index(projected) == expressions.index(parent) + 1


def test_a_ph4_record_wrapped_across_lines_is_read_whole():
    """Real MOE output hard-wraps mid-record, so a reader tokenizes a section, not a line."""
    text = (
        "#moe:ph4que 2014.09\n"
        "#pharmacophore 7 tag t value *\n"
        "scheme t Unified matchsize i 0 title t gmp comment s $\n"
        "#feature 2 expr tt color ix x r y r z r r r ebits ix gbits ix\n"
        "Don f20df2 1.71 1.43075 -1.4255 0.51 0 300 Hyd 66106 2.7895 2.4035\n"
        "-1.40875 0.55 0 300\n"
        "#endpharmacophore\n"
    )
    found = formats.read_text(text, "ph4")
    assert [f.kind for f in found.features] == [DONOR, HYDROPHOBE]
    assert found.features[1].point == pytest.approx((2.7895, 2.4035, -1.40875))
    assert found.features[1].tolerance == pytest.approx(0.55)


def test_a_joined_ph4_expression_becomes_one_feature_of_each_type():
    """MOE writes ``Acc|Aro``; we never do, because Phase keeps only the first type of one."""
    text = (
        "#moe:ph4que 2004.02\n"
        "#feature 1 expr tt color ix x r y r z r r r ebits ix gbits ix\n"
        "Acc|Aro df2f2 1 2 3 0.6 1 300\n"
        "#endpharmacophore\n"
    )
    found = formats.read_text(text, "ph4")
    assert [f.kind for f in found.features] == [ACCEPTOR, RING]
    assert all(f.point == pytest.approx((1.0, 2.0, 3.0)) for f in found.features)


def test_a_ph4_without_its_first_line_or_its_features_is_refused():
    with pytest.raises(ValueError, match="#moe:ph4que"):
        formats.read_text("#feature 0\n", "ph4")
    with pytest.raises(ValueError, match="#feature"):
        formats.read_text("#moe:ph4que 2014.09\n#endpharmacophore\n", "ph4")


def test_a_ph4_whose_records_do_not_fill_its_columns_is_refused():
    text = "#moe:ph4que 2014.09\n#feature 1 expr tt x r y r z r r r\nAcc 1 2 3\n#endpharmacophore\n"
    with pytest.raises(ValueError, match="records"):
        formats.read_text(text, "ph4")


def test_a_pml_under_the_bare_root_of_the_python_tools_is_read():
    """We write LigandScout's own nesting; pmapper, PyRod and OpenPharmacophore write this."""
    text = (
        "<pharmacophore name='from pmapper' pharmacophoreType='LIGAND_SCOUT'>"
        "<point name='H' optional='false' disabled='false' weight='1.0'>"
        "<position x3='1.0' y3='2.0' z3='3.0' tolerance='1.4'/></point>"
        "<volume name='exclusion' optional='false' disabled='false' weight='1.0'>"
        "<position x3='4.0' y3='0.0' z3='0.0' tolerance='1.0'/></volume>"
        "</pharmacophore>"
    )
    found = formats.read_text(text, "pml")
    assert found.name == "from pmapper"
    assert [f.kind for f in found.features] == [HYDROPHOBE]
    assert len(found.exclusions) == 1  # pmapper spells the type as a name


def test_a_pml_we_write_nests_the_pharmacophore_as_ligandscout_does():
    text, _ = formats.write_text(every_type(), "pml")
    for tag in ("ElementContainer", "ContainerPharmacophores", "alignmentElement"):
        assert f"<{tag}" in text
    assert 'pharmacophoreType="LIGAND_SCOUT"' in text


def test_a_pml_acceptor_sits_at_the_target_and_a_donor_at_the_origin():
    """``pointsToLigand`` says which end the feature itself is at (h4-formats.md §2)."""
    text, _ = formats.write_text(every_type(), "pml")
    acceptor, donor = text.split("<vector")[1], text.split("<vector")[2]
    assert 'pointsToLigand="true"' in acceptor
    assert acceptor.index("<target") < acceptor.index("<origin")
    assert 'pointsToLigand="false"' in donor
    assert donor.index("<origin") < donor.index("<target")


def test_a_pml_that_is_not_xml_or_not_a_pharmacophore_is_refused():
    with pytest.raises(ValueError, match="cannot be read"):
        formats.read_text("<pharmacophore", "pml")
    with pytest.raises(ValueError, match="no pharmacophore element"):
        formats.read_text("<something/>", "pml")


def test_a_feature_name_no_vendor_writes_is_skipped():
    text = (
        "<pharmacophore name='x'><point name='WHAT'>"
        "<position x3='1' y3='1' z3='1' tolerance='1'/></point>"
        "<point name='PI'><position x3='2' y3='2' z3='2' tolerance='1'/></point>"
        "</pharmacophore>"
    )
    assert [f.kind for f in formats.read_text(text, "pml").features] == [POSITIVE]


def test_a_halogen_bond_acceptor_is_read_as_an_acceptor():
    text = (
        "<pharmacophore name='x'><point name='XBA'>"
        "<position x3='1' y3='1' z3='1' tolerance='1'/></point></pharmacophore>"
    )
    assert [f.kind for f in formats.read_text(text, "pml").features] == [ACCEPTOR]


def test_the_format_is_taken_from_the_suffix():
    assert formats.format_of("a.ph4") == "ph4"
    assert formats.format_of("A.PML") == "pml"
    with pytest.raises(ValueError, match=r"\.ph4 or \.pml"):
        formats.format_of("a.phypo")


@pytest.mark.parametrize("suffix", (".ph4", ".pml"))
def test_a_file_is_written_whole_with_lf_line_endings(tmp_path, suffix):
    """Text files are LF on both systems, and the viewer's own writer is not (it has no
    ``newline=``), so these go through ``atomic_write``."""
    path = tmp_path / f"80u{suffix}"
    formats.write(path, every_type())
    raw = path.read_bytes()
    assert b"\r\n" not in raw
    assert not list(tmp_path.glob(".*.tmp"))
    assert formats.read(path).features


@pytest.mark.parametrize("suffix", (".ph4", ".pml"))
def test_a_read_hypothesis_says_it_came_from_the_file(tmp_path, suffix):
    path = tmp_path / f"kept{suffix}"
    formats.write(path, every_type())
    found = formats.read(path)
    assert found.made == FROM_FILE
    assert found.source == path.name
    assert found.name  # the file names it; the file's stem where it does not


def test_a_file_with_no_name_in_it_is_named_after_the_file(tmp_path):
    path = tmp_path / "unnamed.pml"
    formats.write(path, Hypothesis(name="", features=(Feature.make(HYDROPHOBE, (0, 0, 0)),)))
    assert formats.read(path).name in ("unnamed", "Pharmacophore")


@pytest.mark.parametrize("fmt", FORMATS)
def test_a_receptor_hypothesis_of_a_real_complex_survives(egfr, fmt):
    """The acceptance test that matters: what ``Ligand ▸ Pharmacophores`` builds from 5GNK's
    pocket, written and read back."""
    built = receptor.from_complex(egfr, _ligand(egfr), name="5GNK 80U")
    assert built.features
    text, _ = formats.write_text(built, fmt)
    back = formats.read_text(text, fmt)
    kept = [f for f in built.enabled if f.kind not in _cannot(fmt)]
    assert len(back.features) == len(kept)
    assert back.points() == pytest.approx(np.array([f.center for f in kept]), abs=1e-5)
    assert len(back.exclusions) == len(built.exclusions)


def _cannot(fmt: str) -> tuple[str, ...]:
    return {"ph4": ph4.DROPPED, "pml": pml.DROPPED}[fmt]


def _ligand(structure) -> int:
    from chemsuite.apps.viewer.ligands import molecules

    residues = molecules.ligand_residues(structure)
    assert len(residues)
    return int(residues[0])


def test_every_type_this_project_has_is_written_by_one_format_or_the_other():
    """A new feature type must be given a name in both mappings, or said to be droppable."""
    for kind in TYPES:
        assert kind in ph4.EXPR or kind in ph4.DROPPED
        assert kind in pml.NAMES or kind in pml.DROPPED


def _projected_donor() -> Feature:
    return Feature.make(DONOR, (1.0, 2.0, 3.0), (0.0, 0.0, 1.0)).projecting(True)


def test_a_ph4_writes_a_projected_feature_alone_and_first():
    """Phase takes a projection as the direction of a D, A or R record right before it, so a
    projected feature of its own opens the list and reads back as one."""
    plain = Feature.make(DONOR, (5.0, 5.0, 5.0), (0.0, 1.0, 0.0))
    hypothesis = Hypothesis(features=(plain, _projected_donor()))
    text, notes = formats.write_text(hypothesis, "ph4")
    expressions = [line.split()[0] for line in text.splitlines() if line[:1].isalpha()][1:]
    assert expressions == ["Don2", "Don", "Don2"]
    assert not notes
    back = formats.read_text(text, "ph4")
    assert [(f.kind, f.projected) for f in back.features] == [(DONOR, True), (DONOR, False)]
    assert back.features[0].point == pytest.approx(_projected_donor().point)
    assert back.features[1].direction == pytest.approx((0.0, 1.0, 0.0))


def test_a_pml_writes_a_projected_feature_as_the_vector_it_was_projected_from():
    text, notes = formats.write_text(Hypothesis(features=(_projected_donor(),)), "pml")
    assert not notes
    (back,) = formats.read_text(text, "pml").features
    assert back.kind == DONOR and not back.projected
    assert back.point == pytest.approx((1.0, 2.0, 3.0))
    assert back.direction == pytest.approx((0.0, 0.0, 1.0))
