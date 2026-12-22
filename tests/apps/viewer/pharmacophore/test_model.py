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
"""What a pharmacophore is, and that it survives being written down and read back."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from chemsuite.apps.viewer.pharmacophore import model as m


def test_make_takes_the_types_defaults() -> None:
    acceptor = m.Feature.make(m.ACCEPTOR, (1.0, 2.0, 3.0), (0.0, 0.0, 2.0))
    assert acceptor.tolerance == m.TOLERANCE[m.ACCEPTOR]
    assert acceptor.angle == m.ANGLE[m.ACCEPTOR]
    assert acceptor.direction == (0.0, 0.0, 1.0)  # normalized
    ring = m.Feature.make(m.RING, (0.0, 0.0, 0.0), (1.0, 1.0, 0.0))
    assert ring.tolerance == m.TOLERANCE[m.RING] != m.TOLERANCE[m.ACCEPTOR]


def test_a_type_that_carries_no_direction_drops_one() -> None:
    assert m.Feature.make(m.HYDROPHOBE, (0, 0, 0), (0, 0, 1)).direction is None
    assert m.Feature.make(m.METAL, (0, 0, 0), (0, 0, 1)).direction is None
    assert m.Feature.make(m.HALOGEN, (0, 0, 0), (0, 0, 1)).direction == (0.0, 0.0, 1.0)


def test_a_feature_that_cannot_be() -> None:
    with pytest.raises(ValueError, match="unknown feature type"):
        m.Feature(kind="Q", center=(0.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="must be positive"):
        m.Feature(kind=m.DONOR, center=(0.0, 0.0, 0.0), tolerance=0.0)
    with pytest.raises(ValueError, match="three numbers"):
        m.Feature.make(m.DONOR, (0.0, 1.0))
    with pytest.raises(ValueError, match="no length"):
        m.Feature.make(m.DONOR, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="must be positive"):
        m.Exclusion(center=(0.0, 0.0, 0.0), radius=-1.0)


def test_moved_carries_the_center_and_turns_the_direction() -> None:
    transform = np.eye(4)
    transform[:3, :3] = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]  # 90° about z
    transform[:3, 3] = [5.0, 0.0, 0.0]
    moved = m.Feature.make(m.DONOR, (1.0, 0.0, 0.0), (1.0, 0.0, 0.0)).moved(transform)
    assert moved.center == pytest.approx((5.0, 1.0, 0.0))
    assert moved.direction == pytest.approx((0.0, 1.0, 0.0))
    assert m.Exclusion.make((1.0, 0.0, 0.0)).moved(transform).center == pytest.approx(
        (5.0, 1.0, 0.0)
    )


def _hypothesis() -> m.Hypothesis:
    return m.Hypothesis(
        name="80U in 5GNK",
        features=(
            m.Feature.make(m.DONOR, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), origin="a hydrogen bond"),
            m.Feature.make(m.HYDROPHOBE, (4.0, 0.0, 0.0), optional=True),
            m.Feature.make(m.RING, (0.0, 4.0, 0.0), (0.0, 0.0, 1.0), weight=2.0, disabled=True),
        ),
        exclusions=(m.Exclusion.make((9.0, 9.0, 9.0), 1.4),),
        made=m.FROM_RECEPTOR,
        source="80U A801",
    )


def test_json_is_a_round_trip() -> None:
    before = _hypothesis()
    after = m.Hypothesis.from_json(before.to_json())
    assert after == before
    # nothing in it an older chemsuite would misread, so it is written as one can read it
    assert before.to_json()["version"] == 1


def test_a_projected_feature_is_a_round_trip_and_marks_the_version() -> None:
    donor = m.Feature.make(m.DONOR, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)).projecting(True)
    hypothesis = replace(_hypothesis(), features=(donor,))
    data = hypothesis.to_json()
    assert data["version"] == m.VERSION == 2
    assert data["features"][0]["projected"] is True
    assert m.Hypothesis.from_json(data) == hypothesis


def test_projecting_moves_out_along_the_direction_and_back() -> None:
    donor = m.Feature.make(m.DONOR, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
    out = donor.projecting(True)
    assert out.projected and out.center == pytest.approx((1.0, m.REACH[m.DONOR], 0.0))
    assert out.tolerance == pytest.approx(donor.tolerance * m.PROJECTED_SCALE)
    assert out.direction == donor.direction
    assert not out.directed  # where it came from, not something a match must follow
    assert out.short == "Don2" and out.name == "Projected Donor"
    back = out.projecting(False)
    assert back.center == pytest.approx(donor.center)
    assert back.tolerance == pytest.approx(donor.tolerance)
    assert not back.projected and back.directed
    # nothing to move along, or a type that cannot be projected: unchanged
    assert m.Feature.make(m.HYDROPHOBE, (0, 0, 0)).projecting(True).projected is False
    assert m.Feature.make(m.ACCEPTOR, (0, 0, 0)).projecting(True).projected is False


def test_only_a_projectable_type_can_be_projected() -> None:
    with pytest.raises(ValueError, match="cannot be projected"):
        m.Feature(kind=m.HYDROPHOBE, center=(0.0, 0.0, 0.0), projected=True)
    made = m.Feature.make(m.ACCEPTOR, (0, 0, 0), (0, 0, 1), projected=True)
    assert made.tolerance == pytest.approx(m.TOLERANCE[m.ACCEPTOR] * m.PROJECTED_SCALE)


def test_every_type_has_an_abbreviation() -> None:
    assert [m.SHORT[k] for k in m.TYPES] == [
        "Acc", "Don", "Hyd", "Ani", "Cat", "Aro", "Met", "XB",
    ]  # fmt: skip
    assert set(m.SHORT_PROJECTED) == set(m.PROJECTABLE) == set(m.REACH)


def test_what_a_match_must_satisfy() -> None:
    hypothesis = _hypothesis()
    assert len(hypothesis.enabled) == 2  # the disabled ring is nobody's business
    assert hypothesis.needed == 1  # of those, the hydrophobe is optional
    assert hypothesis.counts() == {m.DONOR: 1, m.HYDROPHOBE: 1}
    assert hypothesis.points().shape == (2, 3)
    # asking for more than there are, or for fewer than none, is held to what there is
    assert m.Hypothesis(features=hypothesis.features, required=99).needed == 2
    assert m.Hypothesis(features=hypothesis.features, required=-1).needed == 0


def test_a_hypothesis_from_a_newer_chemsuite_is_refused() -> None:
    data = _hypothesis().to_json()
    data["version"] = m.VERSION + 1
    with pytest.raises(ValueError, match="newer chemsuite"):
        m.Hypothesis.from_json(data)


def test_what_cannot_be_read() -> None:
    with pytest.raises(ValueError, match="cannot be read"):
        m.Feature.from_json({"kind": m.DONOR})
    with pytest.raises(ValueError, match="cannot be read"):
        m.Exclusion.from_json({"radius": 1.0})
    with pytest.raises(ValueError, match="must be lists"):
        m.Hypothesis.from_json({"features": {"kind": m.DONOR}})


def test_every_type_can_be_named_and_drawn() -> None:
    for kind in m.TYPES:
        assert m.NAMES[kind] and len(m.COLORS[kind]) == 3
        assert kind in m.TOLERANCE
        assert (kind in m.ANGLE) == (kind in m.DIRECTED)
