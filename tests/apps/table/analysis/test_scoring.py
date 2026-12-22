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

from __future__ import annotations

import math

import numpy as np
import pytest

from chemsuite.apps.table.analysis.binning import (
    BinSpec,
    assign,
    bin_values,
    parse_names,
    parse_numbers,
)
from chemsuite.apps.table.analysis.mpo import (
    SHAPES,
    STEEPNESS,
    Desirability,
    MpoProfile,
    combine,
    dragged,
    handles,
    span,
    steepened,
)
from chemsuite.apps.table.analysis.selectivity import looks_like_assay, selectivity

NAN = math.nan


# -- MPO ---------------------------------------------------------------------------------------
def test_linear_shapes() -> None:
    x = np.array([0, 2, 5, 8, 10, NAN])
    up = Desirability("a", "maximize", 2, 8).score(x)
    assert np.allclose(up[:5], [0, 0, 0.5, 1, 1]) and math.isnan(up[5])
    down = Desirability("a", "minimize", 2, 8).score(x)
    assert np.allclose(down[:5], [1, 1, 0.5, 0, 0])
    target = Desirability("a", "target", 2, 10, target=4).score(x)
    assert np.allclose(target[:5], [0, 0, 5 / 6, 2 / 6, 0])
    hard = Desirability("a", "maximize", 2, 8, hard=True).score(x)
    assert np.allclose(hard[:5], [0, 0, 0, 1, 1])
    window = Desirability("a", "target", 2, 8, hard=True).score(x)
    assert np.allclose(window[:5], [0, 1, 1, 1, 0])


def test_gaussian_and_validation() -> None:
    d = Desirability("a", "gaussian", target=3, width=1).score(np.array([3.0, 4.0]))
    assert d == pytest.approx([1, math.exp(-0.5)])
    with pytest.raises(ValueError):
        Desirability("a", "sideways")
    with pytest.raises(ValueError):
        Desirability("a", weight=-1)


def test_sigmoid_shapes() -> None:
    x = np.array([2, 5, 8, 0, 10, NAN])
    # low and high mean what they mean for maximize: 0.01 and 0.99, so the two are swappable
    up = Desirability("a", "sigmoid", 2, 8).score(x)
    assert up[:3] == pytest.approx([0.01, 0.5, 0.99]) and math.isnan(up[5])
    assert up[3] < 0.01 and up[4] > 0.99
    down = Desirability("a", "reversesigmoid", 2, 8).score(x)
    assert down[:5] == pytest.approx(1 - up[:5])
    band = Desirability("a", "doublesigmoid", 2, 8).score(x)
    assert band[0] == pytest.approx(0.5) and band[2] == pytest.approx(0.5)
    assert band[1] == pytest.approx(1.0, abs=1e-3)  # the peak only approaches 1
    assert band[3] == pytest.approx(band[4])  # and the band is symmetric about its center


def test_steepness_runs_from_a_slope_to_a_step() -> None:
    x = np.array([3.5, 6.5])
    gentle = Desirability("a", "sigmoid", 2, 8, steepness=0.2).score(x)
    sharp = Desirability("a", "sigmoid", 2, 8, steepness=8).score(x)
    assert gentle[0] > sharp[0] and gentle[1] < sharp[1]  # sharper hugs 0 and 1
    assert sharp == pytest.approx([0, 1], abs=1e-6)
    middle = Desirability("a", "sigmoid", 2, 8, steepness=8).score(np.array([5.0]))
    assert middle[0] == pytest.approx(0.5)  # however sharp, the center is the halfway point
    # a soft band overlaps itself, and says so rather than being scaled back up to 1
    assert Desirability("a", "doublesigmoid", 2, 8, steepness=0.2).score(np.array([5.0]))[0] < 0.8
    with pytest.raises(ValueError):
        Desirability("a", "sigmoid", steepness=0)


def test_a_shape_with_no_span_is_a_step() -> None:
    x = np.array([4.0, 5.0, 6.0])
    assert Desirability("a", "sigmoid", 5, 5).score(x) == pytest.approx([0, 1, 1])
    assert Desirability("a", "reversesigmoid", 5, 5).score(x) == pytest.approx([1, 1, 0])
    assert Desirability("a", "doublesigmoid", 5, 5).score(x) == pytest.approx([0, 1, 0])


def test_a_desirability_saved_before_steepness_still_loads() -> None:
    """Profiles and objectives written before the S-curves have no steepness field."""
    old = {"column": "MW", "shape": "maximize", "low": 350.0, "high": 500.0, "weight": 1.0}
    fields = Desirability.__dataclass_fields__
    loaded = Desirability(**{k: v for k, v in old.items() if k in fields})
    assert loaded == Desirability("MW", "maximize", 350.0, 500.0) and loaded.steepness == 1.0


# -- dragging a curve by its own points ---------------------------------------------------------
def test_every_handle_sits_on_the_curve() -> None:
    """A handle drawn off the line would make a drag look broken, whatever it did."""
    for shape in SHAPES:
        curve = Desirability("a", shape, 2, 8, target=4, width=1.5)
        for handle in handles(curve):
            assert handle.y == pytest.approx(
                float(curve.score(np.array([handle.x]))[0]), abs=1e-9
            ), f"{shape}:{handle.key}"


def test_which_points_each_shape_offers() -> None:
    def keys(curve: Desirability) -> list[str]:
        return [handle.key for handle in handles(curve)]

    assert keys(Desirability("a", "maximize", 2, 8)) == ["low", "high"]
    assert keys(Desirability("a", "target", 2, 8)) == ["low", "target", "high"]
    assert keys(Desirability("a", "gaussian", target=4)) == ["target", "width"]
    assert keys(Desirability("a", "sigmoid", 2, 8)) == ["low", "steepness", "high"]
    # a hard limit is a step, so the limit it ignores is not offered as a dead handle
    assert keys(Desirability("a", "maximize", 2, 8, hard=True)) == ["edge"]
    assert keys(Desirability("a", "target", 2, 8, hard=True)) == ["low", "high"]
    assert [handle.vertical for handle in handles(Desirability("a", "sigmoid", 2, 8))] == [
        False,
        True,
        False,
    ]


def test_dragging_a_point_keeps_the_curve_valid() -> None:
    curve = Desirability("a", "maximize", 2, 8)
    assert dragged(curve, "low", 5).low == 5
    assert dragged(curve, "low", 99) == Desirability("a", "maximize", 8, 8)  # never past high
    assert dragged(curve, "high", -99) == Desirability("a", "maximize", 2, 2)
    assert dragged(curve, "low", math.nan) == curve
    assert dragged(curve, "nothing", 5) == curve
    # a range's target stays inside it, a bell curve's goes where it is put
    assert dragged(Desirability("a", "target", 2, 8), "target", 99).target == 8
    assert dragged(Desirability("a", "gaussian", target=4), "target", 99).target == 99
    assert dragged(Desirability("a", "gaussian", target=4, width=1), "width", 2.5).width == 1.5
    # a step keeps its span when its one edge moves, so going back to a slope is unsurprising
    step = Desirability("a", "maximize", 2, 8, hard=True)
    assert dragged(step, "edge", 20) == Desirability("a", "maximize", 14, 20, hard=True)


def test_bending_a_curve_only_applies_to_the_s_curves() -> None:
    curve = Desirability("a", "sigmoid", 2, 8)
    assert steepened(curve, 3).steepness == pytest.approx(3)
    assert steepened(curve, 1e6).steepness == STEEPNESS[1]  # held inside its limits
    assert steepened(curve, 1e-6).steepness == STEEPNESS[0]
    assert steepened(curve, 0) == curve and steepened(curve, math.nan) == curve
    assert steepened(Desirability("a", "maximize", 2, 8), 3).steepness == 1.0


def test_the_span_to_draw_a_curve_over() -> None:
    assert span(Desirability("a", "maximize", 2, 8)) == pytest.approx((0.2, 9.8))
    assert span(Desirability("a", "gaussian", target=4, width=2)) == pytest.approx((-2, 10))
    low, high = span(Desirability("a", "maximize", 5, 5))  # no span of its own: padded anyway
    assert low < 5 < high


def test_combine_methods_and_missing_values() -> None:
    a = np.array([1.0, 0.5, 0.0, NAN])
    b = np.array([0.25, 0.5, 1.0, 0.8])
    geometric = combine([a, b], [1, 1])
    assert np.allclose(geometric[:3], [0.5, 0.5, 0]) and math.isnan(geometric[3])
    arithmetic = combine([a, b], [3, 1], "arithmetic")
    assert np.allclose(arithmetic[:3], [0.8125, 0.5, 0.25])
    skipping = combine([a, b], [1, 1], skip_missing=True)
    assert skipping[3] == pytest.approx(0.8)
    weighted = combine([np.array([0.25]), np.array([1.0])], [2, 0])
    assert weighted[0] == pytest.approx(0.25)  # weight 0: ignored


def test_profile_round_trips_through_json() -> None:
    profile = MpoProfile(
        (Desirability("cLogP", "target", 1, 4), Desirability("MW", "minimize", 350, 500, weight=2)),
        "arithmetic",
        True,
    )
    assert MpoProfile.from_json(profile.to_json()) == profile
    overall, parts = profile.score({"cLogP": np.array([2.5]), "MW": np.array([425.0])})
    assert len(parts) == 2 and overall[0] == pytest.approx((1 + 2 * 0.5) / 3)
    with pytest.raises(ValueError):
        MpoProfile.from_json('{"format": "other"}')
    with pytest.raises(ValueError):
        MpoProfile.from_json("not json")


# -- binning -----------------------------------------------------------------------------------
X = np.array([1, 2, 2, 3, 4, 5, 6, 7, 8, 9, 10, NAN])


def test_equal_width_and_count() -> None:
    width = bin_values(X, BinSpec("equal_width", 3))
    assert width.range_names == ("[1, 4)", "[4, 7)", "[7, 10]")
    assert width.index.tolist() == [0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 2, -1]
    assert width.labels(width.class_names)[0] == "Low" and width.labels(width.range_names)[-1] == ""
    count = bin_values(X, BinSpec("equal_count", 3))
    assert count.counts().tolist() == [4, 4, 3]
    ties = bin_values(np.array([1, 1, 1, 1, 2]), BinSpec("equal_count", 4))
    assert len(ties.intervals) == 2  # equal values share a bin


def test_width_and_limits() -> None:
    aligned = bin_values(X, BinSpec("equal_width", width=2.5))
    assert aligned.range_names == ("[0, 2.5)", "[2.5, 5)", "[5, 7.5)", "[7.5, 10]")
    limited = bin_values(X, BinSpec("equal_width", 2, minimum=2, maximum=6))
    assert limited.index.tolist()[:8] == [-1, 0, 0, 0, 1, 1, 1, -1]


def test_custom_edges_and_names() -> None:
    open_ends = bin_values(X, BinSpec("custom", edges=(3, 6), names=("A", "B", "C")))
    assert open_ends.range_names == ("< 3", "[3, 6)", "≥ 6")
    assert open_ends.labels(open_ends.class_names)[:5] == ["A", "A", "A", "B", "B"]
    closed = bin_values(X, BinSpec("custom", edges=(3, 6), open_ends=False))
    assert closed.index.tolist()[:8] == [-1, -1, -1, 0, 0, 0, 0, -1]
    with pytest.raises(ValueError, match="3 bins"):
        bin_values(X, BinSpec("custom", edges=(3, 6), names=("A", "B")))
    assert parse_numbers("5, 6;7 8") == (5, 6, 7, 8)
    for bad in ("", "5, x", "6, 5"):
        with pytest.raises(ValueError):
            parse_numbers(bad)
    assert parse_names(" Low, High ") == ("Low", "High") and parse_names("") == ()
    with pytest.raises(ValueError):
        parse_names("a,,b")


def test_assign_edges_and_errors() -> None:
    spec_bins = bin_values(np.array([0.0, 10.0]), BinSpec("equal_width", 2)).intervals
    assert assign(np.array([-1, 0, 4.99, 5, 10, 10.01]), spec_bins).tolist() == [-1, 0, 0, 1, 1, -1]
    assert len(bin_values(np.array([4.0, 4.0]), BinSpec("equal_width", 5)).intervals) == 1
    with pytest.raises(ValueError):
        bin_values(np.array([NAN]), BinSpec("equal_width"))
    with pytest.raises(ValueError):
        bin_values(X, BinSpec("equal_width", width=0.001))


# -- selectivity -------------------------------------------------------------------------------
def test_selectivity_on_p_scale() -> None:
    primary = np.array([8.0, 7.0, NAN, 6.0])
    result = selectivity(
        primary,
        {"T2": np.array([6, 6.5, 5, NAN]), "T3": np.array([5, NAN, 1, NAN])},
        potency_cutoff=7,
        window=1,
    )
    assert np.allclose(result.by_target["T2"][:2], [2, 0.5])
    assert result.minimum[:2].tolist() == [2, 0.5] and math.isnan(result.minimum[3])
    assert result.narrow == ["no", "yes", "", ""]


def test_selectivity_from_concentrations() -> None:
    result = selectivity(
        np.array([10.0, 100.0, 0.0]),
        {"hERG": np.array([1000.0, 200.0, 5.0])},
        concentrations=True,
        potency_cutoff=150,
        window=1,
    )
    assert np.allclose(result.by_target["hERG"][:2], [2, math.log10(2)])
    assert math.isnan(result.by_target["hERG"][2])  # zero is not a concentration
    assert result.narrow == ["no", "yes", ""]


def test_assay_names() -> None:
    assert all(looks_like_assay(n) for n in ("pIC50", "hERG IC50 (uM)", "Ki", "target_pKi"))
    assert not any(looks_like_assay(n) for n in ("MW", "Kinase family", "Notes"))
