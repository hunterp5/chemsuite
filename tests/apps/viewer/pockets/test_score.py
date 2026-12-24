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
"""The druggability score: the published model, the scale it reads residues with, and the two
readings settled by measurement (`docs/pockets/p3-review.md`)."""

from __future__ import annotations

import math

import pytest

from chemsuite.apps.viewer.pockets import score

#: a pocket lined by one of everything, for the descriptors that count residues
EVERY = sorted(score.MONERA)


def test_the_scale_is_moneras_table_2() -> None:
    """Phe 100 and Gly 0 by construction, and the values either side of them."""
    assert len(score.MONERA) == 20
    assert score.MONERA["PHE"] == 100.0
    assert score.MONERA["GLY"] == 0.0
    assert score.MONERA["ILE"] == 99.0
    assert score.MONERA["TRP"] == 97.0
    assert score.MONERA["ASP"] == -55.0
    assert max(score.MONERA.values()) == 100.0


def test_proline_is_the_value_fpockets_own_scores_imply() -> None:
    """Table 2 leaves Pro out; Table 1 would make it -28, and solving the scale out of 739
    reported hydrophobicity scores gives -46, which is what the model was fitted with."""
    assert score.MONERA["PRO"] == -46.0


def test_the_polar_residues_are_the_classic_set_with_trp_and_tyr() -> None:
    assert "TRP" in score.POLAR and "TYR" in score.POLAR
    assert "CYS" not in score.POLAR, "measured: cysteine is not counted"
    assert score.POLAR.isdisjoint({"ALA", "GLY", "ILE", "LEU", "MET", "PHE", "PRO", "VAL"})
    assert len(score.POLAR) == 11


def test_the_hydrophobicity_score_is_the_mean_over_the_lining_residues() -> None:
    assert score.hydrophobicity(["PHE", "GLY"]) == 50.0
    assert score.hydrophobicity(["phe"]) == 100.0, "a name is read whatever its case"
    assert score.hydrophobicity(EVERY) == pytest.approx(sum(score.MONERA.values()) / 20)


def test_a_residue_the_scale_does_not_name_is_left_out() -> None:
    assert score.hydrophobicity(["PHE", "GLY", "UNK"]) == 50.0
    assert score.hydrophobicity(["HOH", "ATP"]) == 0.0, "a pocket with no scale to read"
    assert score.hydrophobicity([]) == 0.0


def test_the_polarity_score_counts_the_polar_residues() -> None:
    assert score.polarity(["ASP", "GLU", "PHE"]) == 2.0
    assert score.polarity(EVERY) == float(len(score.POLAR))
    assert score.polarity(["PHE", "LEU"]) == 0.0
    assert score.polarity(["ASP"], polar={"PHE"}) == 0.0, "the set may be asked for"


def test_normalizing_is_min_max_over_the_proteins_pockets() -> None:
    assert score.normalized([1.0, 3.0, 2.0]) == [0.0, 1.0, 0.5]
    assert score.normalized([]) == []


def test_pockets_that_share_one_value_are_each_the_largest_there_is() -> None:
    assert score.normalized([4.0]) == [1.0], "a protein with a single pocket"
    assert score.normalized([2.0, 2.0]) == [1.0, 1.0]
    assert score.normalized([0.0, 0.0]) == [0.0, 0.0], "nothing to normalize over"


def test_the_sub_models_run_over_their_published_ranges() -> None:
    """Table 3's three single-descriptor models, read at the ends of their descriptors."""
    (i1, s1), (i2, s2), (i3, s3) = score.SUB_MODELS
    assert score.sigmoid(i1) == pytest.approx(0.006, abs=5e-4)
    assert score.sigmoid(i1 + s1) == pytest.approx(0.81, abs=5e-3)
    assert score.sigmoid(i2) == pytest.approx(0.065, abs=5e-3)
    assert score.sigmoid(i2 + s2 * 100) == pytest.approx(0.95, abs=5e-3)
    assert score.sigmoid(i3) == pytest.approx(0.080, abs=5e-3)
    assert score.sigmoid(i3 + s3) == pytest.approx(0.579, abs=5e-3)


def test_the_drug_score_is_the_fourth_model_over_the_three() -> None:
    """Worked out by hand from Table 3 for a pocket at the top of every descriptor."""
    f1, f2, f3 = (
        1 / (1 + math.exp(-(-5.141 + 6.579 * 1.0))),
        1 / (1 + math.exp(-(-2.669 + 0.056 * 100.0))),
        1 / (1 + math.exp(-(-2.445 + 2.762 * 1.0))),
    )
    z = -6.238 + 4.592 * f1 + 5.717 * f2 + 3.985 * f3
    assert score.drug_score(1.0, 100.0, 1.0) == pytest.approx(1 / (1 + math.exp(-z)))


def test_a_pocket_with_nothing_going_for_it_scores_near_zero() -> None:
    worst = score.drug_score(0.0, -55.0, 0.0)
    assert 0.0 < worst < 0.01
    assert worst < score.DRUGGABLE < score.drug_score(1.0, 100.0, 1.0) < 1.0


def test_every_score_rises_with_every_descriptor() -> None:
    """Each coefficient is positive, so no descriptor may turn the score the other way."""
    middle = score.drug_score(0.5, 40.0, 0.5)
    assert score.drug_score(0.6, 40.0, 0.5) > middle
    assert score.drug_score(0.5, 50.0, 0.5) > middle
    assert score.drug_score(0.5, 40.0, 0.6) > middle


def test_the_logistic_holds_at_the_ends() -> None:
    assert score.sigmoid(-800.0) == pytest.approx(0.0), "no overflow either way"
    assert score.sigmoid(800.0) == pytest.approx(1.0)
    assert score.sigmoid(0.0) == 0.5
