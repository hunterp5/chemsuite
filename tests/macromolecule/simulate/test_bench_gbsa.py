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

"""MM/GBSA's frozen gates, against what ``scripts/review/gbsa_bench.py`` measured.

Reads ``samples/gbsa/tyk2/score.json`` and ``radii.json`` (the comparator run: about 15 minutes
of ``MMPBSA.py`` plus 15 of OpenMM, both in WSL), so it is skipped without them. Run with
``pytest -m bench -s``.

The gates are the ones the user froze on 2026-12-11 in ``docs/gbsa/g0-review.md``. This file
holds the ones a saved comparator run can decide — 1 to 5, and 6 — each as a number, so that a
later change to the engine, the force field or OpenMM cannot quietly move them. Gates 7 to 9
(speed, determinism, a refused ligand) are about the engine and belong in ``test_gbsa.py`` and
``test_worker.py``, not here.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
NUMBERS = ROOT / "samples" / "gbsa" / "tyk2"
SCORE = NUMBERS / "score.json"

pytestmark = [
    pytest.mark.bench,
    pytest.mark.skipif(not SCORE.is_file(), reason="no gbsa_bench.py run to read"),
]

#: gate 1: kcal/mol, the MM terms against MMPBSA.py at matched parameters (measured 0.001)
MM_LIMIT = 0.01
#: gate 2: kcal/mol, the polar GB term (measured 0.11 on a 4,700-atom complex)
GB_LIMIT = 0.25
#: gate 3: kcal/mol, what a bonded term may leave in the three-system difference (measured 1e-11)
BONDED_LIMIT = 1e-6
#: gate 6: Spearman ρ against the measured affinities, MMPBSA.py's own being 0.769
RANKING = 0.75
#: the ligands the series holds; fewer means a part-finished run, which no gate should pass on
LIGANDS = 13


@pytest.fixture(scope="module")
def score() -> dict:
    return json.loads(SCORE.read_text(encoding="utf-8"))


def test_the_whole_series_was_measured(score) -> None:
    assert score["ligands"] == LIGANDS, "a part-finished run cannot decide the gates"


def test_gate_1_the_mm_terms_match_the_comparator(score) -> None:
    worst = score["worst_abs_difference_kcal"]
    assert worst["vdw"] <= MM_LIMIT and worst["elec"] <= MM_LIMIT


def test_gate_2_the_polar_gb_term_matches_the_comparator(score) -> None:
    assert score["worst_abs_difference_kcal"]["egb"] <= GB_LIMIT


def test_gate_3_every_bonded_term_cancels_in_the_difference(score) -> None:
    assert score["worst_bonded_residual_kcal"] <= BONDED_LIMIT


def test_gate_4_the_nonpolar_model_is_the_one_we_chose(score) -> None:
    """ACE is **not** what the engine uses, so the bench's ACE-against-LCPO difference is the
    size of the mistake the choice avoids, not a tolerance to pass. The gate is that it is
    large enough to matter: if it ever came out small, the reasoning in the plan would need
    revisiting rather than quietly standing."""
    assert score["worst_abs_difference_kcal"]["esurf"] > 1.0


def test_gate_5_every_radius_matches_tleaps_and_the_fallbacks_are_known() -> None:
    radii = json.loads((NUMBERS / "radii.json").read_text(encoding="utf-8"))
    assert len(radii) == LIGANDS
    for name, found in radii.items():
        assert not found["radius_differences"], f"{name}: a GB radius differs from tleap's"
        # every ligand of this series is chlorinated, and GBn2 has no parameters for Cl
        assert found["atoms_on_gbn2_defaults"], f"{name}: expected a halogen on the defaults"


def test_gate_6_the_comparator_ranks_the_series_at_least_this_well(score) -> None:
    """The bar our own ΔE is held to (``test_gbsa.py`` compares ours on the same poses)."""
    assert score["mmpbsa_spearman_vs_experiment"] >= RANKING
