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
"""The scoring block: chemsuite's endpoints, REINVENT's components, and the two constraints.

The curve a REINVENT component is scored on is drawn **inside REINVENT**, so the test that
matters is that the transform chemsuite writes is the curve chemsuite drew. REINVENT cannot be
imported here — it lives in an interpreter of its own with torch in it — so its transform
functions are rewritten from ``reinvent/scoring/transforms/`` below, and the numbers are checked
against the install itself by ``scripts/review/generate_check.py --transforms``, whose measured
deviations ``chemsuite/apps/table/generate/scoring.py`` records.
"""

from __future__ import annotations

import math
import tomllib
from collections.abc import Callable

import numpy as np
import pytest

from chemsuite.apps.table.column_math.mpo import Desirability
from chemsuite.apps.table.generate.components import by_key
from chemsuite.apps.table.generate.constraints import Constraints
from chemsuite.apps.table.generate.objective import DESCRIPTOR, REINVENT, Endpoint, Objective
from chemsuite.apps.table.generate.scoring import render_scoring, transform_lines, transform_problem

EXECUTABLE = "/mnt/c/py/python.exe"
ARGS = "-I -m chemsuite.apps.table.generate.score 'C:\\runs\\objective.json'"


def parsed(objective: Objective, constraints: Constraints | None = None) -> dict:
    """The block as REINVENT's own TOML reader sees it."""
    lines = render_scoring(objective, EXECUTABLE, ARGS, constraints)
    # the block is written for a ``[[stage]]`` table, so give it one to live in
    text = "\n".join(["[[stage]]", *lines])
    return tomllib.loads(text)["stage"][0]["scoring"]


def components_of(block: dict) -> dict[str, list[dict]]:
    """Each component's endpoints, by the name written in the config."""
    out: dict[str, list[dict]] = {}
    for item in block["component"]:
        name, body = next(iter(item.items()))
        out.setdefault(name, []).extend(body["endpoint"])
    return out


# -- REINVENT's own transforms, rewritten from its source ---------------------------------------


def _stable_sigmoid(x: np.ndarray, k: float) -> np.ndarray:
    """``reinvent/scoring/transforms/sigmoid_functions.py``, which runs in base 10."""
    return 1.0 / (1.0 + np.exp(-k * x * math.log(10.0)))


def reinvent_transform(params: dict) -> Callable[[np.ndarray], np.ndarray]:
    """REINVENT's transform for *params*, as its registry would build it."""
    kind = params["type"]
    if kind in ("sigmoid", "reverse_sigmoid"):
        low, high, k = params["low"], params["high"], params["k"]
        sign = 1.0 if kind == "sigmoid" else -1.0

        def run(x: np.ndarray) -> np.ndarray:
            shifted = x - (high + low) / 2
            scale = 10.0 * k / (high - low)
            return _stable_sigmoid(sign * shifted, scale)

        return run
    if kind == "double_sigmoid":
        low, high = params["low"], params["high"]
        div, si, se = params["coef_div"], params["coef_si"], params["coef_se"]

        def run(x: np.ndarray) -> np.ndarray:
            center = (high - low) / 2 + low
            out = np.zeros_like(x, dtype=float)
            left = x < center
            out[left] = _stable_sigmoid(x[left] - low, si / div)
            out[~left] = 1.0 - _stable_sigmoid(x[~left] - high, se / div)
            return out

        return run
    if kind == "right_step":
        return lambda x: (x >= params["high"]) * 1.0
    if kind == "left_step":
        return lambda x: (x <= params["low"]) * 1.0
    return lambda x: ((x >= params["low"]) & (x <= params["high"])) * 1.0


def as_params(curve: Desirability) -> dict:
    """What :func:`transform_lines` wrote, read back as a dict."""
    text = "\n".join(line.replace("transform.", "") for line in transform_lines(curve))
    return tomllib.loads(text)


class TestTheCurveSurvivesTheJourney:
    """Each shape chemsuite allows on a REINVENT row is the same curve REINVENT will apply."""

    @pytest.mark.parametrize(
        "curve",
        [
            Desirability("a", "sigmoid", 2.0, 5.0),
            Desirability("a", "sigmoid", 2.0, 5.0, steepness=3.0),
            Desirability("a", "sigmoid", 2.0, 5.0, steepness=0.3),
            Desirability("a", "reversesigmoid", 0.3, 0.7),
            Desirability("a", "reversesigmoid", 100.0, 500.0, steepness=2.0),
            Desirability("a", "maximize", 0.4, 0.9, hard=True),
            Desirability("a", "minimize", 0.0, 3.0, hard=True),
            Desirability("a", "target", 0.3, 0.8, hard=True),
        ],
    )
    def test_the_sigmoids_and_the_steps_are_the_same_function(self, curve: Desirability) -> None:
        low, high = sorted((curve.low, curve.high))
        span = high - low or 1.0
        x = np.linspace(low - span, high + span, 201)
        theirs = reinvent_transform(as_params(curve))(x)
        assert np.allclose(theirs, curve.score(x), atol=1e-6)

    @pytest.mark.parametrize(
        "curve",
        [
            Desirability("a", "doublesigmoid", 2.0, 5.0),
            Desirability("a", "doublesigmoid", 0.0, 1.0),
            Desirability("a", "doublesigmoid", 100.0, 500.0),
            Desirability("a", "doublesigmoid", 2.0, 5.0, steepness=2.0),
        ],
    )
    def test_the_double_sigmoid_is_close(self, curve: Desirability) -> None:
        """REINVENT's is two half-curves meeting in the middle and chemsuite's is a product of
        two logistics, so this one is the one shape that is close rather than equal."""
        low, high = sorted((curve.low, curve.high))
        span = high - low
        x = np.linspace(low - span, high + span, 201)
        theirs = reinvent_transform(as_params(curve))(x)
        assert np.allclose(theirs, curve.score(x), atol=1e-3)

    def test_a_sigmoid_with_no_band_becomes_a_step(self) -> None:
        """A zero-width sigmoid is a step, and REINVENT's own disagrees with chemsuite's at the
        one value, so the step transform is written instead."""
        assert as_params(Desirability("a", "sigmoid", 3.0, 3.0))["type"] == "right_step"
        assert as_params(Desirability("a", "reversesigmoid", 3.0, 3.0))["type"] == "left_step"

    def test_a_double_sigmoid_with_no_band_is_a_spike(self) -> None:
        params = as_params(Desirability("a", "doublesigmoid", 3.0, 3.0))
        assert params["coef_div"] == 0.0


class TestWhatReinventCannotDraw:
    def test_a_straight_ramp_is_refused(self) -> None:
        said = transform_problem(Desirability("LogP", "maximize", 1.0, 4.0))
        assert "no straight ramp" in said
        assert "LogP" in said

    def test_the_same_ramp_as_a_step_is_fine(self) -> None:
        assert transform_problem(Desirability("LogP", "maximize", 1.0, 4.0, hard=True)) == ""

    def test_a_bell_curve_is_refused(self) -> None:
        assert "bell curve" in transform_problem(Desirability("a", "gaussian", target=2.0))

    def test_rendering_one_it_cannot_draw_raises(self) -> None:
        with pytest.raises(ValueError, match="no straight ramp"):
            transform_lines(Desirability("a", "maximize", 1.0, 4.0))


class TestTheBlock:
    def test_chemsuites_endpoints_go_in_one_external_process(self) -> None:
        objective = Objective(
            (
                Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
                Endpoint(DESCRIPTOR, "MolLogP", Desirability("LogP", "target", 1.0, 4.0)),
            )
        )
        found = components_of(parsed(objective))
        assert list(found) == ["ExternalProcess"]
        assert [item["name"] for item in found["ExternalProcess"]] == ["QED", "LogP"]
        assert all(item["params"]["executable"] == EXECUTABLE for item in found["ExternalProcess"])

    def test_a_straight_ramp_is_still_allowed_on_chemsuites_own_endpoint(self) -> None:
        """chemsuite's scorer applies the curve itself, so REINVENT never sees it."""
        objective = Objective(
            (Endpoint(DESCRIPTOR, "MolLogP", Desirability("LogP", "maximize", 1.0, 4.0)),)
        )
        endpoint = components_of(parsed(objective))["ExternalProcess"][0]
        assert "transform" not in endpoint

    def test_each_reinvent_component_gets_a_block_of_its_own(self) -> None:
        objective = Objective(
            (
                Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9)),
                Endpoint(REINVENT, "SAScore", Desirability("SA", "reversesigmoid", 2.0, 5.0)),
            )
        )
        found = components_of(parsed(objective))
        assert set(found) == {"ExternalProcess", "SAScore"}
        assert found["SAScore"][0]["transform"]["type"] == "reverse_sigmoid"

    def test_two_endpoints_of_one_component_share_its_block(self) -> None:
        """REINVENT collects a component's parameters into one list per key, one per endpoint."""
        objective = Objective(
            (
                Endpoint(REINVENT, "PMI:npr1", Desirability("NPR1", "target", 0.3, 0.8, hard=True)),
                Endpoint(REINVENT, "PMI:npr2", Desirability("NPR2", "target", 0.1, 0.5, hard=True)),
            )
        )
        found = components_of(parsed(objective))
        assert list(found) == ["PMI"]
        assert [item["params"]["property"] for item in found["PMI"]] == ["npr1", "npr2"]

    def test_the_fixed_parameters_are_written(self) -> None:
        objective = Objective(
            (
                Endpoint(
                    REINVENT,
                    "TanimotoSimilarity",
                    Desirability("Sim", "sigmoid", 0.3, 0.7),
                    "CCO, c1ccccc1",
                ),
            )
        )
        params = components_of(parsed(objective))["TanimotoSimilarity"][0]["params"]
        assert params == dict(by_key("TanimotoSimilarity").fixed, smiles=["CCO", "c1ccccc1"])
        assert params["radius"] == 2  # ECFP4, which is what chemsuite's own fingerprints default to

    def test_an_objective_of_reinvents_components_alone_has_no_scorer_block(self) -> None:
        """A campaign chemsuite scores nothing in is legitimate: its scorer is never run."""
        objective = Objective(
            (Endpoint(REINVENT, "QED", Desirability("QED", "maximize", 0.3, 0.9, hard=True)),)
        )
        assert list(components_of(parsed(objective))) == ["QED"]

    def test_the_weights_and_the_mean_are_reinvents(self) -> None:
        objective = Objective(
            (
                Endpoint(
                    REINVENT, "SAScore", Desirability("SA", "reversesigmoid", 2.0, 5.0, weight=3.0)
                ),
            ),
            "arithmetic",
        )
        block = parsed(objective)
        assert block["type"] == "arithmetic_mean"
        assert components_of(block)["SAScore"][0]["weight"] == 3.0


class TestTheConstraints:
    def test_a_must_contain_smarts_becomes_the_penalty_component(self) -> None:
        objective = Objective((Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0, 1)),))
        found = components_of(parsed(objective, Constraints(must_contain="c1ccccc1")))
        endpoint = found["MatchingSubstructure"][0]
        assert endpoint["params"] == {"smarts": "c1ccccc1", "use_chirality": False}
        # a penalty multiplies the score, so it carries neither a weight nor a transform
        assert "weight" not in endpoint
        assert "transform" not in endpoint

    def test_chirality_is_passed_on(self) -> None:
        objective = Objective((Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0, 1)),))
        constraints = Constraints(must_contain="C[C@H](N)O", use_chirality=True)
        found = components_of(parsed(objective, constraints))
        assert found["MatchingSubstructure"][0]["params"]["use_chirality"] is True

    def test_no_constraints_add_nothing(self) -> None:
        objective = Objective((Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0, 1)),))
        assert list(components_of(parsed(objective, Constraints()))) == ["ExternalProcess"]

    def test_a_reaction_filter_becomes_the_filter_component(self) -> None:
        objective = Objective((Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0, 1)),))
        constraints = Constraints(
            reaction_filter="selective", reactions=("[C:1][N:2]>>[C:1][*].[N:2][*]",)
        )
        endpoint = components_of(parsed(objective, constraints))["ReactionFilter"][0]
        assert endpoint["params"]["type"] == "selective"
        assert endpoint["params"]["reaction_smarts"] == ["[C:1][N:2]>>[C:1][*].[N:2][*]"]

    def test_a_filter_with_no_reactions_is_not_written(self) -> None:
        objective = Objective((Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0, 1)),))
        constraints = Constraints(reaction_filter="selective")
        assert list(components_of(parsed(objective, constraints))) == ["ExternalProcess"]


class TestWhatTheConstraintsRefuse:
    def test_a_smarts_that_is_not_one(self) -> None:
        assert "not a SMARTS" in Constraints(must_contain="[F,Cl").problem()

    def test_a_smarts_that_is_one(self) -> None:
        assert Constraints(must_contain="[F,Cl]").problem() == ""

    def test_a_reaction_filter_under_the_wrong_generator(self) -> None:
        constraints = Constraints(reaction_filter="selective", reactions=("a",))
        assert "R-groups and Linker" in constraints.problem("denovo")

    def test_a_reaction_filter_with_nothing_to_allow(self) -> None:
        said = Constraints(reaction_filter="selective").problem("rgroups")
        assert "at least one reaction" in said

    def test_a_reaction_that_is_not_one(self) -> None:
        constraints = Constraints(reaction_filter="selective", reactions=("not a reaction",))
        assert "cannot be used" in constraints.problem("rgroups")

    def test_nothing_set_is_no_problem(self) -> None:
        assert Constraints().problem("denovo") == ""
        assert not Constraints().any


class TestRemembering:
    def test_the_constraints_survive_a_round_trip(self) -> None:
        constraints = Constraints("c1ccccc1", True, "selective", ("[C:1]>>[C:1][*]",))
        assert Constraints.from_json(constraints.to_json()) == constraints

    def test_anything_else_reads_as_none_of_them(self) -> None:
        assert Constraints.from_json("nonsense") == Constraints()
        assert Constraints.from_json({"reaction_filter": "nonesuch"}) == Constraints()
