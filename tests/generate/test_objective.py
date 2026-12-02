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
"""What a generative run is scored on: the endpoints, and the ones that are refused.

The endpoints are computed from bare SMILES, because a generated molecule is in no table. These
tests fit their own small model rather than reading a shipped archive, as
``tests/permeability/test_predict.py`` does, so what they measure is the objective and not the
model.
"""

from __future__ import annotations

import warnings
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from chemsuite.analysis.mpo import Desirability
from chemsuite.generate.objective import (
    ALERTS,
    DESCRIPTOR,
    MODEL,
    PERMEABILITY,
    Endpoint,
    Objective,
    ObjectiveError,
    scored,
    values,
)
from chemsuite.permeability import ENDPOINTS
from chemsuite.permeability import models as shipped
from chemsuite.qsar.fit import fit
from chemsuite.qsar.recipe import Recipe

#: enough molecules to fit on, varied enough that the descriptors are not all the same number
SMILES = [
    "CCO", "CCCO", "CCCCO", "c1ccccc1", "c1ccccc1O", "c1ccccc1N", "CC(=O)O", "CC(=O)N",
    "CCN(CC)CC", "COc1ccccc1", "Clc1ccccc1", "Fc1ccccc1", "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "CN1C=NC2=C1C(=O)N(C)C(=O)N2C", "CC(=O)Nc1ccc(O)cc1", "OC(=O)c1ccccc1O",
    "CCCCCCCC", "CCCCCCCCO", "c1ccc2ccccc2c1", "C1CCCCC1", "C1CCNCC1", "CCOC(=O)C",
    "NCCc1ccc(O)cc1", "CSCC", "CC#N", "CCBr", "CCI", "OCC(O)CO", "NCCO", "CC(N)C(=O)O",
]  # fmt: skip
#: a batch as REINVENT hands one over: a generator does produce nonsense, and often a blank
BATCH = ["CCO", "c1ccccc1O", "not a molecule", ""]
DESCRIPTORS = ("MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors", "RingCount")


def a_descriptor(key: str = "MolWt", name: str = "", **curve) -> Endpoint:
    return Endpoint(DESCRIPTOR, key, Desirability(name or key, **curve))


def an_objective(*endpoints: Endpoint, method: str = "geometric") -> Objective:
    return Objective(endpoints or (a_descriptor(),), method)


@pytest.fixture(scope="module")
def model_file(tmp_path_factory) -> Path:
    """A small regression model, saved as a ``.csqm`` a chemist could have picked."""
    from chemsuite.qsar import features

    recipe = Recipe(
        task="regression",
        target="y",
        structures="Structure",
        descriptors=DESCRIPTORS,
        split="random",
        budget="quick",
        max_features=len(DESCRIPTORS),
        seed=0,
        without=("hgb", "rf", "mlp", "knn", "pls", "svr", "svc"),
    )
    pool = features.build(SMILES, recipe)
    rng = np.random.default_rng(0)
    y = pool.x[:, 1] - 0.01 * pool.x[:, 2] + rng.normal(scale=0.1, size=pool.rows)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fitted = fit(
            pool.x,
            pool.names,
            y,
            np.arange(pool.rows),
            recipe,
            keys=[f"KEY{i:04d}" for i in range(pool.rows)],
        )
    path = tmp_path_factory.mktemp("models") / "small.csqm"
    fitted.model.save(path)
    return path


class TestAnEndpoint:
    def test_its_name_is_its_desirabilitys_column(self) -> None:
        item = a_descriptor("MolWt", "Weight")
        assert item.name == "Weight"

    def test_an_unknown_kind_is_refused(self) -> None:
        with pytest.raises(ObjectiveError, match="unknown endpoint kind"):
            Endpoint("docking", "vina", Desirability("Score"))

    def test_an_endpoint_needs_something_to_compute(self) -> None:
        with pytest.raises(ObjectiveError, match="needs something to compute"):
            Endpoint(DESCRIPTOR, "  ", Desirability("Weight"))


class TestAnObjective:
    def test_it_needs_at_least_one_endpoint(self) -> None:
        with pytest.raises(ObjectiveError, match="at least one endpoint"):
            Objective(())

    def test_two_endpoints_may_not_share_a_name(self) -> None:
        with pytest.raises(ObjectiveError, match="both called 'Weight'"):
            Objective((a_descriptor("MolWt", "Weight"), a_descriptor("HeavyAtomCount", "Weight")))

    def test_an_unknown_method_is_refused(self) -> None:
        with pytest.raises(ObjectiveError, match="unknown combine method"):
            an_objective(method="median")

    def test_it_round_trips_through_json(self, model_file: Path) -> None:
        before = an_objective(
            a_descriptor("QED", shape="maximize", low=0.3, high=0.9, weight=2.0),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1, hard=True)),
            Endpoint(MODEL, str(model_file), Desirability("Potency", "target", 5, 9, target=7)),
            method="arithmetic",
        )
        after = Objective.from_json(before.to_json())
        assert after == before

    def test_text_that_is_not_an_objective_is_refused(self) -> None:
        with pytest.raises(ObjectiveError, match="not a chemsuite objective"):
            Objective.from_json('{"format": "chemsuite-mpo", "properties": []}')

    def test_broken_json_is_refused(self) -> None:
        with pytest.raises(ObjectiveError, match="not a valid objective"):
            Objective.from_json("{oh no")


class TestScoringABatch:
    def test_a_descriptor_endpoint_scores_every_molecule(self) -> None:
        objective = an_objective(a_descriptor("MolWt", "Weight", shape="minimize", high=500))
        result = scored(objective, BATCH)

        assert result.raw["Weight"][0] == pytest.approx(46.069, abs=1e-3)
        assert result.desirability["Weight"][0] == pytest.approx(1 - 46.069 / 500, abs=1e-3)
        # a molecule RDKit cannot read, and a blank, are missing rather than zero: the scorer
        # is what decides what a missing value is worth
        assert np.isnan(result.raw["Weight"][2:]).all()
        assert np.isnan(result.desirability["Weight"][2:]).all()

    def test_the_same_descriptor_may_carry_two_curves(self) -> None:
        objective = an_objective(
            a_descriptor("MolWt", "Small", shape="minimize", low=100, high=300),
            a_descriptor("MolWt", "Large", shape="maximize", low=100, high=300),
        )
        found = values(objective, ["c1ccccc1O"])

        assert found["Small"] == pytest.approx(found["Large"])

    def test_an_alert_endpoint_counts_what_a_molecule_hits(self) -> None:
        objective = an_objective(
            Endpoint(ALERTS, "BRENK", Desirability("Brenk", "minimize", 0, 1, hard=True))
        )
        result = scored(objective, ["CCO", "C=CC(=O)OC", "not a molecule"])

        assert result.raw["Brenk"][0] == 0.0  # ethanol hits nothing
        assert result.raw["Brenk"][1] >= 1.0  # an acrylate is a Michael acceptor
        assert result.desirability["Brenk"][:2] == pytest.approx([1.0, 0.0])
        assert np.isnan(result.raw["Brenk"][2])

    def test_a_saved_model_scores_from_smiles_alone(self, model_file: Path) -> None:
        objective = an_objective(
            Endpoint(MODEL, str(model_file), Desirability("Potency", "maximize", 0, 5))
        )
        result = scored(objective, BATCH)

        assert np.isfinite(result.raw["Potency"][:2]).all()
        assert np.isnan(result.raw["Potency"][2:]).all()
        said = result.desirability["Potency"][:2]
        assert ((said >= 0) & (said <= 1)).all()

    def test_an_empty_batch_gives_an_empty_value_for_every_endpoint(self, model_file: Path) -> None:
        objective = an_objective(
            a_descriptor("MolWt", "Weight"),
            Endpoint(MODEL, str(model_file), Desirability("Potency")),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS")),
        )
        found = values(objective, [])

        assert sorted(found) == ["PAINS", "Potency", "Weight"]
        assert all(part.shape == (0,) for part in found.values())

    def test_the_desirabilities_are_the_tables_own(self) -> None:
        """The objective and the MPO column are the same curves on the same numbers."""
        objective = an_objective(
            a_descriptor("MolWt", "Weight", shape="target", low=200, high=400, weight=2.0),
            a_descriptor("MolLogP", "LogP", shape="gaussian", target=3.0, width=1.5),
        )
        result = scored(objective, SMILES[:8])
        _, parts = objective.as_profile().score(result.raw)

        for part, name in zip(parts, objective.names, strict=True):
            assert part == pytest.approx(result.desirability[name], nan_ok=True)


@pytest.mark.skipif(
    not all(shipped.installed(item) for item in ENDPOINTS),
    reason="the shipped permeability models are not installed",
)
class TestThePermeabilityEndpoints:
    def test_each_shipped_model_scores_a_batch(self) -> None:
        objective = Objective(
            tuple(
                Endpoint(PERMEABILITY, item.id, Desirability(item.column, "maximize", -7, -4))
                for item in ENDPOINTS
            )
        )
        result = scored(objective, BATCH)

        assert objective.problem() == ""
        for item in ENDPOINTS:
            assert np.isfinite(result.raw[item.column][:2]).all()
            assert np.isnan(result.raw[item.column][2:]).all()


class TestWhatIsRefused:
    """Every refusal is checked before a run starts: REINVENT aborts a whole campaign on a
    scorer that fails, so an endpoint that cannot be computed must never reach one."""

    def test_an_unknown_descriptor(self) -> None:
        assert "no descriptor called 'Vibes'" in an_objective(a_descriptor("Vibes")).problem()

    def test_a_text_descriptor(self) -> None:
        found = an_objective(a_descriptor("MURCKO")).problem()
        assert "is text" in found

    def test_a_descriptor_that_needs_a_conformer(self) -> None:
        found = an_objective(a_descriptor("NPR1")).problem()
        assert "3D conformer" in found

    def test_a_descriptor_that_needs_a_pka(self) -> None:
        found = an_objective(a_descriptor("CNS_MPO")).problem()
        assert "seconds a molecule" in found

    def test_an_unknown_alert_set(self) -> None:
        objective = an_objective(Endpoint(ALERTS, "VIBES", Desirability("Vibes")))
        assert "no alert set called 'VIBES'" in objective.problem()

    def test_an_unknown_permeability_model(self) -> None:
        objective = an_objective(Endpoint(PERMEABILITY, "pampa", Desirability("PAMPA")))
        assert "no permeability model called 'pampa'" in objective.problem()

    def test_a_model_file_that_is_not_there(self, tmp_path: Path) -> None:
        missing = tmp_path / "gone.csqm"
        objective = an_objective(Endpoint(MODEL, str(missing), Desirability("Potency")))
        assert "no model file at" in objective.problem()

    def test_a_file_that_is_not_a_model(self, tmp_path: Path) -> None:
        path = tmp_path / "notes.csqm"
        path.write_bytes(b"not an archive")
        objective = an_objective(Endpoint(MODEL, str(path), Desirability("Potency")))
        assert "could not be read" in objective.problem()

    def test_a_model_fitted_on_a_table_column(self, model_file: Path, tmp_path: Path) -> None:
        """A generated molecule has no table row, so a column feature has no value."""
        from chemsuite.qsar.model import load

        model = load(model_file)
        doctored = replace(
            model, names=("c:Measured LogD", *model.names[1:]), kept=np.array([0], dtype=np.int64)
        )
        path = tmp_path / "needs-a-column.csqm"
        doctored.save(path)
        objective = an_objective(Endpoint(MODEL, str(path), Desirability("Potency")))

        assert "'Measured LogD', which a generated molecule cannot have" in objective.problem()

    def test_an_objective_that_can_be_scored_has_no_problem(self, model_file: Path) -> None:
        objective = an_objective(
            a_descriptor("QED"),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS")),
            Endpoint(MODEL, str(model_file), Desirability("Potency")),
        )
        assert objective.problem() == ""
