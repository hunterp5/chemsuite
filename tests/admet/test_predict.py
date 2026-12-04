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

"""The ADMET door onto the shared prediction loop.

These tests fit their own small model rather than reading the shipped archives, so they
measure the door and not the models — the shipped archives are checked by ``test_models.py``
and what they predict is pinned by ``test_golden.py``. The loop's own contract lives in
``tests/qsar/test_shipped.py``; what matters here is that ``predict_admet`` reaches it with
*this* package's loader, and that a classification endpoint — which is what clearance is —
comes back with class sets rather than a number.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from chemsuite.admet import Endpoint
from chemsuite.admet import predict as driver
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

DESCRIPTORS = ("MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors", "RingCount")


def a_model(task: str = "regression"):
    """A small model whose recipe reads structures, so the driver can build its own pool."""
    from chemsuite.qsar import features

    recipe = Recipe(
        task=task,
        target="y",
        structures="Structure",
        descriptors=DESCRIPTORS,
        split="random",
        budget="quick",
        max_features=len(DESCRIPTORS),
        seed=0,
        # the driver does not care which estimator won, so the search is cut to the two
        # cheapest candidates per task: a boosted ensemble here would cost minutes
        without=("hgb", "rf", "mlp", "knn", "pls", "svr", "svc"),
    )
    pool = features.build(SMILES, recipe)
    rng = np.random.default_rng(0)
    raw = pool.x[:, 1] - 0.01 * pool.x[:, 2] + rng.normal(scale=0.1, size=pool.rows)
    classes = None
    y = raw
    if task == "classification":
        y = (raw > np.median(raw)).astype(np.float64)
        classes = np.array(["stable", "cleared"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fitted = fit(
            pool.x,
            pool.names,
            y,
            np.arange(pool.rows),
            recipe,
            keys=[f"KEY{i:04d}" for i in range(pool.rows)],
            classes=classes,
        )
    return fitted.model


@pytest.fixture(scope="module")
def regression_model():
    return a_model("regression")


@pytest.fixture(scope="module")
def classification_model():
    return a_model("classification")


def an_endpoint(task: str = "regression") -> Endpoint:
    return Endpoint("test", "Test endpoint", "Test", task, "units", "test.csqm", "a tooltip")


@pytest.fixture
def one_model(monkeypatch):
    """Point the driver's loader at whichever model the test asks for."""

    def use(model):
        monkeypatch.setattr(driver, "shipped_model", lambda _endpoint: model)

    return use


def test_it_predicts_a_number_for_every_row(one_model, regression_model) -> None:
    one_model(regression_model)
    results = driver.predict_admet(SMILES[:8], [an_endpoint()])
    said = results.per_endpoint["test"]
    assert len(said) == 8
    assert np.isfinite(said.predicted).all()
    assert results.failed == 0


def test_a_blank_cell_is_left_blank_and_is_not_a_failure(one_model, regression_model) -> None:
    one_model(regression_model)
    results = driver.predict_admet(["CCO", "", None, "   "], [an_endpoint()])
    said = results.per_endpoint["test"]
    assert np.isfinite(said.predicted[0])
    assert np.isnan(said.predicted[1:]).all()
    assert results.failed == 0


def test_a_structure_that_cannot_be_read_is_a_failure(one_model, regression_model) -> None:
    one_model(regression_model)
    results = driver.predict_admet(["CCO", "not a structure", "CCCO"], [an_endpoint()])
    assert results.failed == 1
    assert np.isnan(results.per_endpoint["test"].predicted[1])


def test_a_cancel_keeps_the_rows_already_finished(one_model, regression_model, monkeypatch) -> None:
    from chemsuite.core.jobs import Cancelled

    one_model(regression_model)
    monkeypatch.setattr(driver, "CHUNK_ROWS", 4)

    class StopsAfterTwoChunks:
        def __init__(self) -> None:
            self.seen = 0

        @property
        def cancelled(self) -> bool:
            self.seen += 1
            return self.seen > 2

    with pytest.raises(Cancelled) as stopped:
        driver.predict_admet(SMILES[:20], [an_endpoint()], cancel=StopsAfterTwoChunks())
    partial = stopped.value.partial
    assert partial is not None
    assert len(partial) == 8  # two chunks of four


def test_a_classification_endpoint_comes_back_with_class_sets(
    one_model, classification_model
) -> None:
    """What clearance is: a label and a conformal class set, not a number with an interval."""
    one_model(classification_model)
    endpoint = an_endpoint("classification")
    results = driver.predict_admet(["CCO", "", "CCCCO"], [endpoint])
    said = results.per_endpoint[endpoint.id]
    assert said.classifying
    assert len(said.scores) == 3
    assert len(said.sets) == 3
    prediction = said.as_prediction()
    assert prediction.sets is not None
    assert prediction.sets.shape == (3, 2)
    # the blank row says nothing about either class
    assert not prediction.sets[1].any()


def test_every_endpoint_asked_for_gets_its_own_results(one_model, regression_model) -> None:
    one_model(regression_model)
    other = Endpoint("other", "Other", "Other", "regression", "u", "o.csqm", "t")
    endpoints = [an_endpoint(), other]
    results = driver.predict_admet(SMILES[:5], endpoints)
    assert sorted(results.per_endpoint) == ["other", "test"]
    assert len(results.per_endpoint["other"]) == 5
