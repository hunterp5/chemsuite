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

"""The machinery every package that ships a ``.csqm`` endpoint model shares.

What the prediction loop does with a blank cell, a bad structure and a cancel is measured
through each package's own door (``tests/permeability/test_predict.py``,
``tests/admet/test_predict.py``). What is measured here is the contract those doors rely on:
the pin check, the per-process cache, and that the loop asks the caller's *model_for* and
nothing else.
"""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.qsar import shipped


def an_endpoint(task: str = "regression") -> shipped.Endpoint:
    return shipped.Endpoint("x", "X", "X", task, "units", "x.csqm", "a tooltip")


# -- finding an endpoint ----------------------------------------------------------------------
def test_find_returns_the_endpoint_with_that_id() -> None:
    first, second = an_endpoint(), shipped.Endpoint("y", "Y", "Y", "regression", "", "y.csqm", "")
    assert shipped.find((first, second), "y", "test") is second


def test_find_names_what_it_searched_when_there_is_no_such_endpoint() -> None:
    with pytest.raises(KeyError, match="test"):
        shipped.find((an_endpoint(),), "nope", "test")


# -- the pin check ----------------------------------------------------------------------------
def test_an_unpinned_endpoint_says_which_script_to_rerun(tmp_path) -> None:
    said = shipped.mismatch(an_endpoint(), tmp_path / "x.csqm", None, "scripts/x/train.py")
    assert "no pin recorded" in said
    assert "scripts/x/train.py" in said


def test_a_missing_archive_is_reported_as_not_shipped(tmp_path) -> None:
    pin = shipped.Pin(1, "a" * 64)
    said = shipped.mismatch(an_endpoint(), tmp_path / "x.csqm", pin, "s")
    assert "not shipped" in said


def test_a_wrong_size_is_caught_before_the_digest_is_read(tmp_path) -> None:
    path = tmp_path / "x.csqm"
    path.write_bytes(b"0123456789")
    said = shipped.mismatch(an_endpoint(), path, shipped.Pin(4, "a" * 64), "s")
    assert "is 10 bytes, pinned at 4" in said


def test_a_wrong_digest_is_caught(tmp_path) -> None:
    path = tmp_path / "x.csqm"
    path.write_bytes(b"0123")
    said = shipped.mismatch(an_endpoint(), path, shipped.Pin(4, "a" * 64), "s")
    assert "hashes to" in said


def test_a_matching_file_is_no_mismatch(tmp_path) -> None:
    path = tmp_path / "x.csqm"
    path.write_bytes(b"0123")
    pin = shipped.Pin(4, shipped.digest(path))
    assert shipped.mismatch(an_endpoint(), path, pin, "s") == ""


def test_digest_reads_a_file_in_blocks_and_still_hashes_it_whole(tmp_path) -> None:
    import hashlib

    path = tmp_path / "big.bin"
    data = bytes(range(256)) * 9000  # larger than the 1 MiB block
    path.write_bytes(data)
    assert shipped.digest(path) == hashlib.sha256(data).hexdigest()


# -- loading ----------------------------------------------------------------------------------
def test_a_model_that_is_not_installed_names_itself_rather_than_guessing(tmp_path) -> None:
    with pytest.raises(FileNotFoundError, match="permeability"):
        shipped.model_once(tmp_path / "missing.csqm", "permeability")


# -- the loop asks the caller's loader --------------------------------------------------------
class FakeModel:
    """Enough of a model for the loop: a recipe the pool can be built from, and a prediction."""

    def __init__(self, task: str = "regression") -> None:
        self.recipe = None
        self.classes = None
        self.task = task
        self.asked = 0


def test_predict_uses_the_model_for_it_was_given(monkeypatch) -> None:
    endpoint = an_endpoint()
    model = FakeModel()
    asked: list[shipped.Endpoint] = []

    class Pool:
        x = np.zeros((2, 1))
        usable = np.array([True, True])

    said = shipped.Prediction(predicted=np.array([1.0, 2.0]))
    monkeypatch.setattr(shipped.features, "build", lambda *a, **k: Pool())
    monkeypatch.setattr(FakeModel, "predict", lambda self, pool: said, raising=False)

    def model_for(e):
        asked.append(e)
        return model

    results = shipped.predict(["CCO", "CCCO"], [endpoint], model_for=model_for)
    assert asked == [endpoint]
    assert results.per_endpoint["x"].predicted == [1.0, 2.0]


def test_forget_models_drops_the_cache(tmp_path, monkeypatch) -> None:
    path = tmp_path / "x.csqm"
    path.write_bytes(b"not a model")
    loaded: list[int] = []
    monkeypatch.setattr(shipped, "load", lambda p: loaded.append(1) or "model")
    assert shipped.model_once(path, "test") == "model"
    assert shipped.model_once(path, "test") == "model"
    assert len(loaded) == 1
    shipped.forget_models()
    assert shipped.model_once(path, "test") == "model"
    assert len(loaded) == 2


def test_an_archive_whose_task_is_not_the_endpoints_is_refused(monkeypatch) -> None:
    """An endpoint refitted from a regression to a classification is the case this catches.

    The pin checks size and SHA-256 only, so the *previous* archive passes it: nothing else
    notices, and the run used to die several layers down the table writer with a TypeError
    about an unsized object. The message has to name the fix instead.
    """

    class Pool:
        x = np.zeros((1, 1))
        usable = np.array([True])

    monkeypatch.setattr(shipped.features, "build", lambda *a, **k: Pool())
    endpoint = an_endpoint("classification")

    with pytest.raises(shipped.ModelError, match="is a regression but x is declared a class"):
        shipped.predict(["CCO"], [endpoint], model_for=lambda e: FakeModel("regression"))


def test_an_archive_matching_its_endpoints_task_is_let_through() -> None:
    """The guard is one string compare, so it must not reject the ordinary case."""
    shipped.task_mismatch(an_endpoint("regression"), FakeModel("regression"))
    shipped.task_mismatch(an_endpoint("classification"), FakeModel("classification"))
