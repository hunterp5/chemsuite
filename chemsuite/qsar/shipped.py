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

"""Applying a model chemsuite ships: the part every endpoint package shares.

:mod:`chemsuite.permeability` and :mod:`chemsuite.admet` both ship ``.csqm`` archives fitted by
this engine and apply them over a column of structures. Everything about doing that is the
same for both — the pin check, the one-model-per-process cache, and the chunked, cancellable
prediction loop — so it lives here once, and each package holds only its endpoint table, its
pins and its data folder.

The pieces, in the order a caller meets them:

* :class:`Endpoint` — what one shipped model predicts, and what to call its columns.
* :class:`Pin` — the size and SHA-256 a shipped archive must have. :func:`mismatch` is what a
  test calls for every endpoint; loading does not, because the file ships inside the package
  and a digest per prediction run would buy nothing a release check does not.
* :func:`model_once` — the archive read once per process. A ``.csqm`` is a plain ``.npz`` read
  with ``allow_pickle=False``, so opening one never runs code.
* :func:`predict` — the loop: chunks, progress after each one, and a
  :class:`~chemsuite.core.jobs.Cancelled` carrying the rows already finished.

**Why it predicts per chunk rather than building one pool.** The feature pool is a few thousand
columns wide, so a hundred thousand rows at once would be gigabytes. Each chunk is featurized,
predicted and reduced to the handful of numbers a column needs; the per-endpoint results are
stacked at the end into one :class:`~chemsuite.qsar.model.Prediction`, which is what
``tools/qsar/columns.py`` already knows how to write.

A row whose structure RDKit cannot read gets no prediction rather than a filled-in guess: the
pool marks it unusable and :meth:`EndpointResults.blank` puts NaN and an empty class set there.
A blank cell is not counted as a failure; an unreadable one is.

**The model lookup is passed in, not read from a global.** :func:`predict` takes *model_for*,
so each package keeps its own loader as a module attribute that its tests can replace, and so
nothing here has to know which package an endpoint came from.
"""

from __future__ import annotations

import hashlib
import threading
from collections.abc import Callable, Sequence
from concurrent.futures import Executor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.qsar import features
from chemsuite.qsar.apply import ModelError
from chemsuite.qsar.model import Model, Prediction, load

#: Every regression endpoint whose value is a base-10 logarithm, as its training data reports it.
LOG10 = "log10"

#: A structure cell: its RDKit blob, or its text when not parsed yet (None: blank).
Cell = bytes | str | None
#: Rows per chunk: enough that progress and a cancel stay prompt without being chatty, and
#: small enough that one chunk's feature pool stays a few megabytes.
CHUNK_ROWS = 200

Progress = Callable[[int, int], None]
#: How a package finds the loaded model for one of its endpoints.
ModelFor = Callable[["Endpoint"], Model]


@dataclass(frozen=True)
class Endpoint:
    """One shipped model: what it predicts, what to call it, and which archive holds it."""

    id: str
    #: what the dialog calls it
    title: str
    #: the prefix of every column written for it ("Caco-2 Papp Predicted", "… Low", …)
    column: str
    #: "regression" or "classification"
    task: str
    #: the units a chemist reads the number in; "" for a classification
    unit: str
    #: the ``.csqm`` file in the package's ``data/``
    file: str
    #: the tooltip: what the assay measures and how to read it. Dialogs show no helper text, so
    #: this is where an explanation is allowed to live.
    tip: str


@dataclass(frozen=True)
class Pin:
    """What a shipped archive must be: its size in bytes and its SHA-256."""

    size: int
    sha256: str


def find(endpoints: Sequence[Endpoint], endpoint_id: str, what: str) -> Endpoint:
    """The endpoint with this id, or a :class:`KeyError` naming *what* it was looked for in."""
    for endpoint in endpoints:
        if endpoint.id == endpoint_id:
            return endpoint
    raise KeyError(f"unknown {what} endpoint {endpoint_id!r}")


def digest(path: Path) -> str:
    """*path*'s SHA-256, read in blocks so a large file needs no more memory than a small one."""
    sha = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(1 << 20):
            sha.update(block)
    return sha.hexdigest()


def mismatch(endpoint: Endpoint, path: Path, pin: Pin | None, script: str) -> str:
    """Why the shipped archive is not the pinned one, or "" when it is.

    *script* is the training script to rerun with ``--ship``, named in the message because a
    missing pin is a release step that was skipped, not a bug.
    """
    if pin is None or not pin.sha256:
        return f"{endpoint.id}: no pin recorded; rerun {script} --ship"
    if not path.is_file():
        return f"{endpoint.id}: {path.name} is not shipped"
    size = path.stat().st_size
    if size != pin.size:
        return f"{endpoint.id}: {path.name} is {size} bytes, pinned at {pin.size}"
    found = digest(path)
    if found != pin.sha256:
        return f"{endpoint.id}: {path.name} hashes to {found}, pinned at {pin.sha256}"
    return ""


_lock = threading.Lock()
_models: dict[Path, Model] = {}


def model_once(path: Path, what: str) -> Model:
    """The model at *path*, read once per process; *what* names it if it is not installed."""
    with _lock:
        if path not in _models:
            if not path.is_file():
                raise FileNotFoundError(f"the {what} model {path.name} is not installed at {path}")
            _models[path] = load(path)
        return _models[path]


def forget_models() -> None:
    """Drop the per-process cache. For a test that replaces a shipped archive."""
    with _lock:
        _models.clear()


def is_blank(cell: Cell) -> bool:
    """A cell with nothing in it: no structure, and so not a failure to count."""
    return cell is None or (isinstance(cell, (bytes, str)) and not cell.strip())


@dataclass
class EndpointResults:
    """One endpoint's predictions, growing a chunk at a time."""

    endpoint: Endpoint
    predicted: list[float] = field(default_factory=list)
    low: list[float] = field(default_factory=list)
    high: list[float] = field(default_factory=list)
    distance: list[float] = field(default_factory=list)
    inside: list[bool] = field(default_factory=list)
    #: classification only: one score row per row, and the class set as a boolean row
    scores: list[np.ndarray] = field(default_factory=list)
    sets: list[np.ndarray] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.predicted)

    @property
    def classifying(self) -> bool:
        return self.endpoint.task == "classification"

    def blank(self, classes: int) -> None:
        """A row the model has nothing to say about."""
        self.predicted.append(np.nan)
        self.low.append(np.nan)
        self.high.append(np.nan)
        self.distance.append(np.nan)
        self.inside.append(False)
        if self.classifying:
            self.scores.append(np.full(classes, np.nan))
            self.sets.append(np.zeros(classes, dtype=np.bool_))

    def add(self, said: Prediction, row: int) -> None:
        """Row *row* of a chunk's prediction."""
        self.predicted.append(float(said.predicted[row]))
        self.low.append(np.nan if said.low is None else float(said.low[row]))
        self.high.append(np.nan if said.high is None else float(said.high[row]))
        self.distance.append(np.nan if said.distance is None else float(said.distance[row]))
        self.inside.append(bool(said.inside[row]) if said.inside is not None else False)
        if self.classifying:
            self.scores.append(
                np.array([]) if said.scores is None else np.asarray(said.scores[row])
            )
            self.sets.append(
                np.array([], dtype=np.bool_)
                if said.sets is None
                else np.asarray(said.sets[row], dtype=np.bool_)
            )

    def extend(self, other: EndpointResults) -> None:
        self.predicted.extend(other.predicted)
        self.low.extend(other.low)
        self.high.extend(other.high)
        self.distance.extend(other.distance)
        self.inside.extend(other.inside)
        self.scores.extend(other.scores)
        self.sets.extend(other.sets)

    def as_prediction(self) -> Prediction:
        """The rows so far as one :class:`Prediction`, which writes columns like any other."""
        numbers = np.asarray(self.predicted, dtype=np.float64)
        if self.classifying:
            return Prediction(
                predicted=np.nan_to_num(numbers, nan=-1.0).astype(np.int64),
                scores=np.vstack(self.scores) if self.scores else None,
                sets=np.vstack(self.sets) if self.sets else None,
                distance=np.asarray(self.distance, dtype=np.float64),
                inside=np.asarray(self.inside, dtype=np.bool_),
            )
        return Prediction(
            predicted=numbers,
            low=np.asarray(self.low, dtype=np.float64),
            high=np.asarray(self.high, dtype=np.float64),
            distance=np.asarray(self.distance, dtype=np.float64),
            inside=np.asarray(self.inside, dtype=np.bool_),
        )


@dataclass
class Results:
    """What a run produced: one :class:`EndpointResults` per endpoint, in the order asked for."""

    per_endpoint: dict[str, EndpointResults] = field(default_factory=dict)
    failed: int = 0

    @classmethod
    def empty(cls, endpoints: Sequence[Endpoint]) -> Results:
        return cls({e.id: EndpointResults(e) for e in endpoints})

    def __len__(self) -> int:
        return len(next(iter(self.per_endpoint.values()))) if self.per_endpoint else 0

    def extend(self, other: Results) -> None:
        for endpoint_id, results in other.per_endpoint.items():
            self.per_endpoint[endpoint_id].extend(results)
        self.failed += other.failed


def _classes(model: Model) -> int:
    return 0 if model.classes is None else int(model.classes.size)


def task_mismatch(endpoint: Endpoint, model: Model) -> None:
    """Refuse an archive whose task is not the one its endpoint declares.

    The endpoint table and the archive are edited in different places — the table in Python a
    reviewer reads, the archive by a training run that can take hours — so they can disagree,
    and an endpoint refitted from a regression to a classification is exactly when they do.
    Nothing downstream notices on its own: the pin checks only size and SHA-256, so an archive
    that is simply the *previous* model passes it, and from there
    :class:`EndpointResults` splits on ``endpoint.task`` while
    :meth:`~chemsuite.qsar.model.Model.predict` splits on the model's, which ends in an
    unreadable failure several layers down the table writer rather than a sentence naming the
    fix. One string compare per chunk is cheap enough to pay always.
    """
    if model.task != endpoint.task:
        raise ModelError(
            f"the {endpoint.id} archive is a {model.task} but {endpoint.id} is declared a "
            f"{endpoint.task}. The shipped archive is out of step with the endpoint table: "
            f"refit it with its training script's --ship and update its pin."
        )


def predict_chunk(
    cells: Sequence[Cell],
    endpoints: Sequence[Endpoint],
    *,
    model_for: ModelFor,
    executor: Executor | None = None,
) -> Results:
    """One chunk of cells, for each endpoint."""
    out = Results.empty(endpoints)
    counted = False
    for endpoint in endpoints:
        model = model_for(endpoint)
        task_mismatch(endpoint, model)
        results = out.per_endpoint[endpoint.id]
        pool = features.build(cells, model.recipe, executor=executor)
        said = model.predict(pool.x)
        classes = _classes(model)
        for row, cell in enumerate(cells):
            if pool.usable[row]:
                results.add(said, row)
                continue
            results.blank(classes)
            # one failure per row, however many endpoints could not read it
            if not counted and not is_blank(cell):
                out.failed += 1
        counted = True
    return out


def predict(
    cells: Sequence[Cell],
    endpoints: Sequence[Endpoint],
    *,
    model_for: ModelFor,
    executor: Executor | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
    chunk_rows: int = CHUNK_ROWS,
) -> Results:
    """Every chosen endpoint's prediction for each cell, in order.

    If *cancel* is set, raises :class:`Cancelled` whose ``partial`` holds the results for the
    rows finished so far (the first rows, in order), or None if none were.
    """
    endpoints = tuple(endpoints)
    results = Results.empty(endpoints)
    total = len(cells)
    for start in range(0, total, chunk_rows):
        if cancel is not None and cancel.cancelled:
            raise Cancelled(results if len(results) else None)
        results.extend(
            predict_chunk(
                cells[start : start + chunk_rows],
                endpoints,
                model_for=model_for,
                executor=executor,
            )
        )
        if progress is not None:
            progress(len(results), total)
    return results
