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
"""What a generative run is optimizing for: chemsuite's own endpoints, scored from SMILES.

An objective is an MPO profile whose properties are *computed* rather than read from a table: a
descriptor from the catalog, a saved ``.csqm`` model, a shipped permeability model, the count
of a structural-alert set — or one of **REINVENT's own scoring components**
(:mod:`chemsuite.generate.components`), which is the one kind this module never computes: it is
named in the run's config and answered in REINVENT's interpreter, so :attr:`Objective.local` is
what the scorer is asked for and :attr:`Objective.external` is what the config carries. Each
endpoint keeps a
:class:`chemsuite.analysis.mpo.Desirability` **unchanged**, so the number this module produces is
the number the table's MPO column produces for the same molecule, and a profile's rows convert
one for one.

REINVENT reads it through its ``ExternalProcess`` component, which runs
:mod:`chemsuite.generate.score` in chemsuite's own interpreter
(``docs/generate/phase2.md``). Two things about that shape the design:

- **Desirabilities are computed here, not there.** REINVENT's transform registry has no linear
  ramp — it is ``sigmoid``, ``reversesigmoid``, ``doublesigmoid``, the three steps,
  ``valuemapping`` and the two exponential decays — so the ``maximize`` and ``minimize`` curves a
  chemist reaches for first cannot be expressed in its config at all. Each endpoint therefore
  sends a desirability in [0, 1] and REINVENT's scoring block holds only the weights and the mean.
- **An endpoint that costs seconds a molecule is refused**, not offered slowly: the scorer runs
  once per reinforcement-learning step, so :func:`Objective.problem` turns down the pKa-backed
  descriptors, the 3D-shape ones (a generated SMILES has no conformer) and any model that needs a
  table column a generated molecule cannot have.

Nothing heavy is imported at module level: the scorer pays this module's import cost on every
step of a run.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from chemsuite.analysis.mpo import COMBINE, Desirability, MpoProfile

if TYPE_CHECKING:  # the scorer pays for every import, so the model is only a name here
    from chemsuite.qsar.model import Model
    from chemsuite.qsar.recipe import Recipe

FORMAT = "chemsuite-objective"
VERSION = 1

#: a descriptor from :data:`chemsuite.descriptors.catalog.CATALOG`, by key
DESCRIPTOR = "descriptor"
#: a ``.csqm`` model saved by :mod:`chemsuite.qsar`, by path
MODEL = "model"
#: one of the shipped :mod:`chemsuite.permeability` models, by endpoint id
PERMEABILITY = "permeability"
#: how many alerts of one :data:`chemsuite.descriptors.alerts.ALERT_SETS` set a molecule hits
ALERTS = "alerts"
#: one of REINVENT's own scoring components (:mod:`chemsuite.generate.components`), computed in
#: REINVENT's interpreter rather than this one
REINVENT = "reinvent"
KINDS = (DESCRIPTOR, MODEL, PERMEABILITY, ALERTS, REINVENT)
#: the kinds chemsuite computes itself, through its scorer
LOCAL_KINDS = (DESCRIPTOR, MODEL, PERMEABILITY, ALERTS)

#: what a title looks like for each kind, for a dialog and for error messages
KIND_TITLES = {
    DESCRIPTOR: "descriptor",
    MODEL: "model",
    PERMEABILITY: "permeability model",
    ALERTS: "alert set",
    REINVENT: "REINVENT component",
}


class ObjectiveError(ValueError):
    """An objective that cannot be read or cannot be scored."""


@dataclass(frozen=True)
class Endpoint:
    """One property a run is scored on: how to compute it, and how desirable each value is.

    The desirability's ``column`` is the endpoint's name: the payload property REINVENT asks for
    and the column that name becomes in the run's summary CSV.
    """

    kind: str
    key: str
    desirability: Desirability
    #: what the chemist filled in for a :data:`REINVENT` component that asks for something — a
    #: SMARTS, or reference structures. Empty for every other kind.
    param: str = ""

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ObjectiveError(f"unknown endpoint kind: {self.kind!r}")
        if not str(self.key).strip():
            raise ObjectiveError(f"a {KIND_TITLES[self.kind]} endpoint needs something to compute")
        if not self.name.strip():
            raise ObjectiveError("an endpoint needs a name")

    @property
    def name(self) -> str:
        return self.desirability.column

    @property
    def local(self) -> bool:
        """Whether chemsuite's own scorer computes this one."""
        return self.kind in LOCAL_KINDS

    def to_json(self) -> dict:
        out = {"kind": self.kind, "key": self.key, "desirability": asdict(self.desirability)}
        if self.param:
            out["param"] = self.param
        return out

    @classmethod
    def from_json(cls, raw: object) -> Endpoint:
        if not isinstance(raw, dict):
            raise ObjectiveError("an endpoint is an object")
        fields = Desirability.__dataclass_fields__
        said = raw.get("desirability")
        if not isinstance(said, dict):
            raise ObjectiveError("an endpoint needs a desirability")
        try:
            curve = Desirability(**{k: v for k, v in said.items() if k in fields})
        except (TypeError, ValueError) as err:
            raise ObjectiveError(f"an endpoint's desirability is not valid: {err}") from err
        return cls(
            str(raw.get("kind", "")),
            str(raw.get("key", "")),
            curve,
            str(raw.get("param") or ""),
        )


@dataclass(frozen=True)
class Objective:
    """Every endpoint a run is scored on, and how they combine."""

    endpoints: tuple[Endpoint, ...]
    #: how REINVENT's scoring block aggregates them (:data:`chemsuite.analysis.mpo.COMBINE`)
    method: str = "geometric"

    def __post_init__(self) -> None:
        if not self.endpoints:
            raise ObjectiveError("an objective needs at least one endpoint")
        if self.method not in COMBINE:
            raise ObjectiveError(f"unknown combine method: {self.method!r}")
        names = [item.name for item in self.endpoints]
        repeated = sorted({name for name in names if names.count(name) > 1})
        if repeated:
            raise ObjectiveError(f"two endpoints are both called {repeated[0]!r}")

    @property
    def names(self) -> tuple[str, ...]:
        return tuple(item.name for item in self.endpoints)

    @property
    def local(self) -> tuple[Endpoint, ...]:
        """The endpoints chemsuite's own scorer computes, which is what its payload holds."""
        return tuple(item for item in self.endpoints if item.local)

    @property
    def local_names(self) -> tuple[str, ...]:
        return tuple(item.name for item in self.local)

    @property
    def external(self) -> tuple[Endpoint, ...]:
        """The endpoints REINVENT computes with its own components."""
        return tuple(item for item in self.endpoints if not item.local)

    def by_component(self) -> dict[str, list[Endpoint]]:
        """REINVENT's endpoints grouped by the component that computes them, in order.

        Two endpoints of one component share one block in the config: that is how REINVENT reads
        a component's parameters, collecting them into a list with one entry per endpoint.
        """
        from .components import by_key

        out: dict[str, list[Endpoint]] = {}
        for item in self.external:
            found = by_key(item.key)
            out.setdefault(found.name if found else item.key, []).append(item)
        return out

    def as_profile(self) -> MpoProfile:
        """The same scoring as an MPO profile, which is what the table applies.

        The objective and the table column are the same arithmetic on the same curves; the only
        difference is where the values came from. REINVENT's own components are left out: the
        table has no column for a number only REINVENT computes.
        """
        return MpoProfile(tuple(item.desirability for item in self.local), self.method)

    def problem(self, generator: str = "") -> str:
        """Why this objective cannot score a generated molecule, or ``""``.

        Checked before a run starts, and only here: REINVENT aborts a whole campaign on a scorer
        that fails, so an endpoint that cannot be computed must never reach one. *generator* is
        the one the campaign will run, which some of REINVENT's own components need: they score
        a fragment only Linker invents.
        """
        for item in self.endpoints:
            found = _endpoint_problem(item, generator)
            if found:
                return found
        return ""

    def to_json(self) -> str:
        return json.dumps(
            {
                "format": FORMAT,
                "version": VERSION,
                "method": self.method,
                "endpoints": [item.to_json() for item in self.endpoints],
            },
            indent=2,
        )

    @classmethod
    def from_json(cls, text: str) -> Objective:
        try:
            data = json.loads(text)
        except json.JSONDecodeError as err:
            raise ObjectiveError(f"not a valid objective: {err}") from err
        if not isinstance(data, dict) or data.get("format") != FORMAT:
            raise ObjectiveError("not a chemsuite objective")
        raw = data.get("endpoints")
        if not isinstance(raw, list):
            raise ObjectiveError("an objective needs a list of endpoints")
        method = data.get("method")
        return cls(
            tuple(Endpoint.from_json(item) for item in raw),
            method if method in COMBINE else "geometric",
        )


@dataclass(frozen=True)
class Scored:
    """A batch's desirabilities, and the raw values behind them.

    Both are keyed by endpoint name and hold one value per molecule, in the order asked for. A
    molecule RDKit could not read, or one an endpoint has nothing to say about, is NaN here; the
    scorer is what turns that into a number REINVENT can use.
    """

    raw: dict[str, np.ndarray]
    desirability: dict[str, np.ndarray]


# -- computing ---------------------------------------------------------------------------------


def values(objective: Objective, smiles: Sequence[str]) -> dict[str, np.ndarray]:
    """Each endpoint's raw value per molecule, keyed by endpoint name.

    Endpoints of a kind are computed together, so a batch's molecules are parsed once for every
    descriptor rather than once for each.
    """
    wanted = objective.local  # REINVENT computes the rest in its own interpreter
    cells = [str(text) for text in smiles]
    if not cells:
        return {item.name: np.zeros(0, dtype=np.float64) for item in wanted}
    grouped: dict[str, list[Endpoint]] = {}
    for item in wanted:
        grouped.setdefault(item.kind, []).append(item)
    out: dict[str, np.ndarray] = {}
    for kind, items in grouped.items():
        out.update(_BY_KIND[kind](items, cells))
    return {item.name: out[item.name] for item in wanted}


def scored(objective: Objective, smiles: Sequence[str]) -> Scored:
    """The batch's raw values and the desirability of each, the table's own curves applied."""
    raw = values(objective, smiles)
    curves = {item.name: item.desirability.score(raw[item.name]) for item in objective.local}
    return Scored(raw, curves)


def _unique_keys(items: Sequence[Endpoint]) -> tuple[str, ...]:
    """The keys to compute, each once, in the order they are first asked for."""
    return tuple(dict.fromkeys(item.key for item in items))


def _descriptor_values(items: Sequence[Endpoint], cells: list[str]) -> dict[str, np.ndarray]:
    from chemsuite.descriptors.compute import compute_chunk

    found = compute_chunk((_unique_keys(items), cells))
    return {item.name: np.asarray(found[item.key], dtype=np.float64) for item in items}


def _alert_values(items: Sequence[Endpoint], cells: list[str]) -> dict[str, np.ndarray]:
    from chemsuite.descriptors.alerts import match_chunk

    found = match_chunk((_unique_keys(items), cells))
    return {
        item.name: np.array(
            [np.nan if hits is None else float(len(hits)) for hits in found[item.key]],
            dtype=np.float64,
        )
        for item in items
    }


def _permeability_values(items: Sequence[Endpoint], cells: list[str]) -> dict[str, np.ndarray]:
    from chemsuite.permeability import by_id
    from chemsuite.permeability.predict import predict_chunk

    results = predict_chunk(cells, [by_id(key) for key in _unique_keys(items)])
    return {
        item.name: np.asarray(results.per_endpoint[item.key].predicted, dtype=np.float64)
        for item in items
    }


def _model_values(items: Sequence[Endpoint], cells: list[str]) -> dict[str, np.ndarray]:
    from chemsuite.qsar import features

    out: dict[str, np.ndarray] = {}
    for item in items:
        model = _loaded(item.key)
        pool = features.build(cells, model.recipe, columns=_blank_columns(model.recipe, len(cells)))
        said = model.predict(pool.x)
        if model.task == "regression":
            numbers = np.asarray(said.predicted, dtype=np.float64)
        else:
            # The score for the last class: a probability, or the margin for a model whose link
            # is a decision function. Either ranks a molecule; a class index would not.
            numbers = np.asarray(said.scores, dtype=np.float64)[:, -1]
        out[item.name] = np.where(pool.usable, numbers, np.nan)
    return out


_BY_KIND = {
    DESCRIPTOR: _descriptor_values,
    ALERTS: _alert_values,
    PERMEABILITY: _permeability_values,
    MODEL: _model_values,
}

_models: dict[str, Model] = {}


def _loaded(path: str) -> Model:
    """The model saved at *path*, read once per process.

    A batch is scored in a process of its own, so this only spares a second endpoint on the same
    file; the loading cost itself is paid once a step and measured in ``docs/generate/phase2.md``.
    """
    from chemsuite.qsar.model import load

    key = str(Path(path))
    if key not in _models:
        _models[key] = load(Path(path))
    return _models[key]


def _blank_columns(recipe: Recipe, rows: int) -> dict[str, np.ndarray]:
    """The table columns a recipe names, all missing.

    A generated molecule is in no table, so a column feature has no value. Only a column the fit
    *kept* actually matters, and :func:`Objective.problem` refuses a model that kept one; the
    rest are passed as NaN so the pool can still be built.
    """
    return {name: np.full(rows, np.nan, dtype=np.float64) for name in recipe.columns}


# -- what can be scored, for a dialog's lists ---------------------------------------------------


def descriptor_choices() -> list[tuple[str, str]]:
    """Every descriptor a run can be scored on, as (key, title), in the catalog's order.

    The dialog offers only these, so :func:`Objective.problem`'s refusals are a last resort
    rather than the normal way to learn that a descriptor is too slow or needs a conformer.
    """
    from chemsuite.descriptors.catalog import CATALOG

    return [(key, item.title) for key, item in CATALOG.items() if not _descriptor_problem(key)]


def alert_choices() -> list[tuple[str, str]]:
    """The structural-alert sets, as (key, title)."""
    from chemsuite.descriptors.alerts import ALERT_SETS

    return [(key, item.title) for key, item in ALERT_SETS.items()]


def permeability_choices() -> list[tuple[str, str]]:
    """The permeability models that are installed, as (id, title)."""
    from chemsuite.permeability import ENDPOINTS
    from chemsuite.permeability.models import installed

    return [(item.id, item.title) for item in ENDPOINTS if installed(item)]


def choices_for(kind: str, generator: str = "") -> list[tuple[str, str]]:
    """What a kind of endpoint can be computed from, as (key, title); a model is a file."""
    if kind == DESCRIPTOR:
        return descriptor_choices()
    if kind == ALERTS:
        return alert_choices()
    if kind == PERMEABILITY:
        return permeability_choices()
    if kind == REINVENT:
        from .components import component_choices

        return component_choices(generator)
    return []


# -- what cannot be scored ---------------------------------------------------------------------


def _endpoint_problem(item: Endpoint, generator: str = "") -> str:
    if item.kind == REINVENT:
        from .components import component_problem
        from .scoring import transform_problem

        said = component_problem(item.key, item.param, generator)
        return said or transform_problem(item.desirability)
    if item.kind == DESCRIPTOR:
        return _descriptor_problem(item.key)
    if item.kind == ALERTS:
        from chemsuite.descriptors.alerts import ALERT_SETS

        return "" if item.key in ALERT_SETS else f"There is no alert set called {item.key!r}."
    if item.kind == PERMEABILITY:
        return _permeability_problem(item.key)
    return _model_problem(item.key)


def _descriptor_problem(key: str) -> str:
    from chemsuite.descriptors.catalog import CATALOG, PKA_KEYS, SHAPE_GROUP

    found = CATALOG.get(key)
    if found is None:
        return f"There is no descriptor called {key!r}."
    if found.is_text:
        return f"{found.title} is text, so there is nothing to score."
    if found.group == SHAPE_GROUP:
        return f"{found.title} needs a 3D conformer, which a generated molecule has none of."
    if key in PKA_KEYS:
        return (
            f"{found.title} needs a pKa prediction, which takes seconds a molecule — too slow "
            "to score every step of a run."
        )
    return ""


def _permeability_problem(key: str) -> str:
    from chemsuite.permeability import by_id
    from chemsuite.permeability.models import installed

    try:
        found = by_id(key)
    except KeyError:
        return f"There is no permeability model called {key!r}."
    if not installed(found):
        return f"The {found.title} model is not installed."
    return ""


def _model_problem(key: str) -> str:
    from chemsuite.qsar.apply import ModelError

    path = Path(key)
    if not path.is_file():
        return f"There is no model file at {path}."
    try:
        model = _loaded(key)
    except (ModelError, OSError, ValueError) as err:
        return f"{path.name} could not be read: {err}"
    wanted = sorted({name[2:] for name in model.kept_names() if name.startswith("c:")})
    if wanted:
        return (
            f"{model.title} is fitted on the column {wanted[0]!r}, which a generated molecule "
            "cannot have."
        )
    if model.task != "regression" and model.classes is not None and model.classes.size != 2:
        return f"{model.title} predicts {model.classes.size} classes, which has no one score."
    return ""
