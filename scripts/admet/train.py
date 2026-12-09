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

"""Fit the hERG and clearance models, one arm at a time, and write the ones to ship.

    .venv/Scripts/python.exe scripts/admet/train.py --arm plain
    .venv/Scripts/python.exe scripts/admet/train.py --arm pka --endpoint herg
    .venv/Scripts/python.exe scripts/admet/train.py --ship plain

Reads the CSVs ``curate.py`` wrote and fits through **chemsuite's own Auto QSAR engine** —
``qsar.features.build`` for the pool and ``qsar.fit.fit`` for the search — so the shipped model
is the same kind of object the Analyze ▸ QSAR tool produces and the app applies it with no
scikit-learn at run time. This is ``scripts/permeability/train.py`` with two endpoints of its
own; nothing here reimplements modelling.

Every number printed for the training set is the engine's own **out-of-fold** score
(``Fitted.scores``): what the model would have said about each training compound had it never
seen it, under the recipe's scaffold split.

**hERG also gets a real out-of-domain number.** Its source ships two external sets capped at
Tanimoto 0.6 and 0.7 against the training chemistry, which ``curate.py`` writes as
``herg_eval60.csv`` and ``herg_eval70.csv`` after removing anything that landed on a training
InChIKey. :func:`score_external` applies the fitted model to those and reports the same
metrics. That gap — out-of-fold against out-of-domain — is the figure worth reading: the
November 2026 natural-products benchmark found three commercial ADMET predictors correlating
r = 0.05-0.10 with measurement once they were off their training chemistry, and this is how we
find out whether ours does better.

**The three arms**, all on the same split and seed, so the only difference is the feature pool:

* ``plain`` — every descriptor that needs no conformer and no model, plus Morgan count
  fingerprints. The baseline.
* ``pka`` — ``plain`` plus the pKa-derived descriptors (``cLogD 7.4`` and friends). A hERG
  blocker is very often a basic amine whose charge at pH 7.4 is the point, so unlike the
  permeability work this arm has a mechanistic case. It costs a pKa model run per molecule, so
  it ships only if it beats ``plain`` by :data:`PKA_MARGIN`. **Slow: hours on 21,000 rows.**
* ``descriptors`` — ``plain`` without the fingerprint block, to see whether 2,048 sparse
  columns earn their width.

The ``shape`` arm is deliberately absent: permeability measured it and closed it
(PERMEABILITY_PLAN, last section), and nothing about these two endpoints reopens the question.

Each run writes ``<endpoint>.<arm>.<budget>.json`` beside the data so the arms can be run
separately, in any order, and compared later without refitting.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from chemsuite.descriptors.catalog import PKA_KEYS
from chemsuite.qsar import features
from chemsuite.qsar.fit import Fitted, fit, scaffold_groups
from chemsuite.qsar.metrics import classification_scores, regression_scores
from chemsuite.qsar.model import Model
from chemsuite.qsar.recipe import BUDGETS, Recipe, default_descriptors, default_fingerprints
from chemsuite.qsar.splits import as_groups

REPO = Path(__file__).resolve().parents[2]
CURATED = REPO / "samples" / "admet"
MODELS = REPO / "chemsuite" / "admet" / "data"

#: ``pka`` ships only if it beats ``plain`` by this much MAE (log units), the same margin
#: permeability used: below it, seconds per molecule buys nothing a chemist would notice.
PKA_MARGIN = 0.05

#: Each endpoint's task, its title, and the external sets to score it on.
ENDPOINTS = {
    "herg": ("classification", "hERG blockade", ("eval60", "eval70")),
    "hlm_clint": ("classification", "Human microsomal clearance", ()),
}

#: endpoint -> the value a classification cuts its curated column at, strictly above.
#:
#: Only hERG needs one: ``curate.py`` writes the measured pIC50, because that is the data, while
#: where to cut it is a modelling decision that belongs here. 5.0 is both the conventional
#: 10 µM liability line and the one place the cut is *forced*: 14.0% of the 21,313 values sit on
#: exactly 5.00, which in these sources means "IC50 above 10 µM" rather than a measurement of
#: 10 µM, so a strict ``> 5.0`` puts every censored non-blocker on the non-blocker side instead
#: of scattering it across the boundary. It splits 46.8% / 53.2%.
#:
#: Why hERG is a class at all, when the data is a number: the 21,313 values span only 0.872 log
#: units, barely above the 0.5 log that pooled hERG IC50 reproduces to between laboratories, so
#: a regression's error (RMSE 0.637 out of fold) sits close to the noise floor and no search
#: budget moves it. The regression ranked well — Spearman 0.669 out of fold, still 0.556 on
#: chemistry capped at Tanimoto 0.6 — but a 0.44 log MAE is a 2.8-fold error in IC50, which is
#: a number a chemist would be right to distrust. docs/ADMET_PLAN.md records both.
THRESHOLDS: dict[str, float] = {"herg": 5.0}

#: endpoint -> what to call each class, in the order its curated values sort.
#:
#: These names are written into the archive and land in the table verbatim, so leaving them to
#: be derived from the curated 0 and 1 would put a bare "0" in front of a chemist with nothing
#: anywhere to say which way round it is. A classification endpoint without an entry here is
#: refused rather than named after its numbers.
CLASS_NAMES: dict[str, tuple[str, ...]] = {
    "herg": ("Clear", "Blocker"),
    "hlm_clint": ("Stable", "Cleared"),
}


@dataclass(frozen=True)
class Arm:
    """One feature pool to try."""

    key: str
    #: extra catalog keys beyond the plain set
    extra: tuple[str, ...] = ()
    fingerprints: bool = True


def arms() -> dict[str, Arm]:
    return {
        "plain": Arm("plain"),
        "pka": Arm("pka", extra=tuple(sorted(PKA_KEYS))),
        "descriptors": Arm("descriptors", fingerprints=False),
    }


def recipe_for(endpoint: str, arm: Arm, seed: int, budget: str) -> Recipe:
    """The recipe for one arm. Everything but the feature pool is held fixed."""
    task, _title, _evals = ENDPOINTS[endpoint]
    return Recipe(
        task=task,
        target=endpoint,
        budget=budget,
        # the name of the column a *caller* reads structures from. A recipe will not validate
        # without one, and for a shipped model it is documentation only: the tool hands the
        # pool the structure column the user chose, not this name.
        structures="Structure",
        descriptors=default_descriptors() + arm.extra,
        fingerprints=default_fingerprints() if arm.fingerprints else (),
        split="scaffold",
        seed=seed,
    )


def read_curated(path: Path, endpoint: str) -> tuple[list[str], np.ndarray]:
    """The SMILES and the values from a curated CSV, in file order."""
    smiles: list[str] = []
    values: list[float] = []
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            smiles.append(row["smiles"])
            values.append(float(row[endpoint]))
    return smiles, np.asarray(values, dtype=np.float64)


def classes_for(
    endpoint: str, task: str, values: np.ndarray
) -> tuple[np.ndarray | None, np.ndarray]:
    """The class labels and the target the engine wants: indices for a classification."""
    if task != "classification":
        return None, values
    cut = THRESHOLDS.get(endpoint)
    if cut is not None:
        values = (values > cut).astype(np.float64)
    found = sorted(set(values.tolist()))
    names = CLASS_NAMES.get(endpoint)
    if names is None:
        raise SystemExit(f"{endpoint} is a classification with no CLASS_NAMES entry; add one")
    if len(names) != len(found):
        raise SystemExit(
            f"{endpoint} curated {len(found)} classes ({found}) but CLASS_NAMES gives "
            f"{len(names)} ({list(names)}); one of the two is out of date"
        )
    labels = np.array(names, dtype=np.str_)
    index = {value: i for i, value in enumerate(found)}
    return labels, np.array([index[value] for value in values.tolist()], dtype=np.float64)


def score_external(model: Model, endpoint: str, suffix: str, workers: int | None) -> dict:
    """The fitted model's scores on an external set it never saw.

    The pool is rebuilt from the **model's own** recipe, column for column, which is what
    ``qsar.shipped.predict`` does in the app: anything else would be scoring a different model.
    """
    path = CURATED / f"{endpoint}_{suffix}.csv"
    if not path.is_file():
        return {"set": suffix, "missing": str(path.name)}
    smiles, values = read_curated(path, endpoint)
    with ProcessPoolExecutor(max_workers=workers) as executor:
        pool = features.build(list(smiles), model.recipe, executor=executor)
    said = model.predict(pool.x)
    usable = pool.usable & np.isfinite(values)
    rows = np.flatnonzero(usable)
    if rows.size == 0:
        return {"set": suffix, "rows": 0}
    truth = values[rows]
    guess = np.asarray(said.predicted, dtype=np.float64)[rows]
    columns = None
    if said.scores is not None:
        columns = np.asarray(said.scores, dtype=np.float64).reshape(len(values), -1)[rows]
    record = {
        "set": suffix,
        "rows": int(rows.size),
        "unusable": int((~pool.usable).sum()),
        "scores": scored(endpoint, model, truth, guess, columns),
    }
    if said.inside is not None:
        keep = np.asarray(said.inside, dtype=np.bool_)[rows]
        record["in_domain"] = int(keep.sum())
        if keep.sum() >= 20:
            record["scores_in_domain"] = scored(
                endpoint,
                model,
                truth[keep],
                guess[keep],
                None if columns is None else columns[keep],
            )
    return record


def scored(
    endpoint: str,
    model: Model,
    truth: np.ndarray,
    guess: np.ndarray,
    columns: np.ndarray | None,
) -> dict[str, float]:
    """One external set's metrics, for whichever task the endpoint is.

    Every array is already cut down to the rows being scored. A classification's *truth* is the
    curated column put through :data:`THRESHOLDS`, the same cut the fit was given, and *columns*
    is the model's own per-class score: scoring a class model with regression metrics would
    compare a class index against a pIC50.
    """
    if model.task != "classification":
        return regression_scores(truth, guess)
    cut = THRESHOLDS.get(endpoint)
    wanted = (truth > cut).astype(np.float64) if cut is not None else truth
    classes = np.asarray(CLASS_NAMES[endpoint], dtype=np.str_)
    if columns is None:
        raise SystemExit(f"{endpoint}'s model gave no class scores to measure it by")
    return classification_scores(wanted, guess, columns, classes)


def run_arm(
    endpoint: str, arm: Arm, seed: int, workers: int | None, budget: str
) -> tuple[Fitted, dict]:
    """Fit one arm of one endpoint and come back with the fit and what to record."""
    task, title, _evals = ENDPOINTS[endpoint]
    smiles, values = read_curated(CURATED / f"{endpoint}.csv", endpoint)
    cells: list[bytes | str] = list(smiles)

    recipe = recipe_for(endpoint, arm, seed, budget)
    labels, y = classes_for(endpoint, task, values)
    started = time.monotonic()
    print(f"  building the pool ({len(recipe.descriptors)} descriptors)…", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as executor:
        pool = features.build(cells, recipe, executor=executor)
    usable = pool.usable & np.isfinite(y)
    print(
        f"  pool {pool.rows} x {pool.columns}, {int(usable.sum())} usable; searching…",
        flush=True,
    )
    fitted = fit(
        pool.x,
        pool.names,
        np.nan_to_num(y, nan=0.0),
        np.flatnonzero(usable),
        recipe,
        keys=features.keys_for(cells),
        classes=labels,
        groups=as_groups(scaffold_groups(features.mols_for(cells))),
        label=f"{title} ({arm.key})",
    )
    record = {
        "endpoint": endpoint,
        "arm": arm.key,
        "task": task,
        "seed": seed,
        "budget": budget,
        "rows": int(usable.sum()),
        "pool_columns": pool.columns,
        "features_kept": fitted.model.features,
        "candidate": fitted.model.candidate,
        "scores": fitted.scores,
        "minutes": round((time.monotonic() - started) / 60, 1),
    }
    return fitted, record


def report(record: dict) -> str:
    """One line per arm, with the metrics that matter for its task."""
    return (
        f"  {record['arm']:12s} {record['candidate']:22s} {metrics(record)}"
        f"  [{record['features_kept']}/{record['pool_columns']} features,"
        f" {record['rows']} rows, {record['minutes']} min]"
    )


#: task -> the metrics worth putting on one line, in the order they read best
SHOWN: dict[str, tuple[str, ...]] = {
    "regression": ("mae", "rmse", "r2"),
    "classification": ("roc_auc", "balanced_accuracy", "mcc"),
}


def shown(scores: dict, task: str) -> str:
    """The metrics of *scores* that *task* reports, formatted for one line."""
    return " ".join(f"{name} {scores[name]:.3f}" for name in SHOWN[task] if name in scores)


def metrics(record: dict) -> str:
    """The metrics line for a record's task."""
    return shown(record["scores"], record["task"])


def external_line(record: dict, task: str) -> str:
    """One line per external set, in *task*'s metrics.

    *task* is passed in rather than read from the record because an external record describes a
    set, not a fit: when hERG became a classification, a line that assumed regression metrics
    would have printed an empty one rather than failing.
    """
    if "scores" not in record:
        return f"    {record['set']:8s} not scored ({record.get('missing', 'no usable rows')})"
    text = f"    {record['set']:8s} {shown(record['scores'], task)}  [{record['rows']} rows"
    if "in_domain" in record:
        text += f", {record['in_domain']} in domain"
    if "scores_in_domain" in record:
        return text + "] in domain only: " + shown(record["scores_in_domain"], task)
    return text + "]"


def pin_line(endpoint: str, path: Path) -> str:
    """The line to paste into ``PINS`` in ``chemsuite/admet/models.py``.

    Printed rather than written: the pins live in Python source a reviewer reads, as the pKa
    weights' do, so updating one is a deliberate edit and never a side effect of a fit.
    """
    data = path.read_bytes()
    return (
        f'    "{endpoint}": Pin({len(data)}, '
        f'"{hashlib.sha256(data).hexdigest()}"),  # paste into models.PINS'
    )


def main(argv: list[str]) -> int:
    known = arms()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arm", action="append", default=[], choices=sorted(known))
    parser.add_argument("--endpoint", action="append", default=[], choices=sorted(ENDPOINTS))
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--workers", type=int, default=0, help="0 for the default pool size")
    parser.add_argument(
        "--budget",
        default="",
        choices=["", *sorted(BUDGETS)],
        help="how much search to spend; the default is quick to compare arms and standard to "
        "ship, because every arm of a comparison has to be given the same budget",
    )
    parser.add_argument(
        "--ship",
        default="",
        choices=sorted(known),
        help="write this arm's models into the package's data folder",
    )
    parser.add_argument(
        "--no-external",
        action="store_true",
        help="skip the external hERG sets, which cost a second pool each",
    )
    parser.add_argument("--into", type=Path, default=MODELS)
    arguments = parser.parse_args(argv[1:])

    asked = arguments.arm or ([arguments.ship] if arguments.ship else [])
    chosen_arms = [known[key] for key in asked]
    if not chosen_arms:
        print("choose at least one --arm, or --ship an arm", file=sys.stderr)
        return 2
    endpoints = arguments.endpoint or list(ENDPOINTS)
    workers = arguments.workers or None
    budget = arguments.budget or ("standard" if arguments.ship else "quick")

    for endpoint in endpoints:
        task, title, evals = ENDPOINTS[endpoint]
        print(f"\n{title} [{endpoint}], {budget} budget")
        for arm in chosen_arms:
            fitted, record = run_arm(endpoint, arm, arguments.seed, workers, budget)
            answer = CURATED / f"{endpoint}.{arm.key}.{budget}.json"
            answer.write_text(json.dumps(record, indent=2), encoding="utf-8")
            print(report(record))
            # The fit is hours on hERG and the external sets cost a second pool each, so both
            # the record and the archive are written before anything else can fail: a crash in
            # the scoring below then costs minutes to redo rather than the whole search.
            if arguments.ship == arm.key:
                arguments.into.mkdir(parents=True, exist_ok=True)
                path = fitted.model.save(arguments.into / f"{endpoint}")
                print(f"  shipped {path.name} ({path.stat().st_size / 1e6:.1f} MB)")
                print(pin_line(endpoint, path))
            if evals and not arguments.no_external:
                record["external"] = [
                    score_external(fitted.model, endpoint, suffix, workers) for suffix in evals
                ]
                answer.write_text(json.dumps(record, indent=2), encoding="utf-8")
                for external in record["external"]:
                    print(external_line(external, task))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
