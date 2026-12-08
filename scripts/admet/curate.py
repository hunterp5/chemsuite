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

"""Curate the pinned ADMET snapshot into one table per endpoint (docs/ADMET_PLAN.md).

    .venv/Scripts/python.exe scripts/admet/curate.py

Reads ``samples/admet/snapshot`` (see fetch.py) and writes beside it ``herg.csv``,
``herg_eval60.csv``, ``herg_eval70.csv`` and ``hlm_clint.csv``, each one row per distinct
compound. All of it is local test data and none of it is committed.

The standardization, the InChIKey deduplication and the "say what you threw away" reporting are
``scripts/permeability/curate.py``'s, for the reason given there: a feature has to mean the same
number the table's own descriptor columns would give. Two things are specific to these two
endpoints, and both are about censored measurements.

**Clearance is censored at the assay's floor, so it becomes a classification.** 31% of Biogen's
``LOG HLM_CLint`` rows sit exactly on 0.6757 — the lower limit of quantitation, i.e. the
compounds that did not turn over. Permeability's rule stops curation when more than 5% of a
regression target sits on a bound, and that rule is right: a censored column cannot be scored
honestly as a regression, and the engine has no Tobit loss. So this endpoint is thresholded at
the LOQ into **stable** (class 0) and **cleared** (class 1) rather than refused. :data:`LOQ`
is checked against the data's own minimum, so an upstream change to the assay floor stops
curation instead of quietly relabelling everything.

**hERG is censored in the middle, and that is kept.** A third of the pIC50 values sit on round
imputed numbers — 13.6% on exactly 5.0 ("IC50 > 10 uM"), 5.2% on 4.52 ("> 30 uM"), and a
cluster between 4.4 and 4.7 — because a compound that did not block is recorded as if it were
measured at the top concentration. These are not dropped: "did not block" is real information,
and dropping them would leave a model that has only ever seen blockers. They are **reported**,
here and in the plan, because they are what fixes where the shipped model's class boundary
goes: the endpoint is cut *strictly above* pIC50 5.0, so every one of these "did not block"
rows lands on the Clear side rather than being labelled a blocker. Unlike a floor pile-up they are
interior, so the bound rule does not fire; :func:`spikes` is what puts them on the record.

A plausibility window is applied to hERG (:data:`HERG_WINDOW`): the source carries a handful of
values from 0.02 to 12.0, which are an IC50 of a mole per litre and of a picomole per litre
respectively. 60 rows of 22,246 fall outside 3 to 10 and are dropped as unphysical.
"""

from __future__ import annotations

import argparse
import csv
import statistics
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from rdkit import Chem, rdBase

from chemsuite.analysis.standardize import Options, standardize

REPO = Path(__file__).resolve().parents[2]
SNAPSHOT = REPO / "samples" / "admet" / "snapshot"
CURATED = REPO / "samples" / "admet"

#: The preparation: no tautomer step and no protonation, so the structure stays the one a
#: chemist typed and a feature means what the table's own descriptor columns mean.
PREPARATION = Options(cleanup=True, strip_salts=True, neutralise=True)

#: A regression endpoint with more than this share of its rows sitting exactly on its lowest
#: or highest value is censored, not continuous, and curation stops.
BOUND_SHARE = 0.05

#: Biogen's HLM lower limit of quantitation, log10 mL/min/kg. Everything on it is "stable".
#: Checked against the data's own minimum: a different floor upstream stops curation.
LOQ = 0.675686709

#: pIC50 outside this is not a measurement of anything: 3.0 is an IC50 of 1 mM, 10.0 is 0.1 nM.
HERG_WINDOW = (3.0, 10.0)

#: A single repeated value holding more than this share of a regression target is reported
#: loudly. It does not stop curation: for hERG it is expected and accepted (see the docstring).
SPIKE_SHARE = 0.05


@dataclass(frozen=True)
class Endpoint:
    """One endpoint: where its values are, and what counts as agreement between two of them."""

    id: str
    title: str
    source: str
    smiles_column: str
    value_column: str
    task: str  # "regression" or "classification"
    unit: str
    #: two readings of one compound this far apart are averaged; further apart, neither is
    #: trusted. For a class label the only agreement is the same label.
    agreement: float
    citation: str
    #: values outside this are dropped as unphysical; None keeps every value
    window: tuple[float, float] | None = None
    #: a regression column turned into classes at this value: at or below it is class 0
    threshold: float | None = None
    #: what the two classes are called, for the report
    classes: tuple[str, str] = ("", "")
    #: extra files scored but never trained on: (suffix, file name)
    evals: tuple[tuple[str, str], ...] = ()


ENDPOINTS = (
    Endpoint(
        "herg",
        "hERG blockade",
        "herg/data_herg_dev.csv",
        "SMILES",
        "pIC50",
        "regression",
        "pIC50",
        # public hERG data is aggregated across patch clamp and binding assays, cell lines and
        # temperatures; a log unit is the scatter that mixing implies, not assay precision
        1.0,
        "Arab et al., J. Chem. Inf. Model. 2023 (CC BY 4.0), doi:10.1021/acs.jcim.3c01301",
        window=HERG_WINDOW,
        evals=(("eval60", "herg/eval_set_herg_60.csv"), ("eval70", "herg/eval_set_herg_70.csv")),
    ),
    Endpoint(
        "hlm_clint",
        "Human microsomal clearance",
        "biogen_adme_public_3521.csv",
        "SMILES",
        "LOG HLM_CLint (mL/min/kg)",
        "classification",
        "",
        # half a log of intrinsic clearance is within what the assay reproduces
        0.5,
        "Fang et al., J. Chem. Inf. Model. 2023, 63, 3263-3274 (MIT)",
        threshold=LOQ,
        classes=("stable", "cleared"),
    ),
)


@dataclass
class Compound:
    """One distinct compound and every reading of it for one endpoint."""

    smiles: str
    inchikey: str
    values: list[float] = field(default_factory=list)

    def settled(self, endpoint: Endpoint) -> tuple[float | None, bool]:
        """The value to train on, and whether its readings disagreed too much to use."""
        if not self.values:
            return None, False
        if max(self.values) - min(self.values) > endpoint.agreement:
            return None, True
        return statistics.fmean(self.values), False


@dataclass
class Report:
    """What curation changed, so the plan can state it rather than imply it."""

    read: int = 0
    no_value: int = 0
    unparsed: int = 0
    unstandardized: int = 0
    salts_stripped: int = 0
    merged: int = 0
    disagreed: int = 0
    out_of_window: int = 0
    also_trained: int = 0


def prepared(smiles: str, report: Report) -> tuple[str, str] | None:
    """*smiles* standardized, as (SMILES, InChIKey); None when it cannot be read or prepared."""
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            report.unparsed += 1
            return None
        outcome = standardize(mol, PREPARATION)
        if outcome.mol is None:
            report.unstandardized += 1
            return None
        try:
            # a few of these structures have an aromatic ring the InChI layer cannot kekulize;
            # RDKit's MolSanitizeException derives from ValueError
            named = Chem.MolToSmiles(outcome.mol), Chem.MolToInchiKey(outcome.mol)
        except (ValueError, RuntimeError):
            report.unstandardized += 1
            return None
        report.salts_stripped += bool(outcome.salts)
        return named


def read_source(path: Path, endpoint: Endpoint, report: Report) -> dict[str, Compound]:
    """Every usable row of *path*, folded into one entry per InChIKey."""
    delimiter = "\t" if path.suffix == ".tab" else ","
    compounds: dict[str, Compound] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter=delimiter):
            report.read += 1
            text = (row.get(endpoint.value_column) or "").strip()
            if not text:
                report.no_value += 1
                continue
            value = float(text)
            if endpoint.window is not None and not (
                endpoint.window[0] <= value <= endpoint.window[1]
            ):
                report.out_of_window += 1
                continue
            made = prepared(row.get(endpoint.smiles_column) or "", report)
            if made is None:
                continue
            smiles, key = made
            found = compounds.get(key)
            if found is None:
                found = compounds[key] = Compound(smiles, key)
            else:
                report.merged += 1
            found.values.append(value)
    return compounds


def spikes(values: list[float]) -> str:
    """The repeated single values a regression target piles up on, largest first.

    A pile-up in the middle of the range is how an imputed non-detect looks — "did not block,
    call it the top concentration" — and it is invisible to the bound check, so it is named.
    """
    counts = Counter(values)
    worst = [(value, count) for value, count in counts.most_common(6) if count / len(values) > 0.01]
    if not worst:
        return "no repeated value holds more than 1% of the rows"
    text = ", ".join(f"{value:g}: {count} ({count / len(values):.1%})" for value, count in worst)
    share = sum(count for _, count in worst) / len(values)
    return f"{text}  [{share:.0%} of rows on these {len(worst)} values]"


def distribution(values: list[float], endpoint: Endpoint) -> tuple[str, str]:
    """What the values look like, and the reason to stop if there is one."""
    if endpoint.task == "classification":
        counts = Counter(values)
        if set(counts) - {0.0, 1.0}:
            return "", f"{endpoint.id}: a class label that is not 0 or 1"
        named = dict(zip((0.0, 1.0), endpoint.classes, strict=True))
        share = ", ".join(
            f"{named[label]}: {count} ({count / len(values):.0%})"
            for label, count in sorted(counts.items())
        )
        return share, ""

    low, high = min(values), max(values)
    at_low = sum(1 for value in values if value == low)
    at_high = sum(1 for value in values if value == high)
    text = (
        f"min {low:.2f}  median {statistics.median(values):.2f}  max {high:.2f}  "
        f"mean {statistics.fmean(values):.2f}  at min {at_low}  at max {at_high}"
    )
    worst = max(at_low, at_high) / len(values)
    if worst > BOUND_SHARE:
        return text, (
            f"{endpoint.id}: {worst:.0%} of the values sit on one bound, so this endpoint is "
            f"censored rather than continuous and cannot be fitted as a regression as it is"
        )
    return text, ""


def classify(value: float, endpoint: Endpoint) -> float:
    """A censored regression value as a class: at or below the threshold is class 0."""
    assert endpoint.threshold is not None
    return 0.0 if value <= endpoint.threshold else 1.0


def write(
    path: Path,
    endpoint: Endpoint,
    compounds: list[Compound],
    report: Report,
    exclude: set[str],
) -> list[float]:
    """One row per compound, in InChIKey order; returns the values written.

    *exclude* holds InChIKeys to leave out: for an external set, the compounds that turned out
    to be in the training set after standardization.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    values: list[float] = []
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["smiles", "inchikey", endpoint.id])
        for compound in compounds:
            value, disagreed = compound.settled(endpoint)
            report.disagreed += disagreed
            if value is None:
                continue
            if compound.inchikey in exclude:
                report.also_trained += 1
                continue
            if endpoint.threshold is not None:
                value = classify(value, endpoint)
            writer.writerow([compound.smiles, compound.inchikey, f"{value:g}"])
            values.append(value)
    return values


def check_floor(raw: list[float], endpoint: Endpoint) -> str:
    """For a thresholded endpoint, that the data's floor is still the one we threshold at."""
    if endpoint.threshold is None:
        return ""
    low = min(raw)
    if abs(low - endpoint.threshold) > 1e-6:
        return (
            f"{endpoint.id}: the lowest value is {low:.6f} but the threshold is pinned at "
            f"{endpoint.threshold:.6f}. The assay floor upstream is not the one these classes "
            f"were defined against; settle that before relabelling anything."
        )
    return ""


def curate_one(
    endpoint: Endpoint, source: Path, path: Path, label: str, exclude: set[str] = frozenset()
) -> tuple[str, set[str]]:
    """Curate one file of one endpoint, printing what happened; returns (stop, InChIKeys)."""
    report = Report()
    compounds = read_source(source, endpoint, report)
    ordered = sorted(compounds.values(), key=lambda compound: compound.inchikey)
    raw = [value for compound in ordered for value in compound.values]
    values = write(path, endpoint, ordered, report, set(exclude))

    print(f"\n{endpoint.title}{label} ({endpoint.task}, {endpoint.unit or 'classes'})")
    print(f"  source   {source.name}")
    print(f"  cite     {endpoint.citation}")
    print(
        f"  read {report.read}, of which {report.no_value} had no value for this endpoint; "
        f"{report.unparsed} unparsed, {report.unstandardized} unstandardized, "
        f"{report.salts_stripped} salts stripped"
    )
    if endpoint.window is not None:
        print(
            f"  {report.out_of_window} dropped outside {endpoint.window[0]:g} to "
            f"{endpoint.window[1]:g} {endpoint.unit}"
        )
    print(f"  {report.merged} duplicates merged, {report.disagreed} dropped as disagreeing")
    if report.also_trained:
        print(f"  {report.also_trained} dropped as also in the training set after standardizing")
    if not values:
        return f"{endpoint.id}: nothing usable was curated", set()
    print(f"  {len(values)} compounds -> {path.name}")
    if endpoint.threshold is not None:
        print(f"  thresholded at {endpoint.threshold:.6f}: {distribution(values, endpoint)[0]}")
        stop = check_floor(raw, endpoint) or distribution(values, endpoint)[1]
        return stop, set(compound.inchikey for compound in ordered)

    text, stop = distribution(values, endpoint)
    print(f"  {text}")
    print(f"  repeated values: {spikes(values)}")
    return stop, set(compound.inchikey for compound in ordered)


def curate(endpoint: Endpoint, snapshot: Path, into: Path) -> str:
    """Curate an endpoint and any external sets it carries; returns a reason to stop, or ""."""
    stop, trained = curate_one(
        endpoint, snapshot / endpoint.source, into / f"{endpoint.id}.csv", ""
    )
    for suffix, name in endpoint.evals:
        # the overlap is only knowable after standardizing both sides: the source caps these
        # sets by Tanimoto against the training SMILES, but stripping a salt can land a
        # "different" compound on a training InChIKey. The training set wins; the external set
        # gives those rows up, or it is not measuring anything out of domain.
        more, _ = curate_one(
            endpoint,
            snapshot / name,
            into / f"{endpoint.id}_{suffix}.csv",
            f" - external set {suffix}",
            exclude=trained,
        )
        stop = stop or more
    return stop


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, default=SNAPSHOT, help="where fetch.py wrote")
    parser.add_argument("--into", type=Path, default=CURATED, help="where to write the tables")
    parser.add_argument("--only", action="append", default=[], help="an endpoint id; repeatable")
    arguments = parser.parse_args(argv[1:])

    chosen = [e for e in ENDPOINTS if not arguments.only or e.id in arguments.only]
    if not chosen:
        print(f"no such endpoint; try {', '.join(e.id for e in ENDPOINTS)}", file=sys.stderr)
        return 2

    stops = [stop for e in chosen if (stop := curate(e, arguments.snapshot, arguments.into))]
    if stops:
        print("\n" + "\n".join(stops), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
