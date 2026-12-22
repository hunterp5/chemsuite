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
"""Annotate F4: the class A GPCR benchmark (docs/FAMILY_PLAN.md, docs/families/f4-review.md).

Data in ``samples/families/`` (never committed): Pfam's 7tm_1 seed (CC0) and its members' full
sequences, UniProt's reviewed human proteins (CC BY 4.0), and GPCRdb's residue tables of the
human class A receptors (CC BY 4.0)::

    python scripts/review/gpcr_bench.py fetch
    python scripts/review/gpcr_bench.py score --tune   # while anything is still changed
    python scripts/review/gpcr_bench.py score          # once, with everything frozen
    python scripts/review/gpcr_bench.py membership     # its threshold is never tuned on it

**Correspondence** is scored residue by residue against GPCRdb's *sequence-based*
Ballesteros–Weinstein numbers (the ``3.50`` of ``3.50x50``; the part after the ``x`` corrects
for bulges seen in structures, which a sequence cannot show). Receptors are split into halves by
a hash of their name (``families_bench.half``); members of the Pfam seed are scored apart.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.parse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from families_bench import (
    HUMAN,
    INTERPRO,
    ROOT,
    UNIPROT,
    cached,
    clan_of,
    half,
    read_fasta,
    seed_members,
)

SEED = "PF00001"
CLAN = "CL0192"  # Pfam's GPCR_A clan: classes B, C and F, olfactory and taste receptors
GPCRDB = "https://gpcrdb.org/services/{}/"
CLASS_A = "Class A (Rhodopsin)"
CLASSES = {
    "gpcr_a": CLASS_A,
    "gpcr_b1": "Class B1 (Secretin)",
    "gpcr_b2": "Class B2 (Adhesion)",
    "gpcr_c": "Class C (Glutamate)",
}
CLASS_F = "Class F (Frizzled)"
SMALL = ("gpcr_b1", "gpcr_b2", "gpcr_c")  # too few receptors for a held-out half (F7)
FOLDS = 5
MULTIPASS = "KW-1133"  # transmembrane helix
WORKERS = 4
BUCKETS = ("tune", "test", "seed")
#: the landmarks gated apart, by generic number
ANCHORS = {
    "x.50 of TM1-7": ("1.50", "2.50", "3.50", "4.50", "5.50", "6.50", "7.50"),
    "DRY": ("3.49", "3.50", "3.51"),
    "CWxP": ("6.47", "6.48", "6.49", "6.50"),
    "NPxxY": ("7.49", "7.50", "7.51", "7.52", "7.53"),
    "PIF": ("3.40", "5.50", "6.44"),
}


def fetch() -> None:
    cached(ROOT / "seeds" / f"{SEED}.sto", INTERPRO.format(SEED))
    border = " OR ".join(f"xref:pfam-{pf}" for pf in clan_of(CLAN) if pf != SEED)
    queries = {
        "positives": f"xref:pfam-{SEED} AND {HUMAN}",
        "borderline": f"({border}) AND NOT xref:pfam-{SEED} AND {HUMAN}",
        "negatives": f"keyword:{MULTIPASS} AND NOT keyword:KW-0297 AND NOT xref:pfam-{SEED} "
                     f"AND NOT ({border}) AND {HUMAN}",
    }  # fmt: skip
    for name, query in queries.items():
        cached(ROOT / "gpcr" / f"{name}.fasta", UNIPROT.format(urllib.parse.quote(query)))
    cached(ROOT / "uniprot" / "P07550.fasta", "https://rest.uniprot.org/uniprotkb/P07550.fasta")
    listed = json.loads(cached(ROOT / "gpcr" / "receptors.json", GPCRDB.format("receptorlist")))
    names = [r["entry_name"] for r in listed
             if r["species"] == "Homo sapiens"
             and r["receptor_class"] in (*CLASSES.values(), CLASS_F)]  # fmt: skip

    def one(name: str) -> str:
        try:
            cached(residue_file(name), GPCRDB.format(f"residues/{name}"), 0.2)
        except OSError as err:
            return f"{name}: {err}"
        return ""

    with ThreadPoolExecutor(4) as pool:
        failed = [line for line in pool.map(one, names) if line]
    print(f"{len(names) - len(failed)} of {len(names)} receptors", *failed, sep="\n")


def residue_file(name: str) -> Path:
    return ROOT / "gpcr" / "residues" / f"{name}.json"


def truth(name: str) -> tuple[str, list[str]]:
    """GPCRdb's sequence of a receptor and each residue's Ballesteros–Weinstein number."""
    rows = json.loads(residue_file(name).read_text(encoding="utf-8"))
    letters = "".join(r["amino_acid"] for r in rows)
    labels = []
    for r in rows:
        number = r["display_generic_number"] or ""
        helix = number.split(".")[0]
        # helices only: GPCRdb also numbers loops, which this does not
        # (12.50, 34.50, 45.50) and the adhesion receptors' GAIN domain (B.S1.50)
        labels.append(number.split("x")[0] if len(helix) == 1 and helix.isdigit() else "")
    return letters, labels


def human(receptor_class: str) -> list[dict]:
    listed = json.loads((ROOT / "gpcr" / "receptors.json").read_text(encoding="utf-8"))
    mine = [r for r in listed if r["receptor_class"] == receptor_class]
    return [r for r in mine if r["species"] == "Homo sapiens"]


def human_class_a() -> list[dict]:
    return human(CLASS_A)


def bucket_of(receptor: dict, seeds: set[str]) -> str:
    return "seed" if receptor["accession"] in seeds else half(receptor["entry_name"])


def training(key: str = "gpcr_a") -> list[str]:
    """The receptors ``scripts/build_families.py`` builds the profile from: all but the test
    half of class A, and all of the classes measured by cross-validation (``gpcr_cv.py``)."""
    if key in SMALL:
        return [r["entry_name"] for r in human(CLASSES[key])]
    seeds = seed_members(SEED)
    return [r["entry_name"] for r in human_class_a() if bucket_of(r, seeds) != "test"]


def other_classes(key: str, keep=lambda receptor: True) -> list[str]:
    """The sequences a class's cutoff is set apart from: the human receptors of every other
    class that *keep* accepts. B1 and B2 share a fold and a numbering, so neither is set apart
    from the other: a chain both find goes to the better match."""
    siblings = {"gpcr_b1", "gpcr_b2"} if key in ("gpcr_b1", "gpcr_b2") else {key}
    classes = [c for k, c in CLASSES.items() if k not in siblings] + [CLASS_F]
    return [r["sequence"] for c in classes for r in human(c) if keep(r)]


def score(tune: bool) -> None:
    from chemsuite.macromolecule.families import data, generic, search

    family = data.load("gpcr_a")
    search.scan(family.reference, family)  # the numba kernels load before anything is timed
    seeds = seed_members(SEED)
    right: dict[str, dict[str, list[bool]]] = {b: defaultdict(list) for b in BUCKETS}
    extra = {b: 0 for b in BUCKETS}
    seconds, worst = [], []
    for r in human_class_a():
        name = r["entry_name"]
        if not residue_file(name).exists():
            print(f"- skipped {name}: no residue table")
            continue
        bucket = bucket_of(r, seeds)
        if tune and bucket == "test":
            continue
        letters, want = truth(name)
        start = time.perf_counter()
        found = search.scan(letters, family)
        got = [""] * len(letters)
        for numbering, _ in found:
            for k, label in enumerate(generic.labels(numbering, family)):
                got[k] = label or got[k]
        seconds.append(time.perf_counter() - start)
        mine = []
        for have, need in zip(got, want, strict=True):
            if need.startswith("8."):  # H8 is not numbered (f4-review)
                continue
            if need:
                mine.append(have == need)
                right[bucket][need].append(mine[-1])
            elif have:
                extra[bucket] += 1
        right[bucket]["receptors"].append(sum(mine) >= 0.95 * len(mine))
        if bucket != "test":
            worst.append((sum(mine) / len(mine), name))
    print("| | " + " | ".join(BUCKETS) + " |\n|---" * 1 + "|---" * len(BUCKETS) + "|")

    def row(title: str, chosen) -> None:
        cells = []
        for b in BUCKETS:
            values = [v for k, vs in right[b].items() if chosen(k) for v in vs]
            cells.append(f"{100 * np.mean(values):.1f}% ({len(values)})" if values else "–")
        print(f"| {title} | " + " | ".join(cells) + " |")

    row("receptors with 95% of TM1-7 right", lambda k: k == "receptors")
    row("all of TM1-7", lambda k: k[0] in "1234567")
    for title, labels in ANCHORS.items():
        row(title, lambda k, labels=labels: k in labels)
    for helix in "1234567":
        row(f"TM{helix}", lambda k, h=helix: k.startswith(h + "."))
    print("labeled where GPCRdb has none:", extra)
    print(f"per chain: median {1000 * np.median(seconds):.1f} ms, max {1000 * max(seconds):.1f} ms")
    print("worst seen:", ", ".join(f"{n} {100 * s:.0f}%" for s, n in sorted(worst)[:12]))


def is_member(key: str, sequences: list[str]) -> list[bool]:
    """Whether each sequence passes family *key*'s E-value."""
    from chemsuite.macromolecule.align import matrices
    from chemsuite.macromolecule.families import data, search

    family = data.load(key)
    out = []
    for letters in sequences:
        codes = matrices.matrix().encode(letters)
        hit = search.best_hit(codes, np.zeros(len(codes), bool), family)
        out.append(hit is not None and hit.evalue <= family.threshold)
    return out


def membership(family: str, folder: Path, seeds: set[str]) -> None:
    """How many of each of *folder*'s sets of sequences pass *family*'s E-value."""
    print("\n| set | n | members |\n|---|---|---|")
    for name in ("positives", "borderline", "negatives"):
        entries = read_fasta(folder / f"{name}.fasta")
        groups = {name: entries}
        if name == "positives":
            groups = {
                "positives, not seed members": {k: v for k, v in entries.items()
                                                if k.split("|")[1] not in seeds},
                "positives, seed members": {k: v for k, v in entries.items()
                                            if k.split("|")[1] in seeds},
            }  # fmt: skip
        for title, group in groups.items():
            keys = list(group)
            parts = [keys[k :: 4 * WORKERS] for k in range(4 * WORKERS)]
            passed = {}
            with ProcessPoolExecutor(WORKERS) as pool:
                jobs = [pool.submit(is_member, family, [group[k] for k in part]) for part in parts]
                for part, job in zip(parts, jobs, strict=True):
                    passed.update(zip(part, job.result(), strict=True))
            n = max(len(group), 1)
            print(f"| {title} | {len(group)} | {100 * sum(passed.values()) / n:.1f}% |")
            odd = [k for k, yes in passed.items() if yes == (name == "negatives")]
            if odd and name != "borderline":
                print(f"  {'passing' if name == 'negatives' else 'missed'}: " + ", ".join(odd[:20]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="step", required=True)
    sub.add_parser("fetch")
    scoring = sub.add_parser("score")
    scoring.add_argument("--tune", action="store_true", help="leave the test half out")
    sub.add_parser("membership")
    args = parser.parse_args()
    if args.step == "fetch":
        fetch()
    elif args.step == "membership":
        membership("gpcr_a", ROOT / "gpcr", seed_members(SEED))
    else:
        score(args.tune)


if __name__ == "__main__":
    main()
