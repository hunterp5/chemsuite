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
"""Family Regions F3: kinase conformation measured against Modi & Dunbrack's own labels
(docs/FAMILY_PLAN.md, docs/families/f3-review.md).

The truth is Dataset S1 of Modi & Dunbrack, PNAS 2019 (every human kinase chain of the PDB,
4,834, with its spatial group, its dihedral cluster, its seven dihedrals and its αC distance).
It comes with the article's supplementary files, which Europe PMC serves as one zip; the article
is CC BY-NC-ND 4.0, so the dataset is used for measuring only, under ``samples/families/``, and
never committed or shipped.

Steps, each skipping work already done::

    python scripts/review/conformation_bench.py fetch
    python scripts/review/conformation_bench.py score --tune   # fits the spatial cutoffs
    python scripts/review/conformation_bench.py score          # once, with them frozen

Chains are sampled per cluster (Noise counts as one), up to :data:`PER_CLUSTER` each, and split
into halves by kinase name with ``families_bench.half``, the split F1 used. A chain whose kinase
domain is not found, or whose anchors are not modeled, is counted apart rather than dropped.
"""

from __future__ import annotations

import argparse
import io as stdio
import json
import sys
import time
import zipfile
import zlib
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import families_bench as fb

SI = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6452665/supplementaryFiles"
SI_DIR = fb.ROOT / "zenodo" / "si"
DATASET = SI_DIR / "pnas.1814279116.sd01.xlsx"
SAMPLE = fb.ROOT / "conformation" / "sample.json"
PER_CLUSTER = 120
AC_TRUTH = 10.0  # the paper's αC cutoff, applied to its own Cβ distance


def read_dataset() -> list[dict]:
    import openpyxl

    book = openpyxl.load_workbook(DATASET, read_only=True)
    rows = book.worksheets[0].iter_rows(values_only=True)
    header = [str(h) for h in next(rows)]
    out = []
    for row in rows:
        entry = dict(zip(header, row, strict=False))
        if entry.get("PDB"):
            out.append(entry)
    return out


def fetch() -> None:
    if not DATASET.exists():
        with zipfile.ZipFile(stdio.BytesIO(fb.get(SI))) as bundle:
            SI_DIR.mkdir(parents=True, exist_ok=True)
            bundle.extractall(SI_DIR)
    rows = read_dataset()
    by_cluster: dict[str, list[dict]] = {}
    for r in sorted(rows, key=lambda r: zlib.crc32(f"{r['PDB']}{r['Chain']}".encode())):
        by_cluster.setdefault(str(r["Cluster"]), []).append(r)
    sample = [r for group in by_cluster.values() for r in group[:PER_CLUSTER]]
    SAMPLE.parent.mkdir(parents=True, exist_ok=True)
    keep = ("Uniprot", "PDB", "Chain", "Group", "Cluster", "C-helix_dist", "X_Phi", "X-Psi",
            "Asp_Phi", "Asp_Psi", "Phe_Phi", "Phe_Psi", "Phe_Chi1")  # fmt: skip
    SAMPLE.write_text(json.dumps([{k: r.get(k) for k in keep} for r in sample], indent=1))
    entries = sorted({str(r["PDB"]).lower() for r in sample})
    print(f"{len(sample)} chains of {len(entries)} entries; fetching what is missing")
    for k, code in enumerate(entries):
        path = fb.ROOT / "pdb" / f"{code}.cif"
        if not path.exists():
            try:
                fb.cached(path, fb.RCSB.format(code))
            except OSError as err:
                print(f"  {code}: {err}")
        if k % 100 == 99:
            print(f"  {k + 1} of {len(entries)}")


def _active(structure) -> np.ndarray:
    """The first location of an atom with several (what the viewer draws to begin with)."""
    return np.isin(structure.altloc, ("", "A"))


def measure(rows: list[dict]) -> list[dict]:
    """Each sampled chain's own measurement, or why it has none."""
    from chemsuite.macromolecule.families import conformation, search
    from chemsuite.macromolecule.structure import io, sequence

    out = []
    cache: dict[str, object] = {}
    for r in rows:
        code = str(r["PDB"]).lower()
        result = {**r, "half": fb.half(str(r["Uniprot"])), "why": ""}
        out.append(result)
        try:
            if code not in cache:
                structure = io.read(fb.ROOT / "pdb" / f"{code}.cif")
                cache = {code: (structure, search.search(structure))}  # one entry at a time
            structure, hits = cache[code]
        except (OSError, ValueError, RuntimeError) as err:
            result["why"] = f"unreadable: {err}"
            continue
        hit = next((h for h in hits if structure.chain_name[h.chain] == r["Chain"]), None)
        if hit is None or not hit.domains:
            result["why"] = "no kinase domain found"
            continue
        chain = next(c for c in sequence.chain_sequences(structure) if c.chain == hit.chain)
        found = conformation.anchors(hit.domains[0], chain.residue_at)
        start = time.perf_counter()
        mine = conformation.classify(structure, found, structure.xyz(0), _active(structure))
        result["seconds"] = time.perf_counter() - start
        result.update(spatial=mine.spatial, cluster=mine.cluster, ac=mine.ac, d1=mine.d1,
                      d2=mine.d2, near=mine.distance, ac_distance=mine.ac_distance,
                      note=mine.note)  # fmt: skip
        if not mine.spatial:
            result["why"] = mine.note or "not measured"
    return out


def _share(hits: list[bool]) -> str:
    return f"{sum(hits) / len(hits):.1%} ({sum(hits)}/{len(hits)})" if hits else "–"


def fit(rows: list[dict]) -> tuple[float, float]:
    """The cutoffs that agree with the most spatial groups among *rows*."""
    from chemsuite.macromolecule.families import conformation

    usable = [r for r in rows if not r["why"]]
    d1 = np.array([r["d1"] for r in usable])
    d2 = np.array([r["d2"] for r in usable])
    truth = np.array([r["Group"] for r in usable])
    best = (0, 0.0, 0.0)
    grid = np.arange(7.0, 16.01, 0.25)
    for a in grid:
        for b in grid:
            label = np.where(d1 > a, "DFGout", np.where(d2 >= b, "DFGin", "DFGinter"))
            right = int((label == truth).sum())
            if right > best[0]:
                best = (right, float(a), float(b))
    conformation.SPATIAL.update(d1_out=best[1], d2_in=best[2])
    print(f"best cutoffs on tune: D1 > {best[1]} Å is DFGout, else D2 >= {best[2]} Å is "
          f"DFGin, else DFGinter ({best[0]} of {len(usable)})")  # fmt: skip
    return best[1], best[2]


def report(rows: list[dict], halves: tuple[str, ...]) -> None:
    from chemsuite.macromolecule.families import conformation

    print(f"cutoffs: {conformation.SPATIAL}\n")
    print("| | " + " | ".join(halves) + " |\n|---|" + "---|" * len(halves))

    def line(title: str, pick) -> None:
        cells = [_share(pick([r for r in rows if r["half"] == h])) for h in halves]
        print(f"| {title} | " + " | ".join(cells) + " |")

    def scored(rs):
        return [r for r in rs if not r["why"]]

    line("chains measured", lambda rs: [not r["why"] for r in rs])
    line("1. spatial group agrees", lambda rs: [r["spatial"] == r["Group"] for r in scored(rs)])
    line(
        "2. cluster agrees (S1 assigned)",
        lambda rs: [r["cluster"] == r["Cluster"] for r in scored(rs) if r["Cluster"] != "Noise"],
    )
    line(
        "3. BLAminus precision",
        lambda rs: [r["Cluster"] == "BLAminus" for r in scored(rs) if r["cluster"] == "BLAminus"],
    )
    line(
        "3. BLAminus recall",
        lambda rs: [r["cluster"] == "BLAminus" for r in scored(rs) if r["Cluster"] == "BLAminus"],
    )

    def ac_rows(rs):
        return [r for r in rs if r["ac"] and isinstance(r["C-helix_dist"], (int, float))]

    line(
        "4. αC agrees",
        lambda rs: [(r["ac"] == "αC-in") == (r["C-helix_dist"] <= AC_TRUTH) for r in ac_rows(rs)],
    )
    noise = [r for r in rows if not r["why"] and r["Cluster"] == "Noise"]
    print(f"\nS1 noise chains measured: {len(noise)}; called noise by us: "
          f"{_share([r['cluster'] == 'noise' for r in noise])}")  # fmt: skip
    seconds = [r["seconds"] for r in rows if "seconds" in r]
    if seconds:
        print(f"5. time per chain: median {np.median(seconds) * 1e3:.2f} ms, "
              f"max {max(seconds) * 1e3:.2f} ms")  # fmt: skip
    why = Counter(r["why"].split(":")[0] for r in rows if r["why"])
    print("\nnot measured: " + (", ".join(f"{k} ({v})" for k, v in why.most_common()) or "none"))
    wrong = Counter((r["Cluster"], r["cluster"]) for r in rows
                    if not r["why"] and r["Cluster"] != "Noise" and r["cluster"] != r["Cluster"]
                    and r["half"] in halves)  # fmt: skip
    print(
        "cluster confusions (S1 → ours): "
        + ", ".join(f"{a}→{b or '–'} ({n})" for (a, b), n in wrong.most_common(12))
    )


def score(tune: bool) -> None:
    rows = json.loads(SAMPLE.read_text())
    measured = measure(rows)
    if tune:  # while settings are tuned, the test half stays unseen
        measured = [r for r in measured if r["half"] == "tune"]
        fit(measured)
        from chemsuite.macromolecule.families import conformation

        for r in measured:  # the clusters again, with the cutoffs just fitted
            if not r["why"]:
                r["spatial"] = conformation.spatial_group(r["d1"], r["d2"])
        measured = measure([{k: v for k, v in r.items() if k in rows[0]} for r in measured])
        report(measured, ("tune",))
    else:
        report(measured, ("tune", "test"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="step", required=True)
    sub.add_parser("fetch")
    scoring = sub.add_parser("score")
    scoring.add_argument("--tune", action="store_true", help="hide the test half; fit cutoffs")
    args = parser.parse_args()
    if args.step == "fetch":
        fetch()
    else:
        score(args.tune)


if __name__ == "__main__":
    main()
