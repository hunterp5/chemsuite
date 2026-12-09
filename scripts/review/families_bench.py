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
"""Family Regions F0: the kinase benchmark (docs/FAMILY_PLAN.md, docs/families/f0-review.md).

Everything lives under ``samples/families/`` (local data, never committed: KLIFS and KinCore
state no licence, so they are used for measuring only):

- ``seeds/<PF>.sto``: Pfam seed alignments from InterPro (CC0), the data F1 will ship;
- ``uniprot/{positives,borderline,negatives}.fasta``: reviewed human sequences (CC BY 4.0)
  for membership: Pkinase or PK_Tyr_Ser-Thr members; atypical kinase families of the same
  clan; ATP-binding proteins that are neither;
- ``uniprot/P05132.fasta``: mouse PKA, the numbering reference (its 0-based index is the
  literature number, because UniProt counts the initial Met);
- ``klifs/kinases.json``, ``klifs/structures.json`` (one structure per human kinase, the best
  by KLIFS's quality score), ``klifs/residues/<id>.json`` (KLIFS position -> author residue
  number) and ``pdb/<code>.cif``.

Steps, each skipping work already done::

    python scripts/review/families_bench.py fetch
    python scripts/review/families_bench.py score --method pka-pairwise > samples/families/pka.md

**Correspondence** is scored residue by residue: KLIFS's 85 pocket positions, mapped through
1ATP chain E, give each pocket residue's PKA number; a method is right on a residue when it
maps it to that PKA number. Kinases are split into halves by a hash of their name: tune on
``tune``, report ``test`` once with frozen settings.
"""

from __future__ import annotations

import argparse
import json
import ssl
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from collections import defaultdict
from collections.abc import Callable
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2] / "samples" / "families"
KLIFS = "https://klifs.net/api"
INTERPRO = "https://www.ebi.ac.uk/interpro/api/entry/pfam/{}/?annotation=alignment:seed"
UNIPROT = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query={}"
RCSB = "https://files.rcsb.org/download/{}.cif"
AGENT = "chemsuite-bench/0 (+https://github.com/hunterp5/chemsuite)"
PAUSE_S = 0.5  # between KLIFS calls: no rate limit is stated, so be polite

#: the kinase domain families whose seeds F1 builds its profile from
SEEDS = ("PF00069", "PF07714")
#: same clan (CL0016) or kinase-like folds, but not the eukaryotic protein kinase domain:
#: PI3K/PIKK, alpha-kinase, RIO, ABC1/UbiB, APH (choline/aminoglycoside kinases)
BORDERLINE = ("PF00454", "PF02816", "PF01163", "PF03109", "PF01636")
HUMAN = "reviewed:true AND organism_id:9606"
REFERENCE = ("5902", "E")  # KLIFS structure id of 1ATP and its chain: PKA, the numbering

#: KLIFS pocket positions of the landmarks (checked against 1ATP's pocket string, f0-review)
ANCHORS = {"b3_lys": (17,), "ac_glu": (24,), "gatekeeper": (45,), "hinge": (46, 47, 48),
           "dfg": (81, 82, 83)}  # fmt: skip
#: KLIFS's regions over its 85 positions (van Linden et al. 2014), for per-region scores
REGIONS = (("I", 1, 3), ("g.l", 4, 9), ("II", 10, 13), ("III", 14, 19), ("aC", 20, 30),
           ("b.l", 31, 37), ("IV", 38, 41), ("V", 42, 44), ("GK", 45, 45), ("hinge", 46, 48),
           ("linker", 49, 52), ("aD", 53, 59), ("aE", 60, 64), ("VI", 65, 67), ("c.l", 68, 75),
           ("VII", 76, 78), ("VIII", 79, 79), ("xDFG", 80, 83), ("a.l", 84, 85))  # fmt: skip


# --- downloading -------------------------------------------------------------------------


def _context() -> ssl.SSLContext:
    try:
        import certifi
    except ImportError:
        return ssl.create_default_context()
    return ssl.create_default_context(cafile=certifi.where())


def get(url: str) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": AGENT})
    with urllib.request.urlopen(request, timeout=120, context=_context()) as response:
        return response.read()


def cached(path: Path, url: str, pause: float = 0.0) -> bytes:
    if path.exists():
        return path.read_bytes()
    data = get(url)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    time.sleep(pause)
    return data


def klifs(path: Path, endpoint: str, **params: str):
    url = f"{KLIFS}/{endpoint}?{urllib.parse.urlencode(params)}"
    try:
        return json.loads(cached(path, url, PAUSE_S))
    except urllib.error.HTTPError as err:  # KLIFS answers 400 for a kinase with no structure
        if err.code != 400:
            raise
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("[]")
        return []


def fetch() -> None:
    for pf in SEEDS:
        cached(ROOT / "seeds" / f"{pf}.sto", INTERPRO.format(pf))
    pfam = " OR ".join(f"xref:pfam-{pf}" for pf in SEEDS)
    border = " OR ".join(f"xref:pfam-{pf}" for pf in BORDERLINE)
    queries = {
        "positives": f"({pfam}) AND {HUMAN}",
        "borderline": f"({border}) AND NOT ({pfam}) AND {HUMAN}",
        "negatives": f"keyword:KW-0067 AND NOT ({pfam}) AND NOT ({border}) AND {HUMAN}",
    }
    for name, query in queries.items():
        cached(ROOT / "uniprot" / f"{name}.fasta", UNIPROT.format(urllib.parse.quote(query)))
    cached(ROOT / "uniprot" / "P05132.fasta", "https://rest.uniprot.org/uniprotkb/P05132.fasta")
    kinases = klifs(ROOT / "klifs" / "kinases.json", "kinase_names", species="Human")
    chosen = {}
    for k in kinases:
        kid = str(k["kinase_ID"])
        found = klifs(ROOT / "klifs" / "lists" / f"{kid}.json", "structures_list", kinase_ID=kid)
        if isinstance(found, list) and found:
            chosen[kid] = min(found, key=_rank)
    reference = klifs(ROOT / "klifs" / "lists" / "1atp.json", "structures_pdb_list",
                      **{"pdb-codes": "1atp"})  # fmt: skip
    chosen["reference"] = next(s for s in reference if s["chain"] == REFERENCE[1])
    (ROOT / "klifs" / "structures.json").write_text(json.dumps(chosen, indent=1))
    for s in chosen.values():
        sid = str(s["structure_ID"])
        klifs(ROOT / "klifs" / "residues" / f"{sid}.json", "interactions_match_residues",
              structure_ID=sid)  # fmt: skip
        cached(ROOT / "pdb" / f"{s['pdb']}.cif", RCSB.format(s["pdb"]))
    print(f"{len(chosen) - 1} kinases with a structure", file=sys.stderr)


def _rank(s: dict) -> tuple:
    """Best first: KLIFS quality, fewest missing residues and atoms, resolution, X-ray id."""
    resolution = s["resolution"] if isinstance(s["resolution"], (int, float)) else 99.0
    return (-s["quality_score"], s["missing_residues"], s["missing_atoms"], resolution,
            s["structure_ID"])  # fmt: skip


# --- reading -----------------------------------------------------------------------------


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = ""
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = []
        elif name:
            records[name].append(line.strip())
    return {k: "".join(v) for k, v in records.items()}


def pocket_map(sid: str) -> dict[int, int]:
    """KLIFS position (1–85) -> author residue number, where the residue is modelled."""
    rows = json.loads((ROOT / "klifs" / "residues" / f"{sid}.json").read_text())
    out = {}
    for row in rows:
        if row["Xray_position"].lstrip("-").isdigit():
            out[int(row["index"])] = int(row["Xray_position"])
    return out


def half(name: str) -> str:
    return "test" if zlib.crc32(name.encode()) % 2 else "tune"


# --- methods -----------------------------------------------------------------------------
# A method maps a chain's letters to the PKA literature number at each position (-1 if none)
# and gives a membership score for a bare sequence.


def pka_pairwise() -> tuple[Callable[[str], np.ndarray], Callable[[str], float]]:
    """The baseline: one pairwise alignment to mouse PKA (BLOSUM62, BLAST's gaps)."""
    from chemsuite.macromolecule.align import pairwise

    pka = next(iter(read_fasta(ROOT / "uniprot" / "P05132.fasta").values()))

    def numbers(letters: str) -> np.ndarray:
        p = pairwise.align(pka, letters, mode=pairwise.ENDS_FREE)
        out = np.full(len(letters), -1, np.int64)
        both = (p.a >= 0) & (p.b >= 0)
        out[p.b[both]] = p.a[both]  # PKA's 0-based UniProt index is its literature number
        return out

    def score(letters: str) -> float:
        return pairwise.align(pka, letters, mode=pairwise.LOCAL).score

    return numbers, score


METHODS = {"pka-pairwise": pka_pairwise}


# --- scoring -----------------------------------------------------------------------------


def score(method: str) -> None:
    numbers, member = METHODS[method]()
    from chemsuite.macromolecule.structure import io, sequence

    chosen = json.loads((ROOT / "klifs" / "structures.json").read_text())
    reference = chosen.pop("reference")
    truth = pocket_map(str(reference["structure_ID"]))  # KLIFS position -> PKA number
    right: dict[str, dict[int, list[int]]] = {"tune": defaultdict(list), "test": defaultdict(list)}
    seconds, skipped = [], []
    for s in chosen.values():
        try:
            structure = io.read(ROOT / "pdb" / f"{s['pdb']}.cif")
        except (OSError, ValueError, RuntimeError) as err:
            skipped.append(f"{s['pdb']}: {err}")
            continue
        chains = [c for c in sequence.chain_sequences(structure)
                  if structure.chain_name[c.chain] == s["chain"]]  # fmt: skip
        if not chains:
            skipped.append(f"{s['pdb']}: no chain {s['chain']}")
            continue
        chain = chains[0]
        start = time.perf_counter()
        mapped = numbers(chain.letters)
        seconds.append(time.perf_counter() - start)
        position = {int(r): k for k, r in enumerate(chain.residue_at) if r >= 0}
        bucket = right[half(s["kinase"])]
        for klifs_pos, author in pocket_map(str(s["structure_ID"])).items():
            want = truth.get(klifs_pos)
            same = (structure.res_seq == author) & (structure.icode == "")
            hits = np.flatnonzero(same) if want is not None else []
            hits = [h for h in hits if h in position]
            if want is None or len(hits) != 1:
                continue
            bucket[klifs_pos].append(int(mapped[position[hits[0]]] == want))
    _report_correspondence(method, right, seconds, skipped, len(chosen))
    _report_membership(member)


def _share(values: list[int]) -> str:
    return f"{100 * sum(values) / len(values):.1f}% ({len(values)})" if values else "–"


def _report_correspondence(method, right, seconds, skipped, n) -> None:
    print(f"# {method}\n\n{n} KLIFS structures, {len(skipped)} skipped\n")
    print("| | tune | test |\n|---|---|---|")
    for h in ("tune", "test"):
        right[h]["all"] = [v for k, vs in list(right[h].items()) if k != "all" for v in vs]
    tune, test = _share(right["tune"]["all"]), _share(right["test"]["all"])
    print(f"| all pocket residues | {tune} | {test} |")
    for name, positions in ANCHORS.items():
        cells = [_share([v for p in positions for v in right[h][p]]) for h in ("tune", "test")]
        print(f"| {name} | {cells[0]} | {cells[1]} |")
    for name, lo, hi in REGIONS:
        cells = [_share([v for p in range(lo, hi + 1) for v in right[h][p]])
                 for h in ("tune", "test")]  # fmt: skip
        print(f"| region {name} | {cells[0]} | {cells[1]} |")
    if seconds:
        print(f"\nper chain: median {1000 * np.median(seconds):.1f} ms, "
              f"max {1000 * max(seconds):.1f} ms")  # fmt: skip
    for line in skipped:
        print(f"- skipped {line}")


def _report_membership(member) -> None:
    sets = {name: read_fasta(ROOT / "uniprot" / f"{name}.fasta")
            for name in ("positives", "borderline", "negatives")}  # fmt: skip
    scores = {name: np.array([member(seq) for seq in seqs.values()]) for name, seqs in sets.items()}
    cut = scores["negatives"].max()
    print("\n## Membership\n\n| set | n | above the best negative |\n|---|---|---|")
    for name, values in scores.items():
        print(f"| {name} | {len(values)} | {100 * (values > cut).mean():.1f}% |")
    worst = np.argsort(scores["positives"])[:10]
    names = list(sets["positives"])
    print("\nlowest positives: " + ", ".join(
        f"{names[i]} {scores['positives'][i]:.0f}" for i in worst))  # fmt: skip
    top = list(sets["negatives"])[int(scores["negatives"].argmax())]
    print(f"\nbest negative: {top} {cut:.0f}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="step", required=True)
    sub.add_parser("fetch")
    scoring = sub.add_parser("score")
    scoring.add_argument("--method", choices=sorted(METHODS), default="pka-pairwise")
    args = parser.parse_args()
    if args.step == "fetch":
        fetch()
    else:
        score(args.method)


if __name__ == "__main__":
    main()
