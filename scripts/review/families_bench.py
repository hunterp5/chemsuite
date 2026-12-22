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
"""Annotate F0: the kinase benchmark (docs/FAMILY_PLAN.md, docs/families/f0-review.md).

Everything lives under ``samples/families/`` (local data, never committed: KLIFS and KinCore
state no licence, so they are used for measuring only):

- ``seeds/<PF>.sto``: Pfam seed alignments from InterPro (CC0), the data F1 will ship;
- ``uniprot/{positives,borderline,negatives}.fasta``: reviewed human sequences (CC BY 4.0)
  for membership: Pkinase or PK_Tyr_Ser-Thr members; atypical kinase families of the same
  clan; ATP-binding proteins that are neither;
- ``uniprot/P05132.fasta``: mouse PKA, the numbering reference (its 0-based index is the
  literature number, because UniProt counts the initial Met);
- ``klifs/kinome.json``: every human kinase KLIFS lists, with its UniProt accession: these are
  left out of the negatives;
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
import gzip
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
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
#: chains asked of RCSB per seed member, best resolution first; the first that holds a kinase
#: domain is the structural seed's chain
SEED_CHAINS = 15
#: positions a chain must have numbered and modeled between PKA 40 and 300 to be kept
SEED_COVER = 200
AGENT = "families-bench/0"
PAUSE_S = 0.5  # between KLIFS calls: no rate limit is stated, so be polite

#: the kinase domain families whose seeds F1 builds its profile from
SEEDS = ("PF00069", "PF07714")
#: Pfam's protein kinase clan: its other families (PI3K/PIKK, alpha-kinase, RIO, ABC1, Haspin,
#: APH, Fam20...) are kinase-like but not the eukaryotic protein kinase domain: "borderline"
CLAN = "CL0016"
CLANS = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.clans.tsv.gz"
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
    if data[:2] == b"\x1f\x8b":  # InterPro sends the seed gzipped whatever is asked
        data = gzip.decompress(data)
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
    border = " OR ".join(f"xref:pfam-{pf}" for pf in clan_families() if pf not in SEEDS)
    queries = {
        "positives": f"({pfam}) AND {HUMAN}",
        "borderline": f"({border}) AND NOT ({pfam}) AND {HUMAN}",
        "negatives": f"keyword:KW-0067 AND NOT ({pfam}) AND NOT ({border}) AND {HUMAN}",
    }
    for name, query in queries.items():
        cached(ROOT / "uniprot" / f"{name}.fasta", UNIPROT.format(urllib.parse.quote(query)))
    cached(ROOT / "uniprot" / "P05132.fasta", "https://rest.uniprot.org/uniprotkb/P05132.fasta")
    kinases = klifs(ROOT / "klifs" / "kinases.json", "kinase_names", species="Human")
    lists = ROOT / "klifs" / "lists"
    todo = [str(k["kinase_ID"]) for k in kinases if not (lists / f"{k['kinase_ID']}.json").exists()]
    for i in range(0, len(todo), 50):  # KLIFS takes a list of kinases in one call
        batch = todo[i : i + 50]
        (lists / "batch.json").unlink(missing_ok=True)
        found = klifs(lists / "batch.json", "structures_list", kinase_ID=",".join(batch))
        (lists / "batch.json").unlink(missing_ok=True)
        for kid in batch:
            mine = [s for s in found if str(s["kinase_ID"]) == kid]
            (lists / f"{kid}.json").write_text(json.dumps(mine))
    chosen = {}
    for k in kinases:
        kid = str(k["kinase_ID"])
        found = json.loads((lists / f"{kid}.json").read_text())
        if isinstance(found, list) and found:
            chosen[kid] = min(found, key=_rank)
    reference = klifs(ROOT / "klifs" / "lists" / "1atp.json", "structures_pdb_list",
                      **{"pdb-codes": "1atp"})  # fmt: skip
    chosen["reference"] = next(s for s in reference if s["chain"] == REFERENCE[1])
    (ROOT / "klifs" / "structures.json").write_text(json.dumps(chosen, indent=1))
    ids = sorted({str(s["kinase_ID"]) for s in chosen.values()})
    info = []
    for i in range(0, len(ids), 50):  # each kinase's group: "Atypical" is scored apart
        part = ROOT / "klifs" / "info" / f"{i}.json"
        info += klifs(part, "kinase_information", kinase_ID=",".join(ids[i : i + 50]))
    (ROOT / "klifs" / "info.json").write_text(json.dumps(info, indent=1))
    every = sorted(str(k["kinase_ID"]) for k in kinases)
    kinome = []
    for i in range(0, len(every), 50):  # every kinase KLIFS lists: kept out of the negatives
        part = ROOT / "klifs" / "kinome" / f"{i}.json"
        kinome += klifs(part, "kinase_information", kinase_ID=",".join(every[i : i + 50]))
    (ROOT / "klifs" / "kinome.json").write_text(json.dumps(kinome, indent=1))
    for s in chosen.values():
        sid = str(s["structure_ID"])
        klifs(ROOT / "klifs" / "residues" / f"{sid}.json", "interactions_match_residues",
              structure_ID=sid)  # fmt: skip
        cached(ROOT / "pdb" / f"{s['pdb']}.cif", RCSB.format(s["pdb"]))
    print(f"{len(chosen) - 1} kinases with a structure", file=sys.stderr)


def seed_structures() -> dict[str, str]:
    """The chain (``1ABC.A``) of each Pfam seed member that holds its kinase domain: RCSB's
    chains for its UniProt accession, best resolution first (PDB data is CC0), the first the
    engine finds a domain in with :data:`SEED_COVER` positions modeled. "" when none does."""
    path = ROOT / "seedpdb" / "chosen.json"
    chosen = json.loads(path.read_text()) if path.exists() else {}
    for accession in sorted(seed_accessions()):
        if accession not in chosen:
            chosen[accession] = first_kinase_chain(accession)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(chosen, indent=1))
    return chosen


def first_kinase_chain(accession: str) -> str:
    from chemsuite.macromolecule.structure import io

    candidates = cached_json(ROOT / "seedpdb" / "rcsb" / f"{accession}.json",
                             lambda: rcsb_chains(accession))  # fmt: skip
    for ident in candidates:
        code, chain = ident.split(".")
        path = ROOT / "pdb" / f"{code.lower()}.cif"
        try:
            cached(path, RCSB.format(code.lower()))
            structure = io.read(path)
        except (OSError, ValueError, RuntimeError, urllib.error.HTTPError):
            continue
        if kinase_cover(structure, chain) >= SEED_COVER:
            return ident
    return ""


def kinase_cover(structure, chain_name: str) -> int:
    """Positions of the chain numbered PKA 40–300 by the engine and modeled."""
    from chemsuite.macromolecule.families import data, search
    from chemsuite.macromolecule.structure import sequence

    family = data.load("kinase")
    for chain in sequence.chain_sequences(structure):
        if structure.chain_name[chain.chain] != chain_name:
            continue
        best = 0
        for numbering, _ in search.scan(chain.letters, family):
            inside = (numbering >= 40) & (numbering <= 300) & (chain.residue_at >= 0)
            best = max(best, int(inside.sum()))
        return best
    return 0


def cached_json(path: Path, make: Callable[[], list]) -> list:
    if path.exists():
        return json.loads(path.read_text())
    value = make()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))
    time.sleep(PAUSE_S)
    return value


def rcsb_chains(accession: str) -> list[str]:
    query = {
        "query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers."
                         "reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": accession}},
        "return_type": "polymer_instance",
        "request_options": {
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}],
            "paginate": {"start": 0, "rows": SEED_CHAINS}},
    }  # fmt: skip
    request = urllib.request.Request(RCSB_SEARCH, data=json.dumps(query).encode(),
                                     headers={"Content-Type": "application/json",
                                              "User-Agent": AGENT})  # fmt: skip
    with urllib.request.urlopen(request, timeout=120, context=_context()) as response:
        body = response.read()
    if not body:  # RCSB answers 204 with no body when nothing matches
        return []
    return [hit["identifier"] for hit in json.loads(body)["result_set"]]


def clan_families() -> list[str]:
    return clan_of(CLAN)


def clan_of(clan: str) -> list[str]:
    """The Pfam families of a clan."""
    data = cached(ROOT / "pfam" / "Pfam-A.clans.tsv.gz", CLANS)
    rows = (line.split("\t") for line in gzip.decompress(data).decode().splitlines())
    return [r[0] for r in rows if len(r) > 1 and r[1] == clan]


def seed_accessions() -> set[str]:
    """UniProt accessions (no version) of every seed member: kept apart in the scores."""
    return set().union(*(seed_members(pf) for pf in SEEDS))


def seed_members(pf: str) -> set[str]:
    out = set()
    for line in (ROOT / "seeds" / f"{pf}.sto").read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0] == "#=GS" and parts[2] == "AC":
            out.add(parts[3].split(".")[0])
    return out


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
        if (row["Xray_position"] or "").lstrip("-").isdigit():
            out[int(row["index"])] = int(row["Xray_position"])
    return out


def half(name: str) -> str:
    return "test" if zlib.crc32(name.encode()) % 2 else "tune"


#: the score's columns: the ePK halves without the seed members, the seed members, then
#: KLIFS's "Atypical" group (PI3K, PIKK, RIO, ABC1...)
BUCKETS = ("tune", "test", "seed", "atypical")


def bucket_of(s: dict, info: dict[int, dict], seeds: set[str]) -> str:
    kinase = info.get(s["kinase_ID"], {})
    if kinase.get("group") == "Atypical":
        return "atypical"
    return "seed" if kinase.get("uniprot") in seeds else half(s["kinase"])


# --- methods -----------------------------------------------------------------------------
# A method maps a chain's letters to the PKA literature number at each position (-1 if none),
# gives a membership score for a bare sequence, and the score a member must reach (None when
# the method has no threshold of its own).


def pka_pairwise() -> tuple[Callable[[str], np.ndarray], Callable[[str], float], None]:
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

    return numbers, score, None


def families() -> tuple[Callable[[str], np.ndarray], Callable[[str], float], float]:
    """F1's engine as shipped: ``chemsuite.macromolecule.families`` on ``data/kinase.json``.
    The membership score is -log10 of the best hit's E-value, whether or not it passes."""
    from chemsuite.macromolecule.align import matrices
    from chemsuite.macromolecule.families import data, search

    family = data.load("kinase")

    def numbers(letters: str) -> np.ndarray:
        out = np.full(len(letters), -1, np.int64)
        for numbering, _ in search.scan(letters, family):
            out = np.maximum(out, numbering)
        return out

    def score(letters: str) -> float:
        codes = matrices.matrix().encode(letters)
        hit = search.best_hit(codes, np.zeros(len(codes), bool), family)
        return -np.log10(max(hit.evalue, 1e-300)) if hit is not None else 0.0

    return numbers, score, -np.log10(family.threshold)


METHODS = {"pka-pairwise": pka_pairwise, "families": families}


# --- scoring -----------------------------------------------------------------------------


def score(method: str, tune: bool = False) -> None:
    numbers, member, threshold = METHODS[method]()
    from chemsuite.macromolecule.structure import io, sequence

    chosen = json.loads((ROOT / "klifs" / "structures.json").read_text())
    reference = chosen.pop("reference")
    truth = pocket_map(str(reference["structure_ID"]))  # KLIFS position -> PKA number
    info = json.loads((ROOT / "klifs" / "info.json").read_text())
    by_id = {k["kinase_ID"]: k for k in info}
    seeds = seed_accessions()
    numbers("MSTLKEGGSFGKV" * 10)  # the numba kernels load before anything is timed
    right: dict[str, dict] = {b: defaultdict(list) for b in BUCKETS}
    seconds, skipped, outliers = [], [], []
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
        position = {int(r): k for k, r in enumerate(chain.residue_at) if r >= 0}
        residues = pocket_map(str(s["structure_ID"]))
        agree = numbering_agrees(s, residues, structure, chain, position)
        if agree is not None:
            skipped.append(f"{s['pdb']} {s['kinase']}: KLIFS's residue numbers do not match the "
                           f"file ({agree} of its pocket letters agree)")  # fmt: skip
            continue
        start = time.perf_counter()
        mapped = numbers(chain.letters)
        seconds.append(time.perf_counter() - start)
        bucket = right[bucket_of(s, by_id, seeds)]
        mine = []
        excluded = klifs_outliers(s, residues, structure, chain, position)
        outliers += [f"{s['pdb']} {s['kinase']} at {k}" for k in excluded]
        for klifs_pos, author in residues.items():
            if klifs_pos in excluded:
                continue
            want = truth.get(klifs_pos)
            same = (structure.res_seq == author) & (structure.icode == "")
            hits = np.flatnonzero(same) if want is not None else []
            hits = [h for h in hits if h in position]
            if want is None or len(hits) != 1:
                continue
            mine.append(int(mapped[position[hits[0]]] == want))
            bucket[klifs_pos].append(mine[-1])
        if mine:
            bucket["structures"].append(int(sum(mine) >= 0.95 * len(mine)))
    if tune:  # while settings are tuned, the test half stays unseen
        right["test"] = defaultdict(list)
    _report_correspondence(method, right, seconds, skipped, len(chosen))
    print("\nKLIFS outliers, left out of every method's score: " + ", ".join(outliers))
    _report_membership(member, threshold)


#: the share of KLIFS's pocket letters that must match the residues its numbers point at
AGREE = 0.9


def numbering_agrees(s, residues, structure, chain, position) -> str | None:
    """None when KLIFS's residue numbers point at its own pocket letters in the file; else the
    count that agree (a structure renumbered since KLIFS read it): such a structure is left out
    of every method's score, from KLIFS's data alone."""
    pocket = s["pocket"]
    agree = total = 0
    for klifs_pos, author in residues.items():
        if len(pocket) < klifs_pos or pocket[klifs_pos - 1] in "_-":
            continue
        same = (structure.res_seq == author) & (structure.icode == "")
        hits = [h for h in np.flatnonzero(same) if h in position]
        if len(hits) != 1:
            continue
        total += 1
        agree += chain.letters[position[hits[0]]] == pocket[klifs_pos - 1]
    return None if not total or agree >= AGREE * total else f"{agree}/{total}"


#: invariant letters whose KLIFS placement can be checked from KLIFS's own data
CANONICAL = {17: "K", 24: "E"}


def klifs_outliers(s, residues, structure, chain, position) -> list[int]:
    """KLIFS positions where KLIFS's own alignment is off: its residue is not the invariant
    letter, but that letter sits one or two residues away in the chain. Fixed by KLIFS's data
    alone, so the same list is left out of every method's score."""
    out = []
    for klifs_pos, letter in CANONICAL.items():
        pocket = s["pocket"]
        if klifs_pos not in residues or len(pocket) < klifs_pos or pocket[klifs_pos - 1] == letter:
            continue
        same = (structure.res_seq == residues[klifs_pos]) & (structure.icode == "")
        hits = [h for h in np.flatnonzero(same) if h in position]
        if len(hits) != 1:
            continue
        k = position[hits[0]]
        near = chain.letters[max(k - 2, 0) : k + 3]
        if letter in near:
            out.append(klifs_pos)
    return out


def _share(values: list[int]) -> str:
    return f"{100 * sum(values) / len(values):.1f}% ({len(values)})" if values else "–"


def _report_correspondence(method, right, seconds, skipped, n) -> None:
    print(f"# {method}\n\n{n} KLIFS structures, {len(skipped)} skipped\n")
    print("| | ePK tune | ePK test | seed members | atypical |\n|---|---|---|---|---|")
    for h in BUCKETS:
        right[h]["all"] = [v for k, vs in list(right[h].items()) if isinstance(k, int) for v in vs]

    def row(title: str, positions) -> None:
        cells = " | ".join(_share([v for p in positions for v in right[h][p]]) for h in BUCKETS)
        print(f"| {title} | {cells} |")

    row("structures with 95% of pocket right", ["structures"])
    row("all pocket residues", ["all"])
    for name, positions in ANCHORS.items():
        row(name, positions)
    for name, lo, hi in REGIONS:
        row(f"region {name}", range(lo, hi + 1))
    if seconds:
        print(f"\nper chain: median {1000 * np.median(seconds):.1f} ms, "
              f"max {1000 * max(seconds):.1f} ms")  # fmt: skip
    for line in skipped:
        print(f"- skipped {line}")


def _report_membership(member, threshold: float | None) -> None:
    sets = {name: read_fasta(ROOT / "uniprot" / f"{name}.fasta")
            for name in ("positives", "borderline", "negatives")}  # fmt: skip
    seeds = seed_accessions()
    positives = sets.pop("positives")
    # a protein KLIFS lists as a kinase is no negative, whatever Pfam files it under (BUB1B and
    # PAN3 are pseudokinases): decided with the user 2026-12-09, from KLIFS's list alone
    kinome = {k["uniprot"] for k in json.loads((ROOT / "klifs" / "kinome.json").read_text())}
    dropped = [k for k in sets["negatives"] if k.split("|")[1] in kinome]
    sets["negatives"] = {k: v for k, v in sets["negatives"].items() if k not in dropped}
    sets = {
        "positives, not seed members": {k: v for k, v in positives.items()
                                        if k.split("|")[1] not in seeds},
        "positives, seed members": {k: v for k, v in positives.items()
                                    if k.split("|")[1] in seeds},
        **sets,
    }  # fmt: skip
    scores = {name: np.array([member(seq) for seq in seqs.values()]) for name, seqs in sets.items()}
    cut = scores["negatives"].max()
    print("\n## Membership\n\n| set | n | above the best negative | members |\n|---|---|---|---|")
    for name, values in scores.items():
        passed = f"{100 * (values >= threshold).mean():.1f}%" if threshold is not None else "–"
        print(f"| {name} | {len(values)} | {100 * (values > cut).mean():.1f}% | {passed} |")
    key = "positives, not seed members"
    worst = np.argsort(scores[key])[:10]
    names = list(sets[key])
    print("\nlowest positives: " + ", ".join(f"{names[i]} {scores[key][i]:.0f}" for i in worst))
    top = list(sets["negatives"])[int(scores["negatives"].argmax())]
    print(f"\nbest negative: {top} {cut:.0f}")
    if threshold is not None:
        passed = [n for n, v in zip(sets["negatives"], scores["negatives"], strict=True)
                  if v >= threshold]  # fmt: skip
        print("negatives that pass: " + (", ".join(passed) or "none"))
    print("left out of the negatives as KLIFS kinases: " + (", ".join(dropped) or "none"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="step", required=True)
    sub.add_parser("fetch")
    sub.add_parser("fetch-seeds", help="the seed members' kinase chains (f1-review, option b)")
    scoring = sub.add_parser("score")
    scoring.add_argument("--method", choices=sorted(METHODS), default="pka-pairwise")
    scoring.add_argument("--tune", action="store_true", help="hide the test half")
    args = parser.parse_args()
    if args.step == "fetch":
        fetch()
    elif args.step == "fetch-seeds":
        found = seed_structures()
        print(f"{sum(map(bool, found.values()))} of {len(found)} seed members have a kinase chain")
    else:
        score(args.method, args.tune)


if __name__ == "__main__":
    main()
