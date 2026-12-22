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
"""Annotate F5, F6 and F10: the nuclear receptor, protease and small GTPase benchmark
(docs/FAMILY_PLAN.md, docs/families/f5-review.md, f6-review.md, f10-review.md).

Data in ``samples/families/domains/`` (never committed): UniProt's reviewed human members of each
family with their annotations (CC BY 4.0), their AlphaFold DB models (CC BY 4.0), the reference
crystal structures (PDB, CC0), and negatives::

    python scripts/review/domain_bench.py fetch
    python scripts/review/domain_bench.py truth                    # superpose, once
    python scripts/review/domain_bench.py score nr_lbd --tune
    python scripts/review/domain_bench.py membership nr_lbd
    python scripts/review/domain_bench.py contacts                 # the sites' residues

**Correspondence**: each member's AlphaFold model is superposed on the family's reference crystal
structure; a residue whose Cα lies within :data:`NEAR` of a reference Cα, each the other's
nearest, should get that residue's number. **Landmarks**: UniProt's own annotations (active
sites, zinc fingers) name the residues that should get the reference's numbers there. Members are
split into halves by a hash of their accession; members of the Pfam seed are scored apart.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.parse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from families_bench import (
    HUMAN,
    INTERPRO,
    RCSB,
    UNIPROT,
    cached,
    clan_of,
    half,
    read_fasta,
    seed_members,
)
from families_bench import ROOT as FAMILIES

ROOT = FAMILIES / "domains"
ALPHAFOLD = "https://alphafold.ebi.ac.uk/files/AF-{}-F1-model_v6.cif"
WORKERS = 4


@dataclass(frozen=True)
class Set:
    """A family's benchmark: its Pfam entry and clan, its reference and the negatives."""

    pfam: str
    clan: str
    reference: str  # UniProt accession
    crystal: tuple[str, str]  # PDB id and chain of the reference structure
    negatives: str  # UniProt keyword
    shift: int = 0  # what to add to the crystal's numbers for the family's
    #: Pfam entries of near relatives, scored apart from the negatives
    relatives: tuple[str, ...] = ()


SETS = {
    "nr_dbd": Set("PF00105", "", "P03372", ("1HCQ", "A"), "KW-0238", 178),
    "nr_lbd": Set("PF00104", "", "P03372", ("1GWR", "A"), "KW-0238"),
    "trypsin": Set("PF00089", "CL0124", "P00766", ("1CHO", "E"), "KW-0645"),
    "papain": Set("PF00112", "CL0125", "P00784", ("1PE6", "A"), "KW-0645"),
    "pepsin": Set("PF00026", "CL0129", "P00791", ("4PEP", "A"), "KW-0645"),
    # Arf, Gα, Roc and the signal recognition particle receptor's β subunit
    "ras": Set(
        "PF00071",
        "",
        "P01116",
        ("6GOD", "A"),
        "KW-0342",
        relatives=("PF00025", "PF00503", "PF08477", "PF09439"),
    ),  # fmt: skip
}
#: α-chymotrypsin is three chains of one numbering
CRYSTAL_CHAINS = {"trypsin": ("E", "F", "G")}
#: complexes the sites are read from: 1GWR (ERα, estradiol), 1CHO (α-chymotrypsin, OMTKY3),
#: 1PE6 (papain, E-64c), 1POP (papain, leupeptin), 1PSO (human pepsin, pepstatin)
COMPLEXES = ("1GWR", "1HCQ", "1CHO", "1PE6", "1POP", "1PSO", "4PEP", "6GOD", "6OIM")


def members(key: str) -> list[dict]:
    return json.loads((ROOT / f"{key}.json").read_text(encoding="utf-8"))["results"]


def fetch() -> None:
    def query(path: Path, text: str, form: str) -> None:
        url = UNIPROT.format(urllib.parse.quote(text))
        cached(path, url.replace("format=fasta", f"format={form}"))

    def structure(code: str) -> None:
        cached(ROOT / "pdb" / f"{code.lower()}.cif", RCSB.format(code))

    def model(accession: str) -> str:
        path = ROOT / "alphafold" / f"{accession}.cif"
        try:
            cached(path, ALPHAFOLD.format(accession), 1.5)  # it turns away faster callers
        except OSError as err:
            return f"{accession}: no model ({err})"
        return ""

    for key, s in SETS.items():
        cached(FAMILIES / "seeds" / f"{s.pfam}.sto", INTERPRO.format(s.pfam))
        cached(FAMILIES / "uniprot" / f"{s.reference}.fasta",
               f"https://rest.uniprot.org/uniprotkb/{s.reference}.fasta")  # fmt: skip
        clan = [pf for pf in clan_of(s.clan) if pf != s.pfam] if s.clan else []
        others = "".join(f" AND NOT xref:pfam-{pf}" for pf in (s.pfam, *clan))
        if s.relatives:
            either = " OR ".join(f"xref:pfam-{pf}" for pf in s.relatives)
            query(ROOT / f"{key}-relatives.fasta",
                  f"({either}) AND NOT xref:pfam-{s.pfam} AND {HUMAN}", "fasta")  # fmt: skip
        query(ROOT / f"{key}.json", f"xref:pfam-{s.pfam} AND {HUMAN}", "json")
        query(ROOT / f"{key}-negatives.fasta", f"keyword:{s.negatives}{others} AND {HUMAN}",
              "fasta")  # fmt: skip
        print(key, len(members(key)), "members", flush=True)
    wanted = sorted({e["primaryAccession"] for key in SETS for e in members(key)})
    with ThreadPoolExecutor(WORKERS) as pool:
        list(pool.map(structure, COMPLEXES))
    failed = [line for line in map(model, wanted) if line]
    print(f"{len(wanted) - len(failed)} of {len(wanted)} models", *failed, sep="\n")


# --- the truth -------------------------------------------------------------------------------
#: a residue corresponds to a reference residue when their Cα are this near (Å) once superposed,
#: each the other's nearest
NEAR = 3.0
#: residues either side of the domain UniProt or Pfam places that the superposition may use
MARGIN = 40


def anchors(structure, chain) -> np.ndarray:
    """Each position's Cα coordinates, NaN where not modeled."""
    out = np.full((len(chain.letters), 3), np.nan)
    first = {}
    for atom in np.flatnonzero(structure.name == "CA"):
        first.setdefault(int(structure.residue_of[atom]), atom)
    for k, residue in enumerate(chain.residue_at):
        if residue in first:
            out[k] = structure.xyz(0)[first[int(residue)]]
    return out


def reference_chain(key: str) -> tuple[str, np.ndarray, np.ndarray]:
    """The reference crystal's letters, Cα and numbers (the file's own, which are the family's:
    chymotrypsin, papain and pepsin numbering, UniProt's for ERα)."""
    from chemsuite.macromolecule.structure import io, sequence

    code, name = SETS[key].crystal
    structure = io.read(ROOT / "pdb" / f"{code.lower()}.cif")
    letters, xyz, numbers = "", [], []
    for chain in sequence.chain_sequences(structure):
        if structure.chain_name[chain.chain] not in CRYSTAL_CHAINS.get(key, (name,)):
            continue
        letters += chain.letters
        xyz.append(anchors(structure, chain))
        numbers.append(
            [
                int(structure.res_seq[r]) + SETS[key].shift if r >= 0 else -1
                for r in chain.residue_at
            ]
        )
    return letters, np.concatenate(xyz), np.concatenate(numbers)


def seed_pairs(key: str, letters: str) -> tuple[np.ndarray, np.ndarray]:
    """Where the superposition starts: the reference numbers Pfam's own profile gives the
    chain's best domain, as (positions, numbers)."""
    import build_families
    from chemsuite.macromolecule.align import matrices
    from chemsuite.macromolecule.families import search

    family = build_families.pfam_family(key)
    codes = matrices.matrix().encode(letters)
    none = np.zeros(len(codes), bool)
    hit = search.best_hit(codes, none, family)
    if hit is None:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    window = np.ones(len(codes), bool)
    window[max(hit.first - search.WINDOW, 0) : hit.last + 1 + search.WINDOW] = False
    numbering = search.number(hit.profile, codes, window, family)
    at = np.flatnonzero(numbering >= 0)
    return at, numbering[at]


def superposed(key: str, accession: str) -> dict:
    """One member's truth: ``{position: number}`` over its UniProt sequence, and how well the
    model fits."""
    from chemsuite.macromolecule.align import structural
    from chemsuite.macromolecule.structure import io, sequence

    path = ROOT / "alphafold" / f"{accession}.cif"
    if not path.exists():
        return {}
    structure = io.read(path)
    (chain,) = sequence.chain_sequences(structure)
    at, wanted = seed_pairs(key, chain.letters)
    if len(at) < 20:
        return {}
    _, xyz_ref, numbers = reference_chain(key)
    row_of = {int(n): k for k, n in enumerate(numbers) if n >= 0}
    lo = max(int(at[0]) - MARGIN, 0)
    hi = min(int(at[-1]) + MARGIN + 25, len(chain.letters))
    xyz = anchors(structure, chain)[lo:hi]
    pairs = [(row_of[int(n)], int(k) - lo) for k, n in zip(at, wanted, strict=True)
             if int(n) in row_of]  # fmt: skip
    seed_a, seed_b = (np.array(side, np.int64) for side in zip(*pairs, strict=True))
    rows, cols, _ = structural.correspond(xyz_ref, xyz, seed_a, seed_b, 20)
    if len(rows) < 20:
        return {}
    rotation, shift = structural.kabsch(xyz[cols], xyz_ref[rows])
    moved = xyz @ rotation.T + shift
    apart = np.linalg.norm(xyz_ref[:, None] - moved[None], axis=2)
    apart[np.isnan(apart)] = np.inf
    out = {}
    for a, b in zip(rows.tolist(), cols.tolist(), strict=True):
        near = apart[a, b] <= NEAR and apart[a].argmin() == b and apart[:, b].argmin() == a
        if near and numbers[a] >= 0:
            out[str(b + lo)] = int(numbers[a])
    rmsd = float(np.sqrt(np.mean([apart[a, b] ** 2 for a, b in zip(rows, cols, strict=True)])))
    return {"letters": chain.letters, "numbers": out, "rmsd": rmsd}


def truth(keys: list[str]) -> None:
    jobs = [(key, e["primaryAccession"]) for key in keys for e in members(key)]
    with ProcessPoolExecutor(WORKERS) as pool:
        found = list(pool.map(superposed, *zip(*jobs, strict=True), chunksize=4))
    for key in keys:
        mine = {a: f for (k, a), f in zip(jobs, found, strict=True) if k == key}
        (ROOT / f"{key}-truth.json").write_text(json.dumps(mine), encoding="utf-8")
        good = {a: f for a, f in mine.items() if f}
        sizes = [len(f["numbers"]) for f in good.values()]
        print(f"{key}: {len(good)} of {len(mine)} superposed, median {np.median(sizes):.0f} "
              f"residues, RMSD {np.median([f['rmsd'] for f in good.values()]):.2f} Å; "
              f"fewest {sorted((len(f['numbers']), a) for a, f in good.items())[:4]}")  # fmt: skip


def aligned(key: str) -> dict[str, tuple[str, dict[int, int]]]:
    """The superposed members a profile may be built from, all but the test half: each one's
    letters and the reference number of each position."""
    found = json.loads((ROOT / f"{key}-truth.json").read_text(encoding="utf-8"))
    return {a: (f["letters"], {int(k): n for k, n in f["numbers"].items()})
            for a, f in found.items()
            if f and a != SETS[key].reference and bucket_of(key, a) != "test"}  # fmt: skip


def superpositions(key: str) -> dict[str, dict]:
    if key not in _TRUTH:
        _TRUTH[key] = json.loads((ROOT / f"{key}-truth.json").read_text(encoding="utf-8"))
    return _TRUTH[key]


_TRUTH: dict[str, dict] = {}


def motifs(letters: str) -> dict[int, int]:
    """A small GTPase's P-loop, DxxG and NKxD by their letters alone, with KRAS's numbers; empty
    unless all three are there at about KRAS's spacing."""
    loop = re.search("G.{4}GK[ST]", letters)
    if loop is None:
        return {}
    i = loop.start()

    def nearest(pattern: str, lo: int, hi: int, usual: int) -> int | None:
        """Where *pattern* lies nearest to *usual* residues past the P-loop's first."""
        found = [m.start() for m in re.finditer(f"(?={pattern})", letters[i + lo : i + hi])]
        return min((i + lo + k for k in found), key=lambda k: abs(k - i - usual), default=None)

    d, n = nearest("D.{2}G", 40, 70, 47), nearest("[NT]K.D", 85, 150, 106)
    if d is None or n is None:
        return {}
    return {i: 10, i + 5: 15, i + 6: 16, i + 7: 17, d: 57, d + 3: 60,
            n: 116, n + 1: 117, n + 3: 119}  # fmt: skip


# --- landmarks -------------------------------------------------------------------------------


def landmarks(key: str, entry: dict) -> dict[int, int]:
    """UniProt's annotated residues of *entry* (0-based) and the number each should get."""
    out: dict[int, int] = {}
    if key == "nr_dbd":  # each C4 zinc finger runs from its first cysteine to its last or near
        fingers = [f for f in entry["features"] if f["type"] == "Zinc finger"]
        for finger, number in zip(fingers[:2], (185, 221), strict=False):
            out[finger["location"]["start"]["value"] - 1] = number
    elif key == "ras":  # what binds GTP, by the KRAS residue each lies on
        lies_on = superpositions(key).get(entry["primaryAccession"])
        if not lies_on or lies_on["letters"] != entry["sequence"]["value"]:
            return {}  # no model, or one of an earlier sequence
        for f in entry["features"]:
            if f["type"] == "Binding site" and f.get("ligand", {}).get("name") == "GTP":
                where = f["location"]
                for k in range(where["start"]["value"] - 1, where["end"]["value"]):
                    if str(k) in lies_on["numbers"]:
                        out[k] = lies_on["numbers"][str(k)]
    else:
        wanted = {"trypsin": (57, 102, 195), "papain": (25, 159, 175),
                  "pepsin": (32, 215)}.get(key, ())  # fmt: skip
        sites = [f["location"]["start"]["value"] - 1 for f in entry["features"]
                 if f["type"] == "Active site"]  # fmt: skip
        if len(sites) == len(wanted):  # one whole domain, none of its residues lost
            out = dict(zip(sites, wanted, strict=True))
    return out


# --- scoring ---------------------------------------------------------------------------------
BUCKETS = ("tune", "test", "seed")


def bucket_of(key: str, accession: str) -> str:
    return "seed" if accession in seed_members(SETS[key].pfam) else half(accession)


def score(key: str, tune: bool) -> None:
    from chemsuite.macromolecule.families import data, search

    family = data.load(key)
    search.scan(family.reference, family)
    found = json.loads((ROOT / f"{key}-truth.json").read_text(encoding="utf-8"))
    entries = {e["primaryAccession"]: e for e in members(key)}
    right: dict[str, dict] = {b: defaultdict(list) for b in BUCKETS}
    seconds, worst = [], []
    for accession, want in found.items():
        bucket = bucket_of(key, accession)
        if not want or accession == SETS[key].reference or (tune and bucket == "test"):
            continue
        letters = want["letters"]
        start = time.perf_counter()
        got = np.full(len(letters), -1, np.int64)
        for numbering, _ in search.scan(letters, family):
            got = np.where(numbering >= 0, numbering, got)
        seconds.append(time.perf_counter() - start)
        mine = []
        for position, number in want["numbers"].items():
            mine.append(int(got[int(position)]) == number)
            right[bucket][number].append(mine[-1])
            if got[int(position)] >= 0:
                right[bucket]["given"].append(mine[-1])
        for position, number in landmarks(key, entries[accession]).items():
            right[bucket]["landmarks"].append(int(got[position]) == number)
        if key == "ras":
            for position, number in motifs(letters).items():
                right[bucket]["motifs"].append(int(got[position]) == number)
        right[bucket]["members"].append(sum(mine) >= 0.95 * len(mine))
        if bucket != "test":
            worst.append((sum(mine) / len(mine), accession, entries[accession]["uniProtkbId"]))
    print("| | " + " | ".join(BUCKETS) + " |\n|---" + "|---" * len(BUCKETS) + "|")

    def row(title: str, chosen) -> None:
        cells = []
        for b in BUCKETS:
            values = [v for k, vs in right[b].items() if chosen(k) for v in vs]
            cells.append(f"{100 * np.mean(values):.1f}% ({len(values)})" if values else "–")
        print(f"| {title} | " + " | ".join(cells) + " |")

    row("members with 95% right", lambda k: k == "members")
    row("all residues", lambda k: isinstance(k, int))
    row("of the numbers given, right", lambda k: k == "given")
    row("annotated landmarks", lambda k: k == "landmarks")
    if key == "ras":
        row("motifs, by their letters", lambda k: k == "motifs")
    for region in family.regions:
        row(region.title, lambda k, r=region: k in r.numbers)
    print(f"per chain: median {1000 * np.median(seconds):.1f} ms, max {1000 * max(seconds):.1f} ms")
    print("worst seen:", ", ".join(f"{n} {100 * s:.0f}%" for s, _, n in sorted(worst)[:12]))


def outsiders(key: str) -> tuple[dict[str, str], dict[str, str]]:
    """The negatives, and the family's near relatives, which are no part of them."""
    negatives = read_fasta(ROOT / f"{key}-negatives.fasta")
    if not SETS[key].relatives:
        return negatives, {}
    relatives = read_fasta(ROOT / f"{key}-relatives.fasta")
    return {n: s for n, s in negatives.items() if n not in relatives}, relatives


def membership(key: str) -> None:
    from gpcr_bench import is_member

    entries = {e["primaryAccession"]: e for e in members(key)}
    negatives, relatives = outsiders(key)
    apart = {"relatives": relatives} if relatives else {}
    groups = {b: {} for b in BUCKETS}
    for accession, e in entries.items():
        groups[bucket_of(key, accession)][e["uniProtkbId"]] = e["sequence"]["value"]
    print("| set | n | members |\n|---|---|---|")
    with ProcessPoolExecutor(WORKERS) as pool:
        for title, group in {**groups, "negatives": negatives, **apart}.items():
            names = list(group)
            parts = [names[k :: 4 * WORKERS] for k in range(4 * WORKERS)]
            jobs = [pool.submit(is_member, key, [group[n] for n in part]) for part in parts]
            passed = {n: yes for part, job in zip(parts, jobs, strict=True)
                      for n, yes in zip(part, job.result(), strict=True)}  # fmt: skip
            odd = [n for n, yes in passed.items() if yes == (title in ("negatives", "relatives"))]
            share = 100 * sum(passed.values()) / max(len(passed), 1)
            print(f"| {title} | {len(group)} | {share:.1f}% | {', '.join(odd[:15])}")


# --- the sites -------------------------------------------------------------------------------
CONTACT = 4.0  # Å between heavy atoms
RADIUS = {"6GOD": 5.0, "6OIM": 5.0}  # the GTPases' pockets


def contacts() -> None:
    """The enzyme's residues within :data:`CONTACT` of each residue of a bound ligand or
    inhibitor: what the pocket and subsite regions are read from."""
    from chemsuite.macromolecule.structure import io

    for code, chain in (("1GWR", "A"), ("1CHO", "EFG"), ("1PE6", "A"), ("1POP", "A"),
                        ("1PSO", "E"), ("6GOD", "A"), ("6OIM", "A")):  # fmt: skip
        s = io.read(ROOT / "pdb" / f"{code.lower()}.cif")
        name = s.chain_name[s.chain_of[s.residue_of]]
        heavy = s.element != 1
        enzyme = np.flatnonzero(np.isin(name, list(chain)) & heavy
                                & (s.res_kind[s.residue_of] == 0))  # fmt: skip
        others = [r for r in range(s.n_residues) if s.res_name[r] != "HOH"
                  and (s.chain_name[s.chain_of[r]] not in chain or s.res_kind[r] != 0)]  # fmt: skip
        print(f"\n{code}")
        for r in others:
            atoms = np.arange(*s.atoms_of(r).indices(s.n_atoms))
            near = np.linalg.norm(s.xyz(0)[enzyme][:, None] - s.xyz(0)[atoms][None], axis=2)
            touching = np.unique(
                s.residue_of[enzyme[(near <= RADIUS.get(code, CONTACT)).any(axis=1)]]
            )
            if len(touching):
                said = " ".join(f"{s.res_name[k]}{s.res_seq[k]}{s.icode[k]}" for k in touching)
                print(f"  {s.chain_name[s.chain_of[r]]} {s.res_name[r]}{s.res_seq[r]}: {said}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="step", required=True)
    for step in ("fetch", "contacts"):
        sub.add_parser(step)
    for step in ("truth", "score", "membership"):
        one = sub.add_parser(step)
        one.add_argument("key", nargs="*" if step == "truth" else None, choices=[*SETS, []])
        if step == "score":
            one.add_argument("--tune", action="store_true", help="leave the test half out")
    args = parser.parse_args()
    if args.step == "truth":
        truth(args.key or list(SETS))
    elif args.step == "score":
        score(args.key, args.tune)
    elif args.step == "membership":
        membership(args.key)
    else:
        {"fetch": fetch, "contacts": contacts}[args.step]()


if __name__ == "__main__":
    main()
