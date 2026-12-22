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
"""Measure Annotate's Venus flytrap of the class C GPCRs (docs/families/f9-review.md)::

    python scripts/review/vft_bench.py fetch
    python scripts/review/vft_bench.py lobes    # where the lobes cross, in 1EWK
    python scripts/review/vft_bench.py truth    # superpose the 15 receptors, lobe by lobe
    python scripts/review/vft_bench.py pocket   # and the dimer interface
    python scripts/review/vft_bench.py apart    # held-out E-values, receptors and relatives
    python scripts/review/vft_bench.py cross
    python scripts/review/vft_bench.py membership  # the shipped profile

Data in ``samples/families/domains/`` (never committed): UniProt's reviewed human proteins with
Pfam's PF01094 (CC BY 4.0), the receptors' AlphaFold DB models (CC BY 4.0) and PDB crystals (CC0).
**The receptors** are the 15 that also have Pfam's class C transmembrane domain (PF00003); **the
relatives** are the other 22: glutamate-gated channels, natriuretic peptide receptors and guanylate
cyclases. A residue's true number is that of the mGlu5 residue it lies on (``domain_bench.py``), but
each lobe is superposed by itself, since they open and close against each other.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import sys
import time
import urllib.parse
import zlib
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from domain_bench import ALPHAFOLD, MARGIN, NEAR, ROOT, anchors, seed_pairs
from families_bench import HUMAN, INTERPRO, RCSB, UNIPROT, cached
from families_bench import ROOT as FAMILIES

PFAM, CLASS_C = "PF01094", "PF00003"
REFERENCE = "P41594"  # human mGlu5
CRYSTAL = ("3LMK", "A")  # mGlu5 with glutamate, in UniProt's numbers
STRUCTURES = ("3LMK", "1EWK", "6N51", "7DTT", "4MS4")
#: mGlu5's lobes: mGlu1's in 1EWK (``lobes``), whose numbers are 13 higher
LOBES = (((25, 196), (331, 466)), ((197, 330), (467, 495)))
FOLDS = 5
WORKERS = 6


def entries() -> list[dict]:
    return json.loads((ROOT / "vft.json").read_text(encoding="utf-8"))["results"]


def is_receptor(entry: dict) -> bool:
    return any(x["database"] == "Pfam" and x["id"] == CLASS_C
               for x in entry["uniProtKBCrossReferences"])  # fmt: skip


def receptors() -> dict[str, dict]:
    return {e["primaryAccession"]: e for e in entries() if is_receptor(e)}


def relatives() -> dict[str, str]:
    return {e["uniProtkbId"]: e["sequence"]["value"] for e in entries() if not is_receptor(e)}


def fetch() -> None:
    url = UNIPROT.format(urllib.parse.quote(f"xref:pfam-{PFAM} AND {HUMAN}"))
    cached(ROOT / "vft.json", url.replace("format=fasta", "format=json"))
    cached(FAMILIES / "seeds" / f"{PFAM}.sto", INTERPRO.format(PFAM))
    for code in STRUCTURES:
        cached(ROOT / "pdb" / f"{code.lower()}.cif", RCSB.format(code))
    for accession in receptors():
        cached(ROOT / "alphafold" / f"{accession}.cif", ALPHAFOLD.format(accession), 1.5)
    print(len(receptors()), "receptors,", len(relatives()), "relatives")


# --- the truth -------------------------------------------------------------------------------


def chains(code: str) -> tuple:
    """A crystal's structure and its protein chains of a flytrap's length."""
    from chemsuite.macromolecule.structure import io as files
    from chemsuite.macromolecule.structure import sequence

    s = files.read(ROOT / "pdb" / f"{code.lower()}.cif")
    return s, [c for c in sequence.chain_sequences(s) if len(c.letters) > 300]


def lobes() -> None:
    """1EWK's open copy laid on its closed one by the lobe that keeps its shape: the stretches
    that move with it and those that do not."""
    from chemsuite.macromolecule.align import structural

    s, found = chains("1EWK")
    a, b = ({int(s.res_seq[r]): x for r, x in zip(c.residue_at, anchors(s, c), strict=True)
             if r >= 0 and not np.isnan(x[0])} for c in found[:2])  # fmt: skip
    numbers = np.array(sorted(set(a) & set(b)))
    fixed, moved = (np.array([side[n] for n in numbers]) for side in (a, b))
    keep = np.arange(len(numbers)) < 150
    for _ in range(30):
        rotation, shift = structural.kabsch(moved[keep], fixed[keep])
        off = np.linalg.norm(moved @ rotation.T + shift - fixed, axis=1)
        keep = off < 1.5
    edges = [0, *(np.flatnonzero(np.diff(keep)) + 1), len(numbers)]
    for lo, hi in zip(edges, edges[1:], strict=False):
        print(f"{'fixed' if keep[lo] else 'moves'} {numbers[lo]}–{numbers[hi - 1]}: "
              f"{off[lo:hi].mean():.1f} Å")  # fmt: skip


def in_lobe(numbers: np.ndarray, lobe: tuple) -> np.ndarray:
    return np.any([(numbers >= lo) & (numbers <= hi) for lo, hi in lobe], axis=0)


def superposed(accession: str) -> dict:
    """One receptor's ``{position: mGlu5 number}``, each lobe superposed by itself."""
    from chemsuite.macromolecule.align import structural
    from chemsuite.macromolecule.structure import io as files
    from chemsuite.macromolecule.structure import sequence

    s = files.read(ROOT / "alphafold" / f"{accession}.cif")
    (chain,) = sequence.chain_sequences(s)
    ref, found = chains(CRYSTAL[0])
    (own,) = (c for c in found if ref.chain_name[c.chain] == CRYSTAL[1])
    numbers = np.array([int(ref.res_seq[r]) if r >= 0 else -1 for r in own.residue_at])
    xyz_ref = anchors(ref, own)
    at, wanted = seed_pairs("vft", chain.letters)
    lo = max(int(at[0]) - MARGIN, 0)
    xyz = anchors(s, chain)[lo : int(at[-1]) + MARGIN]
    row_of = {int(n): k for k, n in enumerate(numbers) if n >= 0}
    pairs = [(row_of[int(n)], int(k) - lo) for k, n in zip(at, wanted, strict=True)
             if int(n) in row_of]  # fmt: skip
    seed_a, seed_b = (np.array(side, np.int64) for side in zip(*pairs, strict=True))
    whole_a, whole_b, _ = structural.correspond(xyz_ref, xyz, seed_a, seed_b, 20)
    best: dict[int, tuple[float, int]] = {}
    rmsd = []
    for lobe in LOBES:
        rows = np.flatnonzero(in_lobe(numbers, lobe))
        inside = np.isin(whole_a, rows)
        a, b = np.searchsorted(rows, whole_a[inside]), whole_b[inside]
        a, b, _ = structural.correspond(xyz_ref[rows], xyz, a, b, 20)
        rotation, shift = structural.kabsch(xyz[b], xyz_ref[rows][a])
        moved = xyz @ rotation.T + shift
        apart = np.linalg.norm(xyz_ref[rows][:, None] - moved[None], axis=2)
        apart[np.isnan(apart)] = np.inf
        rmsd.append(float(np.sqrt(np.mean(apart[a, b] ** 2))))
        for i, j in zip(a.tolist(), b.tolist(), strict=True):
            d = float(apart[i, j])
            if d <= NEAR and apart[i].argmin() == j and apart[:, j].argmin() == i:
                best[j] = min(best.get(j, (np.inf, -1)), (d, int(numbers[rows[i]])))
    out = {str(j + lo): n for j, (_, n) in sorted(best.items())}
    return {"letters": chain.letters, "numbers": out, "rmsd": rmsd}


def truth() -> None:
    names = {a: e["uniProtkbId"] for a, e in receptors().items()}
    with ProcessPoolExecutor(WORKERS) as pool:
        found = dict(zip(names, pool.map(superposed, names), strict=True))
    (ROOT / "vft-truth.json").write_text(json.dumps(found), encoding="utf-8")
    for a, f in found.items():
        given = list(f["numbers"].values())
        back = sum(y <= x for x, y in zip(given, given[1:], strict=False))
        print(f"{names[a]}: {len(given)} residues, lobes {f['rmsd'][0]:.2f} and "
              f"{f['rmsd'][1]:.2f} Å, out of order {back}")  # fmt: skip


def aligned() -> dict[str, tuple[str, dict[int, int]]]:
    """Every receptor's letters and the mGlu5 number of each position; mGlu5's are its own."""
    found = json.loads((ROOT / "vft-truth.json").read_text(encoding="utf-8"))
    return {a: (f["letters"], {int(k): n for k, n in f["numbers"].items()})
            for a, f in found.items()}  # fmt: skip


# --- the pocket, the interface and UniProt's binding residues ---------------------------------
CONTACT = 5.0  # Å between heavy atoms, as for the GPCRs' pockets
#: the crystals' flytraps: the chains, the receptor and what to add to a chain's numbers for
#: UniProt's (``numbered`` checks the letters)
DIMERS = {"6N51": "P41594", "7DTT": "P41180", "4MS4": "Q9UBS5"}


def numbered(code: str, accession: str) -> tuple:
    """The crystal, and for each chain of that receptor its residues' UniProt numbers, by
    aligning the letters: a crystal's own numbers may be another isoform's."""
    from chemsuite.macromolecule.align import matrices, pairwise

    s, found = chains(code)
    letters = receptors()[accession]["sequence"]["value"]
    out = {}
    for c in found:
        scores = matrices.matrix().pair_scores(letters, c.letters)
        opened, extended = matrices.GAPS["BLOSUM62"]
        n, m = scores.shape
        _, rows, cols = pairwise.gotoh(
            scores.astype(np.float64), np.full(n + 1, opened), np.full(n + 1, extended),
            np.full(m + 1, opened), np.full(m + 1, extended), local=True)  # fmt: skip
        both = [(r, k) for r, k in zip(rows, cols, strict=True) if r >= 0 and k >= 0]
        same = np.mean([letters[r] == c.letters[k] for r, k in both])
        if same > 0.9:
            modeled = [(r, k) for r, k in both if c.residue_at[k] >= 0]
            out[str(s.chain_name[c.chain])] = {int(c.residue_at[k]): int(r) + 1 for r, k in modeled}
    return s, out


def touching(s, mine: dict[int, int], others) -> list[int]:
    """The UniProt numbers of the residues of *mine* within :data:`CONTACT` of *others*."""
    of = np.asarray(s.residue_of)
    heavy = s.element != 1
    a = np.flatnonzero(np.isin(of, list(mine)) & heavy)
    b = np.flatnonzero(np.isin(of, list(others)) & heavy)
    xyz = s.xyz(0)
    near = [np.linalg.norm(xyz[b] - xyz[i], axis=1).min() <= CONTACT for i in a]
    return sorted({mine[int(r)] for r in of[a[near]]})


def binding(entry: dict, solutes: tuple[str, ...]) -> list[int]:
    """The residues UniProt annotates as binding one of *solutes*, once each."""
    out = set()
    for f in entry["features"]:
        if f["type"] == "Binding site" and f.get("ligand", {}).get("name") in solutes:
            out |= set(range(f["location"]["start"]["value"], f["location"]["end"]["value"] + 1))
    return sorted(out)


#: glutamate for the mGlu receptors, GABA for GABA-B1; calcium-sensing receptor's tryptophan is
#: scored apart
SOLUTES = ("L-glutamate", "4-aminobutanoate")


def expected(solutes: tuple[str, ...] = SOLUTES) -> dict[str, dict[int, int | None]]:
    """The mGlu5 number each annotated residue should get: that of the residue it lies on."""
    known = aligned()
    return {a: {n: known[a][1].get(n - 1) for n in binding(e, solutes)}
            for a, e in receptors().items() if binding(e, solutes)}  # fmt: skip


def pocket() -> None:
    for code, ligand in (("3LMK", "GLU"), ("6N51", "QUS")):
        s, mine = numbered(code, REFERENCE)
        for name, residues in mine.items():
            free = [r for r in range(s.n_residues) if s.res_name[r] == ligand and s.res_kind[r] != 0
                    and s.chain_of[r] == s.chain_of[next(iter(residues))]]  # fmt: skip
            print(code, name, len(free), touching(s, residues, free) if free else "no ligand")
    for a, wanted in {**expected(), **expected(("L-tryptophan",))}.items():
        print(receptors()[a]["uniProtkbId"], wanted)
    faces = {}
    for code, accession in DIMERS.items():
        s, mine = numbered(code, accession)
        print(code, {n: len(r) for n, r in mine.items()})
        known = aligned()[accession][1]
        _, all_chains = chains(code)
        others = {str(s.chain_name[c.chain]): [int(r) for r in c.residue_at if r >= 0]
                  for c in all_chains}  # fmt: skip
        (name, residues) = next(iter(mine.items()))
        best = max((touching(s, residues, r) for n, r in others.items() if n != name), key=len)
        faces[code] = {known[n - 1] for n in best if n - 1 in known}
        print("  interface, in mGlu5 numbers", sorted(faces[code]))
    shared = set.intersection(*faces.values())
    print(f"shared by all three: {len(shared)} of mGlu5's {len(faces['6N51'])}", sorted(shared))


# --- cross-validation ------------------------------------------------------------------------


@cache
def folds() -> dict[str, int]:
    """Each receptor's and each relative's fold, dealt out in turn from a hash of its name."""
    out = {}
    for names in (receptors(), relatives()):
        ranked = sorted(names, key=lambda n: zlib.crc32(n.encode()))
        out.update({n: k % FOLDS for k, n in enumerate(ranked)})
    return out


def fitted(left_out: tuple[str, ...]):
    """The family made without the proteins named."""
    from build_families import VFT, flytrap_family

    members = {a: m for a, m in aligned().items() if a not in left_out}
    others = [s for n, s in relatives().items() if n not in left_out]
    with contextlib.redirect_stdout(io.StringIO()):
        return flytrap_family(VFT, members, others)


def evalues(k: int) -> list[tuple]:
    from chemsuite.macromolecule.align import matrices
    from chemsuite.macromolecule.families import search

    out = tuple(n for n, f in folds().items() if f == k)
    family = fitted(out)
    rows = []
    known = {a: (e["uniProtkbId"], e["sequence"]["value"]) for a, e in receptors().items()}
    for n in out:
        name, letters = known.get(n) or (n, relatives()[n])
        codes = matrices.matrix().encode(letters)
        hit = search.best_hit(codes, np.zeros(len(codes), bool), family)
        rows.append((n in known, name, hit.evalue, family.threshold))
    return rows


def apart() -> None:
    """Held-out E-values of the receptors and of their relatives."""
    with ProcessPoolExecutor(FOLDS) as pool:
        rows = sorted((r for part in pool.map(evalues, range(FOLDS)) for r in part),
                      key=lambda r: r[2])  # fmt: skip
    for member, name, e, cutoff in rows:
        print(f"{'receptor' if member else 'relative'} {name} {e:.0e} (cutoff {cutoff:.0e}) "
              f"{'passes' if e <= cutoff else '-'}")  # fmt: skip


def score_one(job: tuple[tuple[str, ...], bool]) -> list[dict]:
    """The proteins named, read by the family made without them; and whose domains they hold when
    every family searches them."""
    from chemsuite.macromolecule.families import data, search

    names, rivals = job
    family = fitted(names)
    everything = [family, *(f for f in data.families() if f.key != "vft")]
    search.scan(family.reference, family)  # the kernels load before anything is timed
    out = []
    for name in names:
        if name in receptors():
            entry = receptors()[name]
            letters, want = aligned()[name]
        else:
            entry, letters, want = None, relatives()[name], {}
        start = time.perf_counter()
        found = search.scan(letters, family)
        row = {"name": entry["uniProtkbId"] if entry else name, "accession": name,
               "receptor": entry is not None, "domains": len(found),
               "seconds": time.perf_counter() - start}  # fmt: skip
        if rivals:
            hits = [(f, *one) for f in everything for one in search.scan(letters, f)]
            row["kept"] = sorted(f.key for f, _, _ in search.apart(hits))
        got = np.full(len(letters), -1, np.int64)
        for numbering, _ in found:
            got = np.where(numbering >= 0, numbering, got)
        row["right"] = [(n, int(got[k]) == n, int(got[k]) >= 0) for k, n in want.items()]
        for title, solutes in (("bound", SOLUTES), ("tryptophan", ("L-tryptophan",))):
            wanted = expected(solutes).get(name, {})
            row[title] = [int(got[n - 1]) == m for n, m in wanted.items() if m is not None]
        out.append(row)
    return out


def table(rows: list[dict]) -> None:
    from build_families import VFT_REGIONS

    rows = [r for r in rows if r["receptor"]]

    def line(title: str, values: list[bool]) -> None:
        print(f"  {title}: {100 * np.mean(values):.1f}% ({sum(values)}/{len(values)})")

    line("found", [r["domains"] > 0 for r in rows])
    glutamate = [ok for r in rows if r["name"].startswith("GRM") for ok in r["bound"]]
    if glutamate:
        line("mGlu receptors' glutamate residues", glutamate)
    for r in rows:
        if r["name"] == "GABR1_HUMAN":
            line("GABA-B1's GABA residues", r["bound"])
        if r["tryptophan"]:
            line("the calcium-sensing receptor's tryptophan residues", r["tryptophan"])
    line("all residues", [ok for r in rows for _, ok, _ in r["right"]])
    line("of the numbers given, right", [ok for r in rows for _, ok, given in r["right"] if given])
    for region in VFT_REGIONS:
        line(region.title, [ok for r in rows for n, ok, _ in r["right"] if n in region.numbers])
    share = {r["name"][:-6]: np.mean([ok for _, ok, _ in r["right"]]) for r in rows}
    print("  each:", ", ".join(f"{n} {100 * s:.0f}%" for n, s in share.items()))


def cross() -> None:
    from gpcr_bench import CLASSES, human

    groups = [(tuple(n for n, f in folds().items() if f == k), True) for k in range(FOLDS)]
    of = defaultdict(list)
    for r in human(CLASSES["gpcr_c"]):
        if r["accession"] in receptors():
            of[r["receptor_family"]].append(r["accession"])
    # one that is most of the receptors leaves too little to make a profile of
    held = {f: tuple(a) for f, a in of.items() if len(a) <= len(receptors()) / 2}
    with ProcessPoolExecutor(WORKERS) as pool:
        rows = [r for part in pool.map(score_one, groups) for r in part]
        left = [
            r for part in pool.map(score_one, [(a, False) for a in held.values()]) for r in part
        ]
    print("5-fold cross-validation")
    table(rows)
    ms = [1000 * r["seconds"] for r in rows]
    print(f"  per chain: median {np.median(ms):.1f} ms, max {max(ms):.1f} ms")
    print(
        "  whose domains each receptor holds:",
        {r["name"]: r["kept"] for r in rows if r["receptor"]},
    )
    print("  relatives called a flytrap:",
          [r["name"] for r in rows if not r["receptor"] and "vft" in r["kept"]])  # fmt: skip
    print("One receptor family left out at a time:", {f: len(a) for f, a in held.items()})
    table(left)


def others() -> None:
    """The shipped profile on the receptors, their relatives, the class C receptors with no
    flytrap, and other human membrane proteins."""
    from families_bench import read_fasta
    from gpcr_bench import CLASSES, human, is_member

    mine = {e["uniProtkbId"]: e["sequence"]["value"] for e in receptors().values()}
    known = set(receptors()) | {e["primaryAccession"] for e in entries()}
    groups = {
        "receptors": mine,
        "relatives": relatives(),
        "class C with none": {r["entry_name"]: r["sequence"] for r in human(CLASSES["gpcr_c"])
                              if r["accession"] not in receptors()},
        "other membrane proteins": {
            k: s for k, s in read_fasta(FAMILIES / "gpcr" / "negatives.fasta").items()
            if k.split("|")[1] not in known},
    }  # fmt: skip
    with ProcessPoolExecutor(WORKERS) as pool:
        for title, group in groups.items():
            names = list(group)
            parts = [names[k :: 4 * WORKERS] for k in range(4 * WORKERS)]
            jobs = [pool.submit(is_member, "vft", [group[n] for n in part]) for part in parts]
            passed = [n for part, job in zip(parts, jobs, strict=True)
                      for n, yes in zip(part, job.result(), strict=True) if yes]  # fmt: skip
            print(f"{title}: {len(passed)} of {len(names)} pass", *passed[:20])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = {
        "fetch": fetch,
        "lobes": lobes,
        "truth": truth,
        "pocket": pocket,
        "apart": apart,
        "cross": cross,
        "membership": others,
    }
    parser.add_argument("step", choices=steps)
    steps[parser.parse_args().step]()


if __name__ == "__main__":
    main()
