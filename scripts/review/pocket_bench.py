#!/usr/bin/env python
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
"""Pocket detection P0: the gates a pocket finder must pass (docs/POCKET_PLAN.md).

Everything lives under ``samples/pockets/`` (local data, never committed or shipped):

- ``set.txt`` the benchmark set, one entry a line: ``PDBID LIGAND`` (the ligand's three- or
  five-character component code, or several joined with ``+`` for a peptide-like inhibitor
  written as its residues), ``#`` comments ignored. **The script ships no set of its
  own**: name the structures you mean to measure on, from a published list, so that what was
  measured is written down rather than guessed at. The classic lists are PocketPicker's 48
  holo structures and the LIGSITE-CS set; COACH420 and HOLO4K are larger and their terms want
  checking first (`docs/POCKET_PLAN.md`).
- ``cif/<id>.cif.gz`` the entries, fetched from RCSB by ``fetch``;
- ``out/<engine>.json`` what each engine found, and how long it took.

Steps, each skipping work already done::

    python scripts/review/pocket_bench.py fetch
    python scripts/review/pocket_bench.py run --engine ours
    python scripts/review/pocket_bench.py run --engine fpocket --fpocket /usr/local/bin/fpocket
    python scripts/review/pocket_bench.py score

``score`` prints its tables to the screen: paste them into ``docs/pockets/p0-review.md`` with
what they mean, rather than redirecting over the review.

**The measure** is the field's **DCA**: how far a predicted pocket's center lies from the
nearest atom of the ligand that is actually bound there, the ligand having been taken away
before the search. A structure counts as solved at *Top-n* when one of the first *n* pockets
is within :data:`DCA` of the ligand, *n* being the number of ligands the entry has, and at
*Top-(n+2)* when one of the first *n + 2* is.

**fpocket is the comparator and never the engine**: it is run here as a subprocess and nowhere
in chemsuite, none of its code is read, and it is never bundled (``docs/DECISIONS.md``).

The gates, reported with their numbers and never called met by hand-waving:

- **P0-a** Top-n success within 5 points of fpocket's, on the same structures in the same run;
- **P0-b** rank 1 is the ligand's pocket at least as often as fpocket's, within 5 points;
- **P0-c** a 300-residue protein under 2 s, a 3,000-residue one under 20 s, single-threaded;
- **P0-d** the same input gives the same pockets in the same order, run to run and machine to
  machine.
"""

from __future__ import annotations

import argparse
import gzip
import json
import shutil
import subprocess
import sys
import tempfile
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from chemsuite.apps.viewer.pockets import (  # noqa: E402
    Options,
    find_pockets,
    score,
)
from chemsuite.apps.viewer.pockets.find import RECEPTOR_KINDS  # noqa: E402
from chemsuite.apps.viewer.structure import fetch as fetching  # noqa: E402
from chemsuite.apps.viewer.structure import io  # noqa: E402
from chemsuite.apps.viewer.structure.model import AMINO, NUCLEIC, WATER, Structure  # noqa: E402

ROOT = REPO / "samples" / "pockets"
CIF = ROOT / "cif"
OUT = ROOT / "out"
SET = ROOT / "set.txt"

#: Å: how near a pocket's center must be to the ligand for the site to count as found
DCA = 4.0
#: how many pockets past the ligand count the relaxed success rate allows
RELAXED = 2
#: residue counts the speed gate is read at
SMALL, LARGE = 300, 3000
#: the kinds whose residues belong to a polymer chain's own sequence
POLYMER_KINDS = (AMINO, NUCLEIC)


@dataclass(frozen=True)
class Entry:
    """A line of the set file."""

    code: str
    #: a component code, or ``/`` and a chain label
    ligand: str
    #: how many copies of the ligand the entry holds; 0 to count them
    copies: int = 0


def read_set() -> list[Entry]:
    """The benchmark set, a line an entry."""
    if not SET.exists():
        raise SystemExit(
            f"no benchmark set at {SET}.\n"
            "Write one, a line per structure: the PDB id and the bound ligand's component "
            "code, such as:\n    3HTB JZ4\n    1ATP ATP\n"
            "See this script's docstring for where the published lists are."
        )
    entries = []
    for line in SET.read_text().splitlines():
        text = line.split("#", 1)[0].strip()
        if not text:
            continue
        parts = text.split()
        if len(parts) not in (2, 3):
            raise SystemExit(f"{SET}: “{line}” is not a PDB id, a ligand and a count")
        copies = int(parts[2]) if len(parts) == 3 else 0
        entries.append(Entry(parts[0].upper(), parts[1].upper(), copies))
    if not entries:
        raise SystemExit(f"{SET} names no structure")
    return entries


def load(code: str) -> Structure:
    path = CIF / f"{code}.cif.gz"
    if not path.exists():
        raise SystemExit(f"{code} is not in {CIF}: run `fetch` first")
    return io.read(path)


def ligand_residues(s: Structure, ligand: str) -> list[int]:
    """The residues the set file's ligand names, in every copy of it the entry holds.

    A component code (``BTN``) names every residue of that name that is not part of a polymer
    chain's own sequence — the ligand of the entry, a glycan (1GCA's GAL) or an additive
    (2PK4's ACA) alike, since what the PDB calls a component of which kind has moved since the
    set was published. ``/I`` names a chain instead, for an inhibitor the file writes as a
    peptide of its own (1APU, 1PSO): there the residues carry standard names the protein uses
    too, so nothing but the chain tells them apart.
    """
    if ligand.startswith("/"):
        wanted = str(ligand[1:])
        chains = [c for c in range(s.n_chains) if s.chain_label(c).upper() == wanted]
        if not chains:
            labels = sorted(s.chain_label(c) for c in range(s.n_chains))
            raise SystemExit(f"no chain {wanted}: this entry has {labels}")
        found = [
            r
            for c in chains
            for r in range(s.residues_of(c).start, s.residues_of(c).stop)
            if int(s.res_kind[r]) != WATER
        ]
    else:
        found = [
            int(r)
            for r in range(s.n_residues)
            if str(s.res_name[r]).upper() == ligand and int(s.res_kind[r]) not in POLYMER_KINDS
        ]
    if not found:
        names = sorted(
            {
                str(s.res_name[r])
                for r in range(s.n_residues)
                if int(s.res_kind[r]) not in (*POLYMER_KINDS, WATER)
            }
        )
        raise SystemExit(f"no ligand {ligand}: this entry has {names or 'none'}")
    return found


def site_xyz(s: Structure, entry: Entry) -> tuple[np.ndarray, int]:
    """Every atom of the named ligand, and how many copies of it the entry holds.

    A ligand named by a chain is one copy, and a component code is as many copies as there are
    residues of it — unless the set file's third field says otherwise, which is how a ligand
    built of several residues of one component (1HEW's three NAG, 1BYB's two maltoses of two
    GLC each) is counted as the one or two ligands it is rather than as its residues.
    """
    residues = ligand_residues(s, entry.ligand)
    xyz = np.concatenate([s.xyz(0)[s.atoms_of(r)] for r in residues])
    if entry.copies:
        return xyz, entry.copies
    return xyz, 1 if entry.ligand.startswith("/") else len(residues)


# -- fetch -----------------------------------------------------------------------------------
def step_fetch(args) -> None:
    CIF.mkdir(parents=True, exist_ok=True)
    for entry in read_set():
        code = entry.code
        path = CIF / f"{code}.cif.gz"
        if path.exists():
            print(f"{code}: already here")
            continue
        print(f"{code}: fetching… ", end="", flush=True)
        structure = fetching.fetch(code)
        text = io.to_text(structure, io.MMCIF)
        path.write_bytes(gzip.compress(text.encode("utf-8")))
        print(f"{structure.n_residues} residues")


# -- run -------------------------------------------------------------------------------------
def apo(s: Structure, entry: Entry, keep_hetero: bool = False) -> Structure:
    """*s* as the apo form both engines are handed, its ligand gone.

    The entry's own ligand always goes, by component or by chain — a chain of standard residues
    (1APU, 1PSO) is what nothing else would strip. **Stripped** (the default) leaves the polymer
    alone, as ``find_pockets`` would strip it itself: waters, ions, additives, glycans and every
    other ligand go, so a holo entry is searched as the apo form it would be docked into.
    **Kept** leaves everything but the waters, so that a cofactor that walls the site — 1PHD's
    heme, a catalytic zinc — still walls it. Which of the two is measured changes the answer
    (``docs/pockets/p0-review.md``), so both are run and both are reported.
    """
    gone = np.zeros(s.n_residues, dtype=bool)
    gone[ligand_residues(s, entry.ligand)] = True
    if keep_hetero:
        kept_kind = s.res_kind[s.residue_of] != WATER
    else:
        kept_kind = np.isin(s.atom_kind, RECEPTOR_KINDS)
    return s.subset(kept_kind & ~gone[s.residue_of])


def ours(s: Structure, options: Options) -> tuple[list[list[float]], list[int], float]:
    """Our pocket centers, best first, each one's alpha spheres, and how long it took."""
    started = time.perf_counter()
    found = find_pockets(s, options)
    took = time.perf_counter() - started
    return (
        [p.center.tolist() for p in found],
        [len(p.sphere_radius) for p in found],
        took,
    )


def fpocket_centers(s: Structure, binary: str) -> tuple[list[list[float]], list[int], float]:
    """fpocket's pocket centers in its own ranking, each one's alpha spheres, and how long it
    took.

    The centers are the means of each pocket's alpha sphere centers, read from the
    ``pocket<N>_vert.pqr`` files its run writes; ``N`` is its own rank, counting from one.
    Only the file's coordinates are read: no fpocket source is read anywhere in this project.
    """
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        target = work / "receptor.pdb"
        target.write_text(io.to_text(s, io.PDB))
        started = time.perf_counter()
        done = subprocess.run(
            [binary, "-f", str(target)], capture_output=True, text=True, check=False
        )
        took = time.perf_counter() - started
        if done.returncode != 0:
            raise SystemExit(f"fpocket failed: {done.stderr.strip() or done.stdout.strip()}")
        pockets = work / "receptor_out" / "pockets"
        if not pockets.is_dir():
            raise SystemExit(f"fpocket wrote no pockets folder in {work}")
        centers: list[tuple[int, list[float], int]] = []
        for vert in pockets.glob("pocket*_vert.pqr"):
            rank = int("".join(c for c in vert.stem.split("_")[0] if c.isdigit()))
            points = [
                [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                for line in vert.read_text().splitlines()
                if line.startswith(("ATOM", "HETATM"))
            ]
            if points:
                centers.append((rank, np.asarray(points).mean(axis=0).tolist(), len(points)))
        centers.sort()
        return (
            [center for _rank, center, _n in centers],
            [n for _rank, _center, n in centers],
            took,
        )


def kept(keep_hetero: bool) -> str:
    """What the two conditions' files and columns are called."""
    return "keep" if keep_hetero else "strip"


def step_run(args) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    binary = args.fpocket or shutil.which("fpocket")
    if args.engine == "fpocket" and not binary:
        raise SystemExit("fpocket is not on the path: give --fpocket <path to the binary>")
    keep_hetero = args.hetero == "keep"
    path = OUT / f"{args.engine}-{kept(keep_hetero)}.json"
    done = json.loads(path.read_text()) if path.exists() and not args.again else {}
    options = Options(
        join=args.join,
        fewest_spheres=args.fewest,
        rejoin=args.rejoin,
        rejoin_touches=args.touches,
        rejoin_under=args.under,
        keep_hetero=keep_hetero,
    )
    for entry in read_set():
        code = entry.code
        if code in done:
            print(f"{code}: already run")
            continue
        receptor = apo(load(code), entry, keep_hetero)
        if args.engine == "ours":
            centers, spheres, took = ours(receptor, options)
        else:
            centers, spheres, took = fpocket_centers(receptor, binary)
        done[code] = {
            "centers": centers,
            "spheres": spheres,
            "seconds": took,
            "residues": int(receptor.n_residues),
            "ligand": entry.ligand,
        }
        path.write_text(json.dumps(done, indent=1))
        print(f"{code}: {len(centers)} pockets in {took:.2f} s")


# -- score -----------------------------------------------------------------------------------
def rank_of_site(centers: list[list[float]], xyz: np.ndarray) -> tuple[int, float]:
    """Where the ligand's site comes in the ranking, from one, and the DCA of the pocket that
    came nearest it. The rank is 0 when nothing is within :data:`DCA`."""
    if not centers:
        return 0, float("inf")
    apart = np.linalg.norm(np.asarray(centers)[:, None, :] - xyz[None, :, :], axis=2).min(axis=1)
    best = int(np.argmin(apart))
    return (best + 1 if apart[best] <= DCA else 0), float(apart[best])


def biggest_first(found: dict) -> list[list[float]]:
    """The run's pocket centers re-ranked by their number of alpha spheres, which is the rule
    ``find_pockets`` ranks by: it tells a difference in the clustering from a difference in the
    ranking, fpocket 4 ranking by its own trained score instead."""
    order = sorted(zip(found["spheres"], found["centers"], strict=True), key=lambda p: -p[0])
    return [center for _spheres, center in order]


def _rates(ranks: list[tuple[int, int]]) -> dict[str, float]:
    """Success rates as percentages, from (rank, ligands) pairs.

    *Top-n* and *Top-(n+2)* count the entry's ligands, which is this script's measure; *Top-1*
    and *Top-3* ignore them, which is what the pocket-detection papers report, so that the
    numbers here can be read beside theirs.
    """
    if not ranks:
        return {"Top-n": 0.0, "Top-n+2": 0.0, "Top-1": 0.0, "Top-3": 0.0}

    def share(hit: Callable[[int, int], bool]) -> float:
        return 100.0 * sum(1 for rank, n in ranks if hit(rank, n)) / len(ranks)

    return {
        "Top-n": share(lambda rank, n: 0 < rank <= n),
        "Top-n+2": share(lambda rank, n: 0 < rank <= n + RELAXED),
        "Top-1": share(lambda rank, _n: rank == 1),
        "Top-3": share(lambda rank, _n: 0 < rank <= 3),
    }


def step_score(args) -> None:
    runs: dict[str, dict] = {}
    for keep_hetero in (False, True):
        for engine in ("ours", "fpocket"):
            path = OUT / f"{engine}-{kept(keep_hetero)}.json"
            if path.exists():
                runs[f"{engine} {kept(keep_hetero)}"] = json.loads(path.read_text())
    if not runs:
        raise SystemExit(f"nothing in {OUT}: run `run` first")
    entries = read_set()
    print(f"\n{len(entries)} structures, DCA <= {DCA} A; a missed site's own DCA in brackets\n")
    header = f"{'entry':6s} {'ligand':8s} {'n':>3s}"
    for label in runs:
        header += f" | {label:>14s} {'res':>5s} {'s':>5s}"
    print(header)
    print("-" * len(header))
    ranks: dict[str, list[tuple[int, int]]] = {label: [] for label in runs}
    by_spheres: dict[str, list[tuple[int, int]]] = {label: [] for label in runs}
    seconds: dict[str, list[tuple[int, float]]] = {label: [] for label in runs}
    for entry in entries:
        code = entry.code
        if any(code not in found for found in runs.values()):
            continue
        xyz, copies = site_xyz(load(code), entry)
        row = f"{code:6s} {entry.ligand:8s} {copies:3d}"
        for label, found in runs.items():
            got = found[code]
            rank, apart = rank_of_site(got["centers"], xyz)
            ranks[label].append((rank, copies))
            by_spheres[label].append((rank_of_site(biggest_first(got), xyz)[0], copies))
            seconds[label].append((int(got["residues"]), float(got["seconds"])))
            said = str(rank) if rank else f"missed [{apart:.1f}]"
            row += f" | {said:>14s} {got['residues']:5d} {got['seconds']:5.2f}"
        print(row)
    measures = list(_rates([]))
    print("\nSuccess rates (%), each engine in its own ranking and re-ranked by sphere count")
    print(f"{'run':26s}" + "".join(f"{m:>9s}" for m in measures))
    rates = {label: _rates(ranks[label]) for label in runs}
    for label, rate in rates.items():
        print(f"{label:26s}" + "".join(f"{rate[m]:9.1f}" for m in measures))
        spheres = _rates(by_spheres[label])
        print(f"{label + ', by spheres':26s}" + "".join(f"{spheres[m]:9.1f}" for m in measures))
    for keep_hetero in (False, True):
        pair = [f"{engine} {kept(keep_hetero)}" for engine in ("ours", "fpocket")]
        if any(label not in rates for label in pair):
            continue
        mine, theirs = (rates[label] for label in pair)
        print("\nWith the hetero atoms kept" if keep_hetero else "\nWith the hetero atoms stripped")
        for gate, measure in (("P0-a", "Top-n"), ("P0-b", "Top-1")):
            apart = mine[measure] - theirs[measure]
            print(
                f"{gate}  {measure} ours - fpocket: {apart:+.1f} points "
                f"(gate: ours no more than 5 points below)"
            )
    print("\nP0-c  speed")
    for label in runs:
        pairs = seconds[label]
        small = [t for n, t in pairs if n <= SMALL]
        large = [t for n, t in pairs if n >= LARGE]
        worst_small = f"{max(small):.2f} s" if small else "none in the set"
        worst_large = f"{max(large):.2f} s" if large else "none in the set"
        print(f"{label:16s} worst <= {SMALL} residues: {worst_small};  >= {LARGE}: {worst_large}")


# -- drug ------------------------------------------------------------------------------------
#: candidate polarity tables (POCKET_PLAN's first gap): which residues the druggability model
#: counts as polar. The paper cites a web page, not a journal, and the scales disagree over
#: exactly C, W, Y, G and H, so the candidates are the classic set and those five, added or
#: dropped one at a time. Measured against the integer polarity score fpocket reports.
POLAR_SETS: dict[str, frozenset[str]] = {
    "classic": frozenset({"ARG", "ASN", "ASP", "GLN", "GLU", "HIS", "LYS", "SER", "THR"}),
    "+ TYR": frozenset({"ARG", "ASN", "ASP", "GLN", "GLU", "HIS", "LYS", "SER", "THR", "TYR"}),
    "+ TYR CYS": frozenset(
        {"ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "HIS", "LYS", "SER", "THR", "TYR"}
    ),
    "+ TYR CYS TRP": frozenset(
        {"ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "HIS", "LYS", "SER", "THR", "TRP", "TYR"}
    ),
    "+ TYR TRP": frozenset(
        {"ARG", "ASN", "ASP", "GLN", "GLU", "HIS", "LYS", "SER", "THR", "TRP", "TYR"}
    ),
    "+ CYS": frozenset({"ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "HIS", "LYS", "SER", "THR"}),
    "- HIS": frozenset({"ARG", "ASN", "ASP", "GLN", "GLU", "LYS", "SER", "THR"}),
    "charged only": frozenset({"ARG", "ASP", "GLU", "LYS", "HIS"}),
    "+ TYR CYS TRP GLY": frozenset(
        {"ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "LYS", "SER", "THR", "TRP", "TYR"}
    ),
}


def _over_max(values: list[float]) -> list[float]:
    most = max(values, default=0.0)
    return [0.0 for _ in values] if most <= 0.0 else [v / most for v in values]


def _min_max(values: list[float]) -> list[float]:
    low, high = min(values, default=0.0), max(values, default=0.0)
    if high <= low:
        return [0.0 for _ in values]
    return [(v - low) / (high - low) for v in values]


def _z_score(values: list[float]) -> list[float]:
    if not values:
        return []
    spread = float(np.std(values))
    middle = float(np.mean(values))
    return [0.0 for _ in values] if spread <= 0 else [(v - middle) / spread for v in values]


def _as_they_are(values: list[float]) -> list[float]:
    return list(values)


#: candidate readings of "normalized compared to other binding pockets on the same protein"
#: (POCKET_PLAN's second gap). The paper never gives the formula; the raw values are the
#: control, to show that some normalization is needed at all.
NORMALIZATIONS: dict[str, Callable[[list[float]], list[float]]] = {
    "over max": _over_max,
    "min-max": _min_max,
    "z-score": _z_score,
    "raw": _as_they_are,
}


def fpocket_pockets(s: Structure, binary: str) -> list[dict]:
    """Every pocket of one fpocket run: the descriptors and the druggability score it reports,
    and the residues lining it.

    The descriptors come from ``receptor_info.txt`` and the residues from each pocket's own
    ``pocket<N>_atm.pdb``, both of them output files. No fpocket source is read anywhere in
    this project (`docs/DECISIONS.md`): its numbers are the labels this step fits against.
    """
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        target = work / "receptor.pdb"
        target.write_text(io.to_text(s, io.PDB))
        done = subprocess.run(
            [binary, "-f", str(target)], capture_output=True, text=True, check=False
        )
        if done.returncode != 0:
            raise SystemExit(f"fpocket failed: {done.stderr.strip() or done.stdout.strip()}")
        out = work / "receptor_out"
        reported = _info(out / "receptor_info.txt")
        found = []
        for rank in sorted(reported):
            residues = _lining(out / "pockets" / f"pocket{rank}_atm.pdb")
            found.append({**reported[rank], "rank": rank, "residues": residues})
        return found


def _info(path: Path) -> dict[int, dict]:
    """What ``receptor_info.txt`` says about each pocket, by its rank."""
    if not path.exists():
        raise SystemExit(f"fpocket wrote no {path.name}")
    wanted = {
        "druggability score": "drug",
        "mean local hydrophobic density": "density",
        "hydrophobicity score": "hydrophobicity",
        "polarity score": "polarity",
        "number of alpha spheres": "spheres",
        "apolar alpha sphere proportion": "apolar_share",
    }
    found: dict[int, dict] = {}
    rank = 0
    for line in path.read_text().splitlines():
        text = line.strip()
        if text.lower().startswith("pocket "):
            rank = int(text.split()[1])
            found[rank] = {}
            continue
        if ":" not in text or not rank:
            continue
        key, value = text.split(":", 1)
        name = wanted.get(key.strip().lower())
        if name is not None:
            found[rank][name] = float(value.strip())
    missing = [rank for rank, one in found.items() if len(one) != len(wanted)]
    if missing:
        raise SystemExit(f"{path.name}: pockets {missing} report less than this step reads")
    return found


def _lining(path: Path) -> list[str]:
    """The residues of one pocket's ``_atm.pdb``, each counted once, in the file's order."""
    if not path.exists():
        raise SystemExit(f"fpocket wrote no {path.name}")
    seen: dict[tuple[str, str], str] = {}
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        key = (line[21], line[22:27].strip())
        seen.setdefault(key, line[17:20].strip())
    return list(seen.values())


def step_site(args) -> None:
    """What our own score says about the pocket the ligand is actually in.

    The model is read as a reading of the published one, so what matters in the app is not that
    it tracks fpocket pocket for pocket but that it tells the ligand's site from the rest of the
    protein's pockets. Both are reported; this is the second.
    """
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "ours-drug.json"
    done = json.loads(path.read_text()) if path.exists() and not args.again else {}
    options = Options()
    for entry in read_set():
        code = entry.code
        if code in done:
            continue
        s = load(code)
        xyz, _copies = site_xyz(s, entry)
        found = find_pockets(apo(s, entry), options)
        rank, _apart = rank_of_site([p.center.tolist() for p in found], xyz)
        done[code] = {
            "site": rank,  # from one; 0 when no pocket is within DCA of the ligand
            "druggability": [p.measures["druggability"] for p in found],
            "spheres": [p.measures["spheres"] for p in found],
        }
        path.write_text(json.dumps(done, indent=1))
        print(f"{code}: {len(found)} pockets, the ligand's site ranked {rank or '-'}")
    sites, others, above = [], [], 0
    for one in done.values():
        scores = one["druggability"]
        if not one["site"] or not scores:
            continue
        mine = scores[one["site"] - 1]
        sites.append(mine)
        others.extend(scores[: one["site"] - 1] + scores[one["site"] :])
        above += mine >= score.DRUGGABLE
    print(
        f"\nthe ligand's own site, where a pocket was found within {DCA:.0f} Å of it "
        f"({len(sites)} of {len(done)} entries):"
    )
    print(f"  median druggability {np.median(sites):.3f}, at or above {score.DRUGGABLE}: "
          f"{above}/{len(sites)} ({above / len(sites):.0%})")  # fmt: skip
    print(
        f"  every other pocket of those proteins ({len(others)}): median "
        f"{np.median(others):.3f}, at or above: "
        f"{sum(1 for v in others if v >= score.DRUGGABLE) / len(others):.0%}"
    )


def step_drug(args) -> None:
    """Settle the druggability model's two open questions against fpocket's own numbers."""
    OUT.mkdir(parents=True, exist_ok=True)
    binary = args.fpocket or shutil.which("fpocket")
    if not binary:
        raise SystemExit("fpocket is not on the path: give --fpocket <path to the binary>")
    path = OUT / "fpocket-drug.json"
    done = json.loads(path.read_text()) if path.exists() and not args.again else {}
    for entry in read_set():
        code = entry.code
        if code in done:
            print(f"{code}: already run")
            continue
        found = fpocket_pockets(apo(load(code), entry), binary)
        done[code] = found
        path.write_text(json.dumps(done, indent=1))
        print(f"{code}: {len(found)} pockets")
    _drug_tables(done)


def _drug_tables(done: dict[str, list[dict]]) -> None:
    pockets = [one for found in done.values() for one in found]
    if not pockets:
        raise SystemExit("no pockets to measure on")
    print(f"\n{len(pockets)} pockets of {len(done)} structures\n")

    print("the hydrophobicity score, against Monera's scale over the lining residues")
    apart = [abs(score.hydrophobicity(one["residues"]) - one["hydrophobicity"]) for one in pockets]
    close = [d for d in apart if d <= 0.05]
    print(
        f"  mean |difference| {np.mean(apart):6.3f}   within 0.05: "
        f"{len(close) / len(apart):.1%}   worst {max(apart):.3f}\n"
    )

    print("gap 1: which residues are polar (exact match of fpocket's integer polarity score)")
    print(f"  {'candidate':20s} {'exact':>8s} {'mean |diff|':>12s} {'worst':>7s}")
    for name, polar in POLAR_SETS.items():
        diffs = [abs(score.polarity(one["residues"], polar) - one["polarity"]) for one in pockets]
        exact = sum(1 for d in diffs if d == 0) / len(diffs)
        print(f"  {name:20s} {exact:7.1%} {np.mean(diffs):12.2f} {max(diffs):7.0f}")

    best = min(
        POLAR_SETS,
        key=lambda name: np.mean(
            [
                abs(score.polarity(one["residues"], POLAR_SETS[name]) - one["polarity"])
                for one in pockets
            ]  # fmt: skip
        ),
    )
    print(f"\ngap 2: what “normalized” means (the polarity table above: {best})")
    print(
        f"  {'candidate':12s} {'mean |diff|':>12s} {'within 0.05':>12s} {'same side of 0.5':>17s}"
    )
    for name, how in NORMALIZATIONS.items():
        diffs, agree = [], []
        for found in done.values():
            if not found:
                continue
            density = how([float(one["density"]) for one in found])
            polar = how([float(one["polarity"]) for one in found])
            for one, d1, d3 in zip(found, density, polar, strict=True):
                ours = score.drug_score(d1, float(one["hydrophobicity"]), d3)
                diffs.append(abs(ours - float(one["drug"])))
                agree.append((ours >= score.DRUGGABLE) == (float(one["drug"]) >= score.DRUGGABLE))
        within = sum(1 for d in diffs if d <= 0.05) / len(diffs)
        print(f"  {name:12s} {np.mean(diffs):12.3f} {within:11.1%} {sum(agree) / len(agree):16.1%}")


# -- sweep -----------------------------------------------------------------------------------
#: the share of a protein's residues a single pocket may line before it has swallowed the
#: protein rather than found a cavity in it (`docs/POCKET_PLAN.md`, the second pass)
SWALLOWED = 0.25


def _combinations(args) -> list[Options]:
    """Every option set the sweep's lists ask for, in the order they were given."""
    return [
        Options(
            join=join,
            fewest_spheres=fewest,
            rejoin=rejoin,
            rejoin_touches=touches,
            rejoin_under=under,
            keep_hetero=args.hetero == "keep",
        )
        for join in args.join
        for fewest in args.fewest
        for rejoin in args.rejoin
        for touches in args.touches
        for under in args.under
    ]


#: Å: how near one of fpocket's pocket centers must come to one of our alpha spheres to count as
#: lying inside our pocket
INSIDE = 2.0


def step_merge(args) -> None:
    """How our clusters line up with fpocket's, one option set a row.

    The question is whether `cluster.merge_touching` joins what fpocket keeps apart: a pocket of
    ours that holds two or more of fpocket's pocket centers has merged two of its sites. Beside
    it, what any such change would cost: the site-finding rates P0's gates are written on, and
    what the ligand's own site then scores for druggability, which is what asked the question
    (`docs/pockets/p3-review.md`).

    fpocket's own run is the cached one (`out/fpocket-strip.json`), so this step needs no
    fpocket binary and compares against the very run P0 was measured against.
    """
    cached = OUT / "fpocket-strip.json"
    if not cached.exists():
        raise SystemExit(f"no fpocket run at {cached}: run `run --engine fpocket` first")
    theirs_all = json.loads(cached.read_text())
    loaded = []
    for entry in read_set():
        if entry.code not in theirs_all:
            continue
        structure = load(entry.code)
        xyz, copies = site_xyz(structure, entry)
        theirs = np.asarray(theirs_all[entry.code]["centers"], dtype=float).reshape(-1, 3)
        loaded.append((entry, apo(structure, entry), xyz, copies, theirs))
    print(f"\n{len(loaded)} structures, stripped, against the cached fpocket run\n")
    measures = list(_rates([]))
    head = f"{'join':>5s} {'fewest':>6s} {'rejoin':>6s} {'touch':>5s} {'under':>5s}"
    head += "".join(f"{m:>9s}" for m in measures)
    head += f" {'merged':>7s} {'theirs in':>10s} {'ours÷theirs':>12s} {'site drug':>10s}"
    print(head)
    print("-" * len(head))
    for options in _combinations(args):
        ranks: list[tuple[int, int]] = []
        merged = covered = their_total = 0
        ratios: list[float] = []
        site_scores: list[float] = []
        for _entry, receptor, xyz, copies, theirs in loaded:
            found = list(find_pockets(receptor, options))
            rank, _apart = rank_of_site([p.center.tolist() for p in found], xyz)
            ranks.append((rank, copies))
            if rank:
                site_scores.append(found[rank - 1].measures["druggability"])
            their_total += len(theirs)
            for pocket in found:
                spheres = np.asarray(pocket.sphere_xyz, dtype=float).reshape(-1, 3)
                if not len(spheres) or not len(theirs):
                    continue
                near = np.linalg.norm(theirs[:, None, :] - spheres[None, :, :], axis=-1).min(axis=1)
                held = int((near <= INSIDE).sum())
                if held >= 2:
                    merged += 1
                    covered += held
                elif held == 1:
                    j = int(np.argmin(near))
                    their_spheres = (
                        float(theirs_all[_entry.code]["spheres"][j])
                        if ("spheres" in theirs_all[_entry.code])
                        else 0.0
                    )
                    if their_spheres > 0:
                        ratios.append(pocket.measures["spheres"] / their_spheres)
        rate = _rates(ranks)
        row = (
            f"{options.join:5.2f} {options.fewest_spheres:6d} {options.rejoin:6.2f} "
            f"{options.rejoin_touches:5d} {options.rejoin_under:5d}"
        )
        row += "".join(f"{rate[m]:9.1f}" for m in measures)
        ratio = float(np.median(ratios)) if ratios else float("nan")
        row += (
            f" {merged:7d} {covered}/{their_total:>5d} {ratio:12.2f} "
            f"{float(np.median(site_scores)) if site_scores else float('nan'):10.3f}"
        )
        print(row)
    print(
        f"\nmerged: our pockets holding two or more of fpocket's centers (within {INSIDE:.0f} Å "
        f"of one of our spheres); theirs in: how many of fpocket's pockets those swallow, of all "
        f"of them; ours÷theirs: the median sphere count where one of ours holds one of theirs; "
        f"site drug: the median druggability of the ligand's own site"
    )


def step_sweep(args) -> None:
    """Our engine over the whole set, once per option set, scored in memory.

    This is how a clustering change is judged: the rates of :func:`step_score`, and beside them
    how many pockets an entry came back with and how much of a protein the greediest pocket
    lined — the second pass that was removed welded the surface together, and that last column
    is what says so in a line (`docs/POCKET_PLAN.md`).
    """
    entries = read_set()
    print(f"\n{len(entries)} structures, hetero {args.hetero}, DCA <= {DCA} A\n")
    loaded = []
    for entry in entries:
        structure = load(entry.code)
        xyz, copies = site_xyz(structure, entry)
        loaded.append((entry, apo(structure, entry, args.hetero == "keep"), xyz, copies))
    measures = list(_rates([]))
    head = f"{'join':>5s} {'fewest':>6s} {'rejoin':>6s} {'touch':>5s} {'under':>5s}"
    head += "".join(f"{m:>9s}" for m in measures)
    head += f" {'pockets':>8s} {'swallowed':>10s} {'worst':>6s} {'s':>6s}"
    print(head)
    print("-" * len(head))
    for options in _combinations(args):
        ranks: list[tuple[int, int]] = []
        counts: list[int] = []
        greediest = 0.0
        swallowed = 0
        started = time.perf_counter()
        for _entry, receptor, xyz, copies in loaded:
            found = find_pockets(receptor, options)
            ranks.append((rank_of_site([p.center.tolist() for p in found], xyz)[0], copies))
            counts.append(len(found))
            share = max(
                (p.measures["lining_residues"] / max(receptor.n_residues, 1) for p in found),
                default=0.0,
            )
            greediest = max(greediest, share)
            swallowed += share > SWALLOWED
        took = time.perf_counter() - started
        rate = _rates(ranks)
        row = (
            f"{options.join:5.2f} {options.fewest_spheres:6d} {options.rejoin:6.2f} "
            f"{options.rejoin_touches:5d} {options.rejoin_under:5d}"
        )
        row += "".join(f"{rate[m]:9.1f}" for m in measures)
        row += f" {np.median(counts):8.1f} {swallowed:10d} {greediest:6.2f} {took:6.1f}"
        print(row)
    print(
        f"\npockets: the median an entry; swallowed: entries with a pocket lining over "
        f"{SWALLOWED:.0%} of the protein; worst: the greediest such share anywhere in the set"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    steps.add_parser("fetch")
    p_run = steps.add_parser("run")
    p_run.add_argument("--engine", required=True, choices=["ours", "fpocket"])
    p_run.add_argument(
        "--hetero",
        default="strip",
        choices=["strip", "keep"],
        help="strip: the polymer alone; keep: the cofactors, ions and glycans too",
    )
    p_run.add_argument("--fpocket", default="", help="path to the fpocket binary")
    p_run.add_argument("--join", type=float, default=Options().join)
    p_run.add_argument("--fewest", type=int, default=Options().fewest_spheres)
    p_run.add_argument("--rejoin", type=float, default=Options().rejoin)
    p_run.add_argument("--touches", type=int, default=Options().rejoin_touches)
    p_run.add_argument("--under", type=int, default=Options().rejoin_under)
    p_run.add_argument("--again", action="store_true", help="redo what is already done")
    steps.add_parser("score")
    p_drug = steps.add_parser("drug")
    p_drug.add_argument("--fpocket", default="", help="path to the fpocket binary")
    p_drug.add_argument("--again", action="store_true", help="redo what is already done")
    p_site = steps.add_parser("site")
    p_site.add_argument("--again", action="store_true", help="redo what is already done")
    p_merge = steps.add_parser("merge")
    p_merge.add_argument("--hetero", default="strip", choices=["strip", "keep"])
    p_merge.add_argument("--join", type=float, nargs="+", default=[Options().join])
    p_merge.add_argument("--fewest", type=int, nargs="+", default=[Options().fewest_spheres])
    p_merge.add_argument("--rejoin", type=float, nargs="+", default=[Options().rejoin])
    p_merge.add_argument("--touches", type=int, nargs="+", default=[Options().rejoin_touches])
    p_merge.add_argument("--under", type=int, nargs="+", default=[Options().rejoin_under])
    p_sweep = steps.add_parser("sweep")
    p_sweep.add_argument("--hetero", default="strip", choices=["strip", "keep"])
    p_sweep.add_argument("--join", type=float, nargs="+", default=[Options().join])
    p_sweep.add_argument("--fewest", type=int, nargs="+", default=[Options().fewest_spheres])
    p_sweep.add_argument("--rejoin", type=float, nargs="+", default=[Options().rejoin])
    p_sweep.add_argument("--touches", type=int, nargs="+", default=[Options().rejoin_touches])
    p_sweep.add_argument("--under", type=int, nargs="+", default=[Options().rejoin_under])
    args = parser.parse_args()
    {
        "fetch": step_fetch,
        "run": step_run,
        "score": step_score,
        "drug": step_drug,
        "site": step_site,
        "merge": step_merge,
        "sweep": step_sweep,
    }[args.step](args)


if __name__ == "__main__":
    main()
