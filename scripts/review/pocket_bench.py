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
  five-character component code), ``#`` comments ignored. **The script ships no set of its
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
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from chemsuite.apps.viewer.ligands import molecules  # noqa: E402
from chemsuite.apps.viewer.pockets import Options, find_pockets  # noqa: E402
from chemsuite.apps.viewer.pockets.find import RECEPTOR_KINDS  # noqa: E402
from chemsuite.apps.viewer.structure import fetch as fetching  # noqa: E402
from chemsuite.apps.viewer.structure import io  # noqa: E402
from chemsuite.apps.viewer.structure.model import Structure  # noqa: E402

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


def read_set() -> list[tuple[str, str]]:
    """The benchmark set: (PDB id, ligand code) a line."""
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
        if len(parts) != 2:
            raise SystemExit(f"{SET}: “{line}” is not a PDB id and a ligand code")
        entries.append((parts[0].upper(), parts[1].upper()))
    if not entries:
        raise SystemExit(f"{SET} names no structure")
    return entries


def load(code: str) -> Structure:
    path = CIF / f"{code}.cif.gz"
    if not path.exists():
        raise SystemExit(f"{code} is not in {CIF}: run `fetch` first")
    return io.read(path)


def site_xyz(s: Structure, ligand: str) -> tuple[np.ndarray, int]:
    """Every atom of the named ligand, in every copy of it the entry holds."""
    wanted = [int(r) for r in molecules.ligand_residues(s) if str(s.res_name[r]).upper() == ligand]
    if not wanted:
        names = sorted({str(s.res_name[r]) for r in molecules.ligand_residues(s)})
        raise SystemExit(f"no ligand {ligand}: this entry has {names or 'none'}")
    return np.concatenate([s.xyz(0)[s.atoms_of(r)] for r in wanted]), len(wanted)


# -- fetch -----------------------------------------------------------------------------------
def step_fetch(args) -> None:
    CIF.mkdir(parents=True, exist_ok=True)
    for code, _ligand in read_set():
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
def ours(s: Structure, options: Options) -> tuple[list[list[float]], float]:
    """Our pocket centers, best first, and how long the search took."""
    started = time.perf_counter()
    found = find_pockets(s, options)
    took = time.perf_counter() - started
    return [p.center.tolist() for p in found], took


def fpocket_centers(s: Structure, binary: str) -> tuple[list[list[float]], float]:
    """fpocket's pocket centers, in its own ranking, and how long it took.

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
        centers: list[tuple[int, list[float]]] = []
        for vert in pockets.glob("pocket*_vert.pqr"):
            rank = int("".join(c for c in vert.stem.split("_")[0] if c.isdigit()))
            points = [
                [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                for line in vert.read_text().splitlines()
                if line.startswith(("ATOM", "HETATM"))
            ]
            if points:
                centers.append((rank, np.asarray(points).mean(axis=0).tolist()))
        centers.sort()
        return [center for _rank, center in centers], took


def step_run(args) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    binary = args.fpocket or shutil.which("fpocket")
    if args.engine == "fpocket" and not binary:
        raise SystemExit("fpocket is not on the path: give --fpocket <path to the binary>")
    path = OUT / f"{args.engine}.json"
    done = json.loads(path.read_text()) if path.exists() and not args.again else {}
    options = Options(join=args.join, fewest_spheres=args.fewest)
    for code, ligand in read_set():
        if code in done:
            print(f"{code}: already run")
            continue
        s = load(code)
        # ours strips the hetero atoms itself; fpocket is handed the receptor already
        # stripped, so that both engines look at the same atoms
        receptor = s.subset(np.isin(s.atom_kind, RECEPTOR_KINDS))
        if args.engine == "ours":
            centers, took = ours(s, options)
        else:
            centers, took = fpocket_centers(receptor, binary)
        done[code] = {
            "centers": centers,
            "seconds": took,
            "residues": int(receptor.n_residues),
            "ligand": ligand,
        }
        path.write_text(json.dumps(done, indent=1))
        print(f"{code}: {len(centers)} pockets in {took:.2f} s")


# -- score -----------------------------------------------------------------------------------
def rank_of_site(centers: list[list[float]], xyz: np.ndarray) -> int:
    """Where the ligand's site comes in the ranking, from one; 0 if nothing is within DCA."""
    if not centers:
        return 0
    apart = np.linalg.norm(np.asarray(centers)[:, None, :] - xyz[None, :, :], axis=2).min(axis=1)
    best = int(np.argmin(apart))
    return best + 1 if apart[best] <= DCA else 0


def _rates(ranks: list[tuple[int, int]]) -> tuple[float, float, float]:
    """Top-n, Top-(n+2) and rank-1 success, as percentages, from (rank, ligands) pairs."""
    if not ranks:
        return 0.0, 0.0, 0.0
    top = [1 for rank, n in ranks if 0 < rank <= n]
    relaxed = [1 for rank, n in ranks if 0 < rank <= n + RELAXED]
    first = [1 for rank, _n in ranks if rank == 1]
    return (
        100.0 * len(top) / len(ranks),
        100.0 * len(relaxed) / len(ranks),
        100.0 * len(first) / len(ranks),
    )


def step_score(args) -> None:
    results = {}
    for engine in ("ours", "fpocket"):
        path = OUT / f"{engine}.json"
        if path.exists():
            results[engine] = json.loads(path.read_text())
    if not results:
        raise SystemExit(f"nothing in {OUT}: run `run` first")
    entries = read_set()
    print(f"\n{len(entries)} structures, DCA <= {DCA} A\n")
    header = f"{'entry':6s} {'lig':5s} {'res':>5s}"
    for engine in results:
        header += f" | {engine + ' rank':>12s} {'s':>6s}"
    print(header)
    print("-" * len(header))
    ranks: dict[str, list[tuple[int, int]]] = {engine: [] for engine in results}
    seconds: dict[str, list[tuple[int, float]]] = {engine: [] for engine in results}
    for code, ligand in entries:
        if any(code not in results[engine] for engine in results):
            continue
        s = load(code)
        xyz, copies = site_xyz(s, ligand)
        row = f"{code:6s} {ligand:5s} {s.n_residues:5d}"
        for engine, found in results.items():
            got = found[code]
            rank = rank_of_site(got["centers"], xyz)
            ranks[engine].append((rank, copies))
            seconds[engine].append((int(got["residues"]), float(got["seconds"])))
            row += f" | {(str(rank) if rank else 'missed'):>12s} {got['seconds']:6.2f}"
        print(row)
    print("\nSuccess rates (%)")
    print(f"{'engine':10s} {'Top-n':>8s} {'Top-n+2':>8s} {'rank 1':>8s}")
    for engine in results:
        top, relaxed, first = _rates(ranks[engine])
        print(f"{engine:10s} {top:8.1f} {relaxed:8.1f} {first:8.1f}")
    if len(results) == 2:
        a, b = (_rates(ranks[engine]) for engine in ("ours", "fpocket"))
        print(f"\nP0-a  Top-n ours - fpocket: {a[0] - b[0]:+.1f} points (gate: within 5)")
        print(f"P0-b  rank 1 ours - fpocket: {a[2] - b[2]:+.1f} points (gate: within 5)")
    print("\nP0-c  speed")
    for engine in results:
        pairs = seconds[engine]
        small = [t for n, t in pairs if n <= SMALL]
        large = [t for n, t in pairs if n >= LARGE]
        worst_small = f"{max(small):.2f} s" if small else "none in the set"
        worst_large = f"{max(large):.2f} s" if large else "none in the set"
        print(f"{engine:10s} worst <= {SMALL} residues: {worst_small};  >= {LARGE}: {worst_large}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    steps.add_parser("fetch")
    p_run = steps.add_parser("run")
    p_run.add_argument("--engine", required=True, choices=["ours", "fpocket"])
    p_run.add_argument("--fpocket", default="", help="path to the fpocket binary")
    p_run.add_argument("--join", type=float, default=Options().join)
    p_run.add_argument("--fewest", type=int, default=Options().fewest_spheres)
    p_run.add_argument("--again", action="store_true", help="redo what is already done")
    steps.add_parser("score")
    args = parser.parse_args()
    {"fetch": step_fetch, "run": step_run, "score": step_score}[args.step](args)


if __name__ == "__main__":
    main()
