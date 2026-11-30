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
"""Alignment A3's structure gate: Cα coordinates for the BALIS and SABRE sequences.

The benchmark sets hold sequences only. Their names give the PDB entry and chain (BALIS
``1j46_A``, SABRE's SCOP domains ``d1gtea1``), so each entry is fetched from RCSB (CC0; an
obsolete one from wwPDB's obsolete archive) and only each chain's modelled amino acids and
their Cα are kept, in ``samples/align/structures/<id>.json`` (local, never committed). A
benchmark sequence is matched to the best chain by a local alignment; it counts as having a
structure when at least :data:`COVERAGE` of its residues map onto a residue with the same
letter, and a family counts when every one of its sequences does.

    python scripts/review/align_structures.py fetch --set sabre --half train
    python scripts/review/align_structures.py coverage --set sabre --half train
"""

from __future__ import annotations

import argparse
import gzip
import json
import ssl
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import align_bench as bench

STRUCTURES = bench.ROOT / "structures"
SOURCES = (
    "https://files.rcsb.org/download/{id}.cif.gz",
    "https://files.wwpdb.org/pub/pdb/data/structures/obsolete/mmCIF/{mid}/{id}.cif.gz",
)
#: the share of a sequence's residues that must map onto a same-letter modelled residue
COVERAGE = 0.95
HEADERS = {"User-Agent": "chemsuite-align-bench/1.0"}


def entry_and_chain(name: str) -> tuple[str, str]:
    """``1j46_A`` -> ("1j46", "A"); ``1aab_`` -> ("1aab", ""); ``d1gtea1`` -> ("1gte", "A");
    a SCOP ``_`` or ``.`` chain means any."""
    if name.startswith("d") and len(name) >= 7 and name[4] != "_":
        chain = name[5]
        return name[1:5].lower(), "" if chain in "_." else chain.upper()
    entry, _, chain = name.partition("_")
    return entry[:4].lower(), chain


def names(set_name: str, half: str) -> set[str]:
    return {
        n
        for f in bench.ids(set_name, half)
        for n in bench.read_fasta(bench.BENCH / set_name / "in" / f)
    }


def _context() -> ssl.SSLContext:
    try:
        import certifi

        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        return ssl.create_default_context()


def _download(entry: str) -> bytes | None:
    context = _context()
    for source in SOURCES:
        url = source.format(id=entry, mid=entry[1:3])
        for attempt in range(3):
            try:
                request = urllib.request.Request(url, headers=HEADERS)
                with urllib.request.urlopen(request, timeout=60, context=context) as reply:
                    return gzip.decompress(reply.read())
            except urllib.error.HTTPError as error:
                if error.code == 404:
                    break
                time.sleep(2 + 4 * attempt)
            except (urllib.error.URLError, TimeoutError):
                time.sleep(2 + 4 * attempt)
    return None


def _chains(text: bytes) -> dict[str, list]:
    """Each chain's modelled amino acids (one letter each) and their Cα, first model."""
    import gemmi

    st = gemmi.read_structure_string(text.decode("utf-8", "replace"), format=gemmi.CoorFormat.Mmcif)
    out: dict[str, list] = {}
    for chain in st[0]:
        letters, xyz = [], []
        for residue in chain:
            info = gemmi.find_tabulated_residue(residue.name)
            if info is None or not info.is_amino_acid():
                continue
            ca = residue.find_atom("CA", "*")
            if ca is None:
                continue
            code = info.one_letter_code.upper()
            letters.append(code if code.strip() else "X")
            xyz.append([round(ca.pos.x, 3), round(ca.pos.y, 3), round(ca.pos.z, 3)])
        if letters and chain.name not in out:
            out[chain.name] = ["".join(letters), xyz]
    return out


def _fetch_one(entry: str) -> str:
    path = STRUCTURES / f"{entry}.json"
    if path.exists():
        return "cached"
    raw = _download(entry)
    chains = _chains(raw) if raw is not None else {}
    path.write_text(json.dumps(chains))
    return "ok" if chains else "missing"


def fetch(set_name: str, half: str) -> None:
    STRUCTURES.mkdir(parents=True, exist_ok=True)
    entries = sorted({entry_and_chain(n)[0] for n in names(set_name, half)})
    counts: dict[str, int] = {}
    with ThreadPoolExecutor(4) as pool:
        for n, status in enumerate(pool.map(_fetch_one, entries), 1):
            counts[status] = counts.get(status, 0) + 1
            if n % 100 == 0 or n == len(entries):
                print(f"{set_name} {half}: {n}/{len(entries)} {counts}", flush=True)


@cache
def _entry(entry: str) -> dict[str, list]:
    path = STRUCTURES / f"{entry}.json"
    return json.loads(path.read_text()) if path.exists() else {}


def anchors(name: str, sequence: str) -> np.ndarray | None:
    """(len(sequence), 3) the Cα of each residue of a benchmark sequence (NaN where none), or
    None when under :data:`COVERAGE` of it maps onto a same-letter residue."""
    from chemsuite.macromolecule.align import pairwise

    entry, wanted = entry_and_chain(name)
    seq = sequence.upper()
    best: tuple[int, np.ndarray] | None = None
    for chain, (letters, xyz) in _entry(entry).items():
        if wanted and chain != wanted:
            continue
        found = pairwise.align(seq, letters, mode=pairwise.LOCAL)
        both = (found.a >= 0) & (found.b >= 0)
        a, b = found.a[both], found.b[both]
        same = np.array([seq[i] == letters[j] for i, j in zip(a, b, strict=True)], bool)
        out = np.full((len(seq), 3), np.nan)
        if same.any():
            out[a[same]] = np.asarray(xyz, dtype=np.float64)[b[same]]
        if best is None or same.sum() > best[0]:
            best = (int(same.sum()), out)
    if best is None or best[0] < COVERAGE * len(seq):
        return None
    return best[1]


def family_anchors(set_name: str, family: str) -> list[np.ndarray] | None:
    """Every sequence's anchors in a family, or None unless every one maps."""
    seqs = bench.read_fasta(bench.BENCH / set_name / "in" / family)
    out = []
    for name, sequence in seqs.items():
        found = anchors(name, sequence)
        if found is None:
            return None
        out.append(found)
    return out


def coverage(set_name: str, half: str) -> None:
    families = bench.ids(set_name, half)
    full = [f for f in families if family_anchors(set_name, f) is not None]
    print(f"{set_name} {half}: {len(full)} of {len(families)} families have every sequence's "
          f"structure")  # fmt: skip
    (bench.ROOT / f"structured-{set_name}-{half or 'all'}.txt").write_text("\n".join(full) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    parser.add_argument("step", choices=["fetch", "coverage"])
    parser.add_argument("--set", required=True, choices=["bali3pdb", "sabre"])
    parser.add_argument("--half", default="", choices=["", "train", "test"])
    args = parser.parse_args()
    (fetch if args.step == "fetch" else coverage)(args.set, args.half)


if __name__ == "__main__":
    main()
