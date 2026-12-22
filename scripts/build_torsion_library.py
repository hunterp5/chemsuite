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
"""Build the torsion library from the Crystallography Open Database (docs/TORSION_PLAN.md).

The source is COD's chemical structure collection (molecules.crystallography.net, CC0; Vaitkus
et al., J. Cheminform. 2023, 15, doi:10.1186/s13321-023-00780-2): one SDF with bonds and the
crystal's 3D coordinates per COD entry. Fetch it with rsync (``rsync -rt
rsync://molecules.crystallography.net/sdf/ <dir>``) and pack it into gzipped shards of
concatenated records first; the data is local and never committed.

Two steps::

    python scripts/build_torsion_library.py extract <shards dir> <work dir> [--jobs 8]
    python scripts/build_torsion_library.py build <work dir> <library.npz> [--min-count 20]
        [--kappa 30]

``extract`` reads every entry COD marks valid with no issues, splits it into components, keeps
organic components of 4 to 100 heavy atoms with a rotatable bond, and writes each torsion's keys
and angles per shard.
``build`` weights every compound (InChIKey connectivity block) to count once however many
entries and copies show it, holds out a tenth of the compounds by InChIKey (``holdout.npz`` in
the work dir, for scripts/review/torsion_bench.py), counts each angle and its mirror image
(keys carry no stereo), and writes the smoothed relative histograms of keys with at least
``--min-count`` observations.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from chemsuite.chem.torsions import histogram  # noqa: E402
from chemsuite.chem.torsions.bonds import dihedrals, torsions  # noqa: E402
from chemsuite.chem.torsions.keys import LEVELS  # noqa: E402
from chemsuite.chem.torsions.library import Library  # noqa: E402

ORGANIC = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}
MIN_HEAVY = 4
MAX_HEAVY = 100  # past drug size; sanitizing and InChI on the huge ones take minutes
HOLDOUT = 10  # one compound in ten


def _components(mol: Chem.Mol, stats: dict[str, int]):
    for frag in Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False):
        numbers = {a.GetAtomicNum() for a in frag.GetAtoms()}
        if not numbers <= ORGANIC:
            continue
        heavy = sum(a.GetAtomicNum() > 1 for a in frag.GetAtoms())
        if heavy < MIN_HEAVY or heavy > MAX_HEAVY:
            continue
        try:
            Chem.SanitizeMol(frag)
        except Chem.MolSanitizeException:  # a component RDKit cannot read is left out, counted
            stats["unsanitizable"] += 1
            continue
        if any(a.GetNumRadicalElectrons() for a in frag.GetAtoms()):
            continue
        yield frag


def extract_shard(path: Path, out: Path) -> dict:
    stats = dict.fromkeys(
        (
            "records",
            "unreadable",
            "invalid",
            "issues",
            "unsanitizable",
            "no_inchi",
            "components",
            "torsions",
        ),
        0,
    )
    comp_key, comp_entry, tors_comp = [], [], []
    obs = {"tors": [], "level": [], "key": [], "angle": [], "combos": []}
    with rdBase.BlockLogs(), gzip.open(path, "rb") as handle:
        for mol in Chem.ForwardSDMolSupplier(handle, sanitize=False, removeHs=False):
            stats["records"] += 1
            if mol is None:
                stats["unreadable"] += 1
                continue
            if mol.GetPropsAsDict().get("COD_SDF_VALIDITY_STATUS") not in (1, "1"):
                stats["invalid"] += 1
                continue
            if mol.HasProp("COD_SDF_ISSUES") and mol.GetProp("COD_SDF_ISSUES").strip():
                stats["issues"] += 1
                continue
            source = (
                mol.GetProp("COD_SDF_DATA_SOURCE_FILE").split(".")[0]
                if mol.HasProp("COD_SDF_DATA_SOURCE_FILE")
                else ""
            )
            entry = int(source) if source.isdigit() else 0
            for frag in _components(mol, stats):
                found = torsions(frag)
                if not found:
                    continue
                try:
                    key = Chem.MolToInchiKey(frag)[:14]
                except Chem.MolSanitizeException:
                    key = ""
                if not key:
                    stats["no_inchi"] += 1
                    continue
                c = len(comp_key)
                comp_key.append(key)
                comp_entry.append(entry)
                stats["components"] += 1
                xyz = np.asarray(frag.GetConformer().GetPositions(), np.float64)
                for t in found:
                    i = len(tors_comp)
                    tors_comp.append(c)
                    stats["torsions"] += 1
                    for level, k, quads in zip(LEVELS, t.keys, t.quads, strict=True):
                        angles = dihedrals(xyz, quads)
                        n = len(angles)
                        obs["tors"] += [i] * n
                        obs["level"] += [level] * n
                        obs["key"] += [k] * n
                        obs["angle"] += angles.tolist()
                        obs["combos"] += [n] * n
    np.savez_compressed(
        out,
        comp_key=np.array(comp_key, "U14"),
        comp_entry=np.array(comp_entry, np.int64),
        tors_comp=np.array(tors_comp, np.int32),
        obs_tors=np.array(obs["tors"], np.int32),
        obs_level=np.array(obs["level"], np.uint8),
        obs_key=np.array(obs["key"], np.uint64),
        obs_angle=np.array(obs["angle"], np.float32),
        obs_combos=np.array(obs["combos"], np.uint16),
    )
    return stats


def extract(shards: Path, work: Path, jobs: int) -> None:
    work.mkdir(parents=True, exist_ok=True)
    todo = [p for p in sorted(shards.glob("*.sdf.gz")) if not (work / f"{p.name}.npz").exists()]
    total: dict[str, int] = {}
    with ProcessPoolExecutor(jobs) as pool:
        futures = {pool.submit(extract_shard, p, work / f"{p.name}.npz"): p for p in todo}
        for done, future in enumerate(as_completed(futures), 1):
            stats = future.result()
            (work / f"{futures[future].name}.json").write_text(json.dumps(stats))
            print(f"{done}/{len(todo)} {futures[future].name} {stats}", flush=True)
    for path in work.glob("*.sdf.gz.json"):
        for k, v in json.loads(path.read_text()).items():
            total[k] = total.get(k, 0) + v
    (work / "extract.json").write_text(json.dumps(total, indent=1))
    print(total)


def _load(work: Path) -> dict[str, np.ndarray]:
    parts: dict[str, list[np.ndarray]] = {}
    comps = tors = 0
    for path in sorted(work.glob("*.sdf.gz.npz")):
        with np.load(path, allow_pickle=False) as d:
            for name in d.files:
                a = d[name]
                if name == "tors_comp":
                    a = a.astype(np.int64) + comps
                elif name == "obs_tors":
                    a = a.astype(np.int64) + tors
                parts.setdefault(name, []).append(a)
            comps += len(d["comp_key"])
            tors += len(d["tors_comp"])
    return {k: np.concatenate(v) for k, v in parts.items()}


def held_out(keys: np.ndarray) -> np.ndarray:
    return np.array(
        [hashlib.blake2b(k.encode(), digest_size=4).digest()[0] % HOLDOUT == 0 for k in keys]
    )


def build(work: Path, out: Path, min_count: float, kappa: float = histogram.KAPPA) -> None:
    d = _load(work)
    _, inverse, counts = np.unique(d["comp_key"], return_inverse=True, return_counts=True)
    comp_weight = 1.0 / counts[inverse]
    comp_out = held_out(d["comp_key"])
    tors_out = comp_out[d["tors_comp"]]
    obs_out = tors_out[d["obs_tors"]]
    weight = comp_weight[d["tors_comp"]][d["obs_tors"]] / d["obs_combos"]
    np.savez_compressed(
        work / "holdout.npz",
        **{k: d[k][obs_out] for k in ("obs_tors", "obs_level", "obs_key", "obs_angle")},
    )
    train = ~obs_out
    keys, idx = np.unique(d["obs_key"][train], return_inverse=True)
    w = weight[train]
    n = np.bincount(idx, weights=w, minlength=len(keys))
    keep = n >= min_count
    remap = np.full(len(keys), -1, np.int64)
    remap[keep] = np.arange(int(keep.sum()))
    rows = remap[idx]
    use = rows >= 0
    angles = d["obs_angle"][train][use].astype(np.float64)
    counts_m = np.zeros((int(keep.sum()), histogram.BINS), np.float64)
    np.add.at(counts_m, (rows[use], histogram.bin_of(angles)), w[use])
    np.add.at(counts_m, (rows[use], histogram.bin_of(-angles)), w[use])  # the mirror image
    levels = np.zeros(len(keys), np.uint8)
    levels[idx] = d["obs_level"][train]
    hist = histogram.relative(histogram.smooth(counts_m, kappa)).astype(np.float16)
    Library(keys[keep], levels[keep], n[keep].astype(np.float32), hist).save(out)
    summary = {
        "compounds": int(len(counts)),
        "components": int(len(d["comp_key"])),
        "held_out_compounds": int(len(np.unique(d["comp_key"][comp_out]))),
        "torsions": int(len(d["tors_comp"])),
        "keys_seen": {int(lv): int((levels == lv).sum()) for lv in LEVELS},
        "keys_kept": {int(lv): int(((levels == lv) & keep).sum()) for lv in LEVELS},
        "min_count": min_count,
        "kappa": kappa,
        "bytes": out.stat().st_size,
    }
    (work / "build.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="step", required=True)
    e = sub.add_parser("extract")
    e.add_argument("shards", type=Path)
    e.add_argument("work", type=Path)
    e.add_argument("--jobs", type=int, default=8)
    b = sub.add_parser("build")
    b.add_argument("work", type=Path)
    b.add_argument("out", type=Path)
    b.add_argument("--min-count", type=float, default=20.0)
    b.add_argument("--kappa", type=float, default=histogram.KAPPA)
    args = parser.parse_args()
    if args.step == "extract":
        extract(args.shards, args.work, args.jobs)
    else:
        build(args.work, args.out, args.min_count, args.kappa)


if __name__ == "__main__":
    main()
