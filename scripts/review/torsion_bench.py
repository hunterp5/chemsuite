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
"""How well the torsion library grades real and distorted structures (docs/TORSION_PLAN.md Q0).

Three sets, all local and never committed:

- COD's held-out compounds (``holdout.npz`` from scripts/build_torsion_library.py): one compound
  in ten, by InChIKey, never mined; the share of their bonds graded red should be near zero.
- Wang et al.'s 3,354 PDB crystal ligands (``samples/conformers/wang``, as
  scripts/review/conformer_bench.py fetched them): bioactive poses, for measurement only.
- The same ligands with bonds the crystal pose has green turned away: one at random by 60–120°
  (which can land on another real rotamer), every sp3 C–C by 60° (eclipsed) and every amide or
  ester C(=O)–N/O by 90° (out of conjugation).

::

    python scripts/review/torsion_bench.py holdout <library.npz> <holdout.npz>
    python scripts/review/torsion_bench.py wang <library.npz> [--half A|B] [--limit N]
    python scripts/review/torsion_bench.py energy <library.npz> [--half A|B] [--limit N] [--per K]

The energy step measures the relaxed scan (docs/TORSION_PLAN.md Q6) on the same ligands.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import sys
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolTransforms

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from chemsuite.chem.torsions import energy, histogram  # noqa: E402
from chemsuite.chem.torsions.bonds import Torsion, torsions  # noqa: E402
from chemsuite.chem.torsions.keys import LEVELS  # noqa: E402
from chemsuite.chem.torsions.library import Library  # noqa: E402
from chemsuite.chem.torsions.score import (  # noqa: E402
    AMBER,
    GREEN,
    NO_DATA,
    RED,
    Thresholds,
    score,
    score_torsion,
)

WANG = ROOT / "samples" / "conformers" / "wang"
GREENS = (0.1, 0.15, 0.2, 0.25, 0.3)
REDS = (0.01, 0.02, 0.03, 0.05)


def holdout_relative(library: Library, path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Each held-out torsion's relative frequency (nan: no data) and the level it was read at."""
    with np.load(path, allow_pickle=False) as d:
        tors, level, key, angle = d["obs_tors"], d["obs_level"], d["obs_key"], d["obs_angle"]
    _, tors = np.unique(tors, return_inverse=True)
    n = int(tors.max()) + 1
    pos = np.searchsorted(library.keys, key)
    pos = np.minimum(pos, len(library.keys) - 1)
    present = library.keys[pos] == key
    best = np.full(n, -1, np.int64)
    np.maximum.at(best, tors[present], level[present].astype(np.int64))
    use = present & (level == best[tors])
    rows = pos[use]
    x = (angle[use].astype(np.float64) % 360.0) / histogram.WIDTH - 0.5
    lo = np.floor(x).astype(np.int64)
    t = x - lo
    hist = library.hist.astype(np.float32)
    val = hist[rows, lo % histogram.BINS] * (1 - t) + hist[rows, (lo + 1) % histogram.BINS] * t
    total = np.bincount(tors[use], weights=val, minlength=n)
    count = np.bincount(tors[use], minlength=n)
    rel = np.divide(total, count, out=np.full(n, np.nan), where=count > 0)
    return rel, best


def shares(rel: np.ndarray, th: Thresholds) -> dict[str, float]:
    known = ~np.isnan(rel)
    n = len(rel)
    green = float((rel[known] >= th.green).sum()) / n
    red = float((rel[known] < th.red).sum()) / n
    return {
        GREEN: round(green, 4),
        AMBER: round(float(known.sum()) / n - green - red, 4),
        RED: round(red, 4),
        NO_DATA: round(1 - float(known.sum()) / n, 4),
    }


def levels(best: np.ndarray) -> dict[str, float]:
    return {str(lv): round(float((best == lv).mean()), 4) for lv in (*LEVELS, -1)}


def run_holdout(library: Path, holdout: Path) -> None:
    lib = Library.load(library)
    rel, best = holdout_relative(lib, holdout)
    out = {
        "torsions": int(len(rel)),
        "levels": levels(best),
        "sweep": {f"{g}/{r}": shares(rel, Thresholds(g, r)) for g in GREENS for r in REDS},
    }
    print(json.dumps(out, indent=1))


def crystal(path: Path) -> Chem.Mol | None:
    with rdBase.BlockLogs():
        mols = [m for m in Chem.SDMolSupplier(str(path)) if m is not None]
    return Chem.RemoveHs(mols[0]) if len(mols) == 1 else None


def turned(mol: Chem.Mol, t: Torsion, lib: Library, turn: float) -> float:
    """*t*'s relative frequency after turning it by *turn* degrees."""
    copy = Chem.Mol(mol)
    conf = copy.GetConformer()
    quad = t.quads[0][0]
    rdMolTransforms.SetDihedralDeg(conf, *quad, rdMolTransforms.GetDihedralDeg(conf, *quad) + turn)
    xyz = np.asarray(conf.GetPositions(), np.float64)
    return score_torsion(t, xyz, lib, Thresholds(0.0, 0.0)).relative


def known_kind(mol: Chem.Mol, t: Torsion) -> str:
    """Bonds whose bad angle is known from physics: an sp3 C-C (60° from staggered is eclipsed)
    and an amide or ester C(=O)-N/O (90° out of plane breaks the conjugation)."""
    b, c = (mol.GetAtomWithIdx(i) for i in t.bond)
    sp3 = Chem.HybridizationType.SP3
    if (
        b.GetSymbol() == c.GetSymbol() == "C"
        and b.GetHybridization() == c.GetHybridization() == sp3
    ):
        return "eclipsed"
    for one, two in ((b, c), (c, b)):
        carbonyl = one.GetSymbol() == "C" and any(
            bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetOtherAtom(one).GetSymbol() == "O"
            for bond in one.GetBonds()
        )
        if carbonyl and two.GetSymbol() in ("N", "O") and not two.GetIsAromatic():
            return "amide_turned"
    return ""


def half_of(path: Path) -> str:
    """Wang's ligands split in two by PDB id: settings are chosen on A, gates measured on B."""
    pdb = path.stem.split("_")[0]
    return "A" if hashlib.blake2b(pdb.encode(), digest_size=2).digest()[0] % 2 == 0 else "B"


def run_wang(library: Path, limit: int | None, half: str | None) -> None:
    lib = Library.load(library)
    paths = [
        p for p in sorted((WANG / "ligands").glob("*.sdf")) if half is None or half_of(p) == half
    ]
    paths = paths[:limit]
    mols = [m for m in (crystal(p) for p in paths) if m is not None]
    start = time.perf_counter()
    found = [torsions(m) for m in mols]
    every = Thresholds(0.0, 0.0)  # grades are swept below; only the relative frequency is kept
    raw = [score(m, lib, found=f, thresholds=every) for m, f in zip(mols, found, strict=True)]
    seconds = time.perf_counter() - start
    rel = np.array([s.relative for r in raw for s in r])
    best = np.array([s.level for r in raw for s in r])
    rng = random.Random(0)
    moved: dict[str, list[float]] = {"random": [], "eclipsed": [], "amide_turned": []}
    for mol, tors, scores in zip(mols, found, raw, strict=True):
        green = [t for t, s in zip(tors, scores, strict=True) if s.relative >= 0.2]
        if not green:  # only bonds the crystal pose has green are turned
            continue
        t = rng.choice(green)
        moved["random"].append(turned(mol, t, lib, rng.choice((-1, 1)) * rng.uniform(60, 120)))
        for t in green:
            kind = known_kind(mol, t)
            if kind == "eclipsed":
                moved[kind].append(turned(mol, t, lib, 60.0))
            elif kind == "amide_turned":
                moved[kind].append(turned(mol, t, lib, 90.0))
    out = {
        "half": half or "all",
        "ligands": len(mols),
        "unreadable": len(paths) - len(mols),
        "torsions": int(len(rel)),
        "levels": levels(best),
        "seconds_per_1000": round(seconds / max(len(mols), 1) * 1000, 3),
        "crystal": {f"{g}/{r}": shares(rel, Thresholds(g, r)) for g in GREENS for r in REDS},
        "distorted": {
            kind: {
                "bonds": len(values),
                **{
                    f"{g}/{r}": shares(np.array(values), Thresholds(g, r))
                    for g in GREENS
                    for r in REDS
                },
            }
            for kind, values in moved.items()
        },
    }
    print(json.dumps(out, indent=1))


def spread(values: list[float]) -> dict[str, float]:
    """A set of measurements as its median, its 90th percentile and its worst."""
    if not values:
        return {"n": 0}
    a = np.array(values, np.float64)
    return {
        "n": len(a),
        "median": round(float(np.median(a)), 3),
        "p90": round(float(np.percentile(a, 90)), 3),
        "max": round(float(a.max()), 3),
    }


def apart(one: np.ndarray, two: np.ndarray) -> float:
    """How far two profiles sit apart, in kcal/mol, each read above its own lowest point."""
    return float(np.abs((one - one.min()) - (two - two.min())).max())


def run_energy(library: Path, limit: int | None, half: str | None, per: int) -> None:
    """The relaxed scan measured on Wang's ligands: its speed, how far the walk around the
    circle drifts from scanning each angle afresh, how much is lost by scanning 36 angles
    instead of 72, and where the energy and the crystal statistics disagree."""
    lib = Library.load(library)
    paths = [
        p for p in sorted((WANG / "ligands").glob("*.sdf")) if half is None or half_of(p) == half
    ]
    rng = random.Random(0)
    seconds: list[float] = []
    one_way: list[float] = []
    walked: list[float] = []
    coarse: list[float] = []
    heavy: list[int] = []
    pairs: list[tuple[float, float]] = []
    fields: dict[str, int] = {}
    for path in paths[:limit]:
        mol = crystal(path)
        if mol is None:
            continue
        found = torsions(mol)
        if not found:
            continue
        scores = {s.bond: s for s in score(mol, lib, thresholds=Thresholds())}
        for t in rng.sample(found, min(per, len(found))):
            start = time.perf_counter()
            profile = energy.for_torsion(mol, t, lib)
            seconds.append(time.perf_counter() - start)
            fields[profile.force_field or "none"] = fields.get(profile.force_field or "none", 0) + 1
            if not profile:
                continue
            heavy.append(mol.GetNumAtoms())
            angle = scores[t.bond].angle
            pairs.append((scores[t.bond].relative, profile.at(angle)))
            one_way.append(
                apart(
                    profile.energies,
                    energy.for_torsion(mol, t, lib, both_ways=False).energies,
                )
            )
            walked.append(
                apart(
                    profile.energies,
                    energy.for_torsion(
                        mol, t, lib, starts=tuple(angle + 45.0 + s for s in energy.STARTS)
                    ).energies,
                )
            )
            coarse.append(
                apart(
                    profile.energies,
                    energy.for_torsion(mol, t, lib, points=histogram.BINS).energies,
                )
            )
    rel = np.array([p[0] for p in pairs])
    kcal = np.array([p[1] for p in pairs])
    known = ~np.isnan(rel)
    green, red = known & (rel >= 0.2), known & (rel < 0.02)
    out = {
        "half": half or "all",
        "bonds": len(seconds),
        "bonds_per_ligand": per,
        "force_fields": fields,
        "heavy_atoms": spread([float(h) for h in heavy]),
        "seconds_per_bond": spread(seconds),
        "kcal_apart_from_shifted_starts": spread(walked),
        "kcal_apart_from_one_way": spread(one_way),
        "kcal_apart_from_every_bin": spread(coarse),
        "pose_kcal": spread([float(k) for k in kcal]),
        "crystal_green_above_3_kcal": round(float((kcal[green] > 3.0).mean()), 4)
        if green.any()
        else None,
        "crystal_red_under_1_kcal": round(float((kcal[red] < 1.0).mean()), 4)
        if red.any()
        else None,
        "green_bonds": int(green.sum()),
        "red_bonds": int(red.sum()),
    }
    print(json.dumps(out, indent=1))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="step", required=True)
    h = sub.add_parser("holdout")
    h.add_argument("library", type=Path)
    h.add_argument("holdout", type=Path)
    w = sub.add_parser("wang")
    w.add_argument("library", type=Path)
    w.add_argument("--limit", type=int)
    w.add_argument("--half", choices=("A", "B"), help="A chooses settings; B measures the gates")
    e = sub.add_parser("energy")
    e.add_argument("library", type=Path)
    e.add_argument("--limit", type=int, help="ligands read, not bonds scanned")
    e.add_argument("--half", choices=("A", "B"), help="A chooses settings; B measures the gates")
    e.add_argument("--per", type=int, default=1, help="bonds scanned per ligand")
    args = parser.parse_args()
    if args.step == "holdout":
        run_holdout(args.library, args.holdout)
    elif args.step == "energy":
        run_energy(args.library, args.limit, args.half, args.per)
    else:
        run_wang(args.library, args.limit, args.half)


if __name__ == "__main__":
    main()
