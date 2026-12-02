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
"""Pharmacophore H0: the gates a 3D pharmacophore engine must pass (docs/PHARMACOPHORE_PLAN.md).

Everything lives under ``samples/pharmacophore/`` (local data, never committed or shipped:
DUD-E and LIT-PCBA state no licence, so they are fetched for measuring only):

- ``dude/<target>/`` each target's ``receptor.pdb``, ``crystal_ligand.mol2``,
  ``actives_final.ism`` and ``decoys_final.ism``, from dude.docking.org;
- ``out/<target>/<engine>.json`` what an engine made or scored, and how long it took.

The ten targets are the ones the G3PS paper measured (Permann, Seidel & Langer, *Molecules*
2021, 26(23):7201), so our speed can be read against its published ratios.

Steps, each skipping work already done::

    python scripts/review/pharm_bench.py fetch
    python scripts/review/pharm_bench.py hypothesis --engine cdpkit
    python scripts/review/pharm_bench.py hypothesis --engine chemsuite
    python scripts/review/pharm_bench.py score   # tables to paste into the review

``docs/pharmacophore/h0-review.md`` holds the measurements **and** what they mean, so ``score``
prints to the screen: paste its tables in rather than redirecting over the review.

**The gates** (PHARMACOPHORE_PLAN H0), reported with their numbers and never called met by
hand-waving:

1. *self-match*: a native ligand's own conformer matches its own receptor-derived hypothesis,
   RMSD close to 0;
2. *agreement*: the hit set on a small library matches CDPKit's, and any difference is reported;
3. *enrichment*: ROC-AUC and EF1% beat the shape-only baseline (``superpose/shape.py``) and come
   within a stated margin of CDPKit;
4. *speed*: conformers matched per second per core, against G3PS's published ratios.

CDPKit is the comparator and never the engine: ``CDPL.Pharm`` is imported here and nowhere in
the app (``tests/test_architecture.py`` holds that). It ships a wheel on Windows 3.10/3.12/3.14,
macOS 26+ arm64 and Linux x86-64, which is enough to measure on; the app runs everywhere.

Gates 2 and 3 need a matcher, so ``screen`` lands with H1. ``hypothesis`` and ``score`` work
now: ``--engine chemsuite`` says what is missing until ``chemsuite/pharmacophore`` exists.
"""

from __future__ import annotations

import argparse
import json
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO / "samples" / "pharmacophore"
OUT = ROOT / "out"
DUDE = "https://dude.docking.org/targets/{target}/{target}.tar.gz"

#: the ten DUD-E targets G3PS measured, so its published ratios can be read beside ours
TARGETS = ("aces", "cdk2", "drd3", "egfr", "fa10", "gcr", "pde5a", "pgh1", "thrb", "vgfr2")

#: complexes already in ``samples/`` for the self-match gate: file and the ligand's residue code
COMPLEXES = (("5GNK.cif", "80U"), ("3QRI.cif", "919"), ("1B38.cif", "ATP"),
             ("4agc.cif", "AXI"), ("6BBU.cif", "D7D"))  # fmt: skip


# --- steps ---------------------------------------------------------------------------------


def fetch(targets: list[str]) -> None:
    """Each DUD-E target's folder, unpacked once (about 20 MB packed a target)."""
    for target in targets:
        folder = ROOT / "dude" / target
        packed = ROOT / "download" / f"{target}.tar.gz"
        if (folder / "receptor.pdb").exists():
            print(f"{target}: already here")
            continue
        if not packed.exists():
            packed.parent.mkdir(parents=True, exist_ok=True)
            urllib.request.urlretrieve(DUDE.format(target=target), packed)
        folder.parent.mkdir(parents=True, exist_ok=True)
        with tarfile.open(packed) as tar:
            tar.extractall(folder.parent, filter="data")
        counts = {name: _lines(folder / f"{name}_final.ism") for name in ("actives", "decoys")}
        print(f"{target}: {counts['actives']} actives, {counts['decoys']} decoys")


def hypothesis(engine: str, only: list[str]) -> None:
    """A receptor-based hypothesis per complex, from *engine*, with the time it took."""
    folder = OUT / "hypothesis"
    folder.mkdir(parents=True, exist_ok=True)
    made = {}
    for name, code in COMPLEXES:
        path = REPO / "samples" / name
        if only and name not in only:
            continue
        if not path.exists():
            print(f"{name}: not in samples/ (local data), skipped")
            continue
        start = time.perf_counter()
        features, exclusions = _hypothesis(engine, path, code)
        seconds = time.perf_counter() - start
        made[name] = {"ligand": code, "seconds": round(seconds, 3),
                      "exclusions": exclusions, "features": features}  # fmt: skip
        counts = ", ".join(f"{kind} {n}" for kind, n in sorted(_counts(features).items()))
        print(f"{name} {code}: {len(features)} features ({counts}), {exclusions} exclusions, "
              f"{seconds:.2f} s", flush=True)  # fmt: skip
    (folder / f"{engine}.json").write_text(json.dumps(made, indent=1, sort_keys=True))


def score() -> None:
    """The gates, as a markdown table of what has been measured so far."""
    print("# Pharmacophore H0: the gates\n")
    print(f"Measured {time.strftime('%Y-%m-%d')} on {sys.platform}, "
          f"Python {sys.version_info.major}.{sys.version_info.minor}.\n")  # fmt: skip
    made = {e: _read(OUT / "hypothesis" / f"{e}.json") for e in ("cdpkit", "chemsuite")}
    print("## Receptor-based hypotheses\n")
    print("| Complex | Ligand | Engine | Features | By type | Exclusions | Seconds |")
    print("|---|---|---|---|---|---|---|")
    for name, code in COMPLEXES:
        for engine, runs in made.items():
            run = runs.get(name)
            if run is None:
                continue
            kinds = ", ".join(f"{k} {n}" for k, n in sorted(_counts(run["features"]).items()))
            print(f"| {name} | {code} | {engine} | {len(run['features'])} | {kinds} | "
                  f"{run['exclusions']} | {run['seconds']:.2f} |")  # fmt: skip
    for gate in ("self-match (gate 1)", "hit-set agreement with CDPKit (gate 2)",
                 "enrichment on the ten DUD-E targets (gate 3)", "speed (gate 4)"):  # fmt: skip
        print(f"\n## {gate}\n\nNot measured yet: it needs the matcher (H1).")


# --- the engines ---------------------------------------------------------------------------


def _hypothesis(engine: str, path: Path, code: str) -> tuple[list[dict], int]:
    if engine == "cdpkit":
        return _cdpkit_hypothesis(path, code)
    return _chemsuite_hypothesis(path, code)


def _cdpkit_hypothesis(path: Path, code: str) -> tuple[list[dict], int]:
    """CDPKit's interaction pharmacophore of the complex: the comparator, never the app."""
    import CDPL.Biomol as Biomol
    import CDPL.Chem as Chem
    import CDPL.Pharm as Pharm

    molecule = Chem.BasicMolecule()
    reader = (Biomol.FileMMCIFMoleculeReader if path.suffix == ".cif"
              else Biomol.FilePDBMoleculeReader)(str(path))  # fmt: skip
    reader.read(molecule)
    Pharm.prepareForPharmacophoreGeneration(molecule, True, False)
    ligand = Chem.Fragment()
    for atom in molecule.atoms:
        if Biomol.getResidueCode(atom) == code:
            ligand.addAtom(atom)
    for bond in molecule.bonds:
        if ligand.containsAtom(bond.getBegin()) and ligand.containsAtom(bond.getEnd()):
            ligand.addBond(bond)
    if not ligand.numAtoms:
        raise SystemExit(f"{path.name}: no residue {code}")
    Chem.perceiveSSSR(ligand, True)
    generator = Pharm.InteractionPharmacophoreGenerator()
    generator.addExclusionVolumes(True)
    found = Pharm.BasicPharmacophore()
    generator.generate(ligand, molecule, found, True)
    kinds = {getattr(Pharm.FeatureType, n): n for n in dir(Pharm.FeatureType)
             if not n.startswith("_")}  # fmt: skip
    features, exclusions = [], 0
    for feature in found:
        kind = kinds.get(Pharm.getType(feature), "UNKNOWN")
        if kind in ("EXCLUSION_VOLUME", "MAX_TYPE"):  # CDPKit numbers exclusions past the types
            exclusions += 1
            continue
        centre = [round(float(v), 3) for v in Chem.get3DCoordinates(feature)]
        features.append({"kind": kind, "centre": centre,
                         "tolerance": round(float(Pharm.getTolerance(feature)), 3),
                         "directed": bool(Pharm.hasOrientation(feature))})  # fmt: skip
    return features, exclusions


def _chemsuite_hypothesis(path: Path, code: str) -> tuple[list[dict], int]:
    """Ours, once H1 has built it (chemsuite/pharmacophore/receptor.py)."""
    sys.path.insert(0, str(REPO))
    from importlib.util import find_spec

    if find_spec("chemsuite.pharmacophore") is None:
        raise SystemExit("chemsuite/pharmacophore does not exist yet: that is H1")
    from chemsuite.macromolecule.structure import io as structures
    from chemsuite.pharmacophore import receptor

    structure = structures.read(str(path))
    found = receptor.from_complex(structure, code)
    features = [{"kind": f.kind, "centre": [round(float(v), 3) for v in f.center],
                 "tolerance": round(float(f.tolerance), 3),
                 "directed": f.direction is not None} for f in found.features]  # fmt: skip
    return features, len(found.exclusions)


# --- helpers -------------------------------------------------------------------------------


def _counts(features: list[dict]) -> dict[str, int]:
    out: dict[str, int] = {}
    for feature in features:
        out[feature["kind"]] = out.get(feature["kind"], 0) + 1
    return out


def _lines(path: Path) -> int:
    return sum(1 for _ in path.open()) if path.exists() else 0


def _read(path: Path) -> dict:
    return json.loads(path.read_text()) if path.exists() else {}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    p_fetch = steps.add_parser("fetch")
    p_fetch.add_argument("--target", action="append", default=[], choices=TARGETS)
    p_hypothesis = steps.add_parser("hypothesis")
    p_hypothesis.add_argument("--engine", required=True, choices=["cdpkit", "chemsuite"])
    p_hypothesis.add_argument("--only", default="", help="complex files, comma separated")
    steps.add_parser("score")
    args = parser.parse_args()
    if args.step == "fetch":
        fetch(args.target or list(TARGETS))
    elif args.step == "hypothesis":
        hypothesis(args.engine, [n for n in args.only.split(",") if n])
    else:
        score()


if __name__ == "__main__":
    main()
