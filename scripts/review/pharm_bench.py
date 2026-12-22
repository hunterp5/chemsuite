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
    python scripts/review/pharm_bench.py selfmatch          # gate 1
    python scripts/review/pharm_bench.py speed              # gate 4, our own half
    python scripts/review/pharm_bench.py formats            # H4, read back by CDPKit
    python scripts/review/pharm_bench.py score   # tables to paste into the review

``docs/pharmacophore/h0-review.md`` (the hypotheses) and ``h1-review.md`` (the gates) hold the
measurements **and** what they mean, so ``score`` prints to the screen: paste its tables in rather
than redirecting over a review.

**The gates** (PHARMACOPHORE_PLAN H0), reported with their numbers and never called met by
hand-waving:

1. *self-match*: a native ligand's own conformer matches its own receptor-derived hypothesis,
   RMSD close to 0;
2. *agreement*: the hit set on a small library matches CDPKit's, and any difference is reported;
3. *enrichment*: ROC-AUC and EF1% beat the shape-only baseline (``apps/table/superpose/shape.py``)
   and come within a stated margin of CDPKit;
4. *speed*: conformers matched per second per core, against G3PS's published ratios.

CDPKit is the comparator and never the engine: ``CDPL.Pharm`` is imported here and nowhere in
the app (``tests/test_architecture.py`` holds that). It ships a wheel on Windows 3.10/3.12/3.14,
macOS 26+ arm64 and Linux x86-64, which is enough to measure on; the app runs everywhere.

``selfmatch`` (gate 1) and ``speed`` (gate 4's own half) came with H1's matcher. **Gates 2 and
3 still need CDPKit's matcher** (``Pharm.PharmacophoreAlignment``) fed the same hypothesis as
ours, and gate 3 the ten DUD-E targets ``fetch`` downloads: neither is written yet, and
``docs/pharmacophore/h1-review.md`` says so rather than leaving a number out.
"""

from __future__ import annotations

import argparse
import json
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

import numpy as np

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


def formats(only: list[str]) -> None:
    """H4: write each complex's hypothesis as ``.ph4`` and ``.pml``, read both back with our own
    reader, and read the ``.pml`` back with **CDPKit** — the one independent parser we have.

    No vendor has read one of our files, so this is as far as verification goes; what CDPKit
    keeps is reported per type, and what it drops is the honest measure of how faithful the
    writer is (docs/pharmacophore/h4-formats.md).
    """
    _app()
    from chemsuite.apps.viewer.pharmacophore import formats as writers
    from chemsuite.apps.viewer.pharmacophore import receptor
    from chemsuite.apps.viewer.structure import io as structures

    folder = OUT / "formats"
    folder.mkdir(parents=True, exist_ok=True)
    made = {}
    for name, code in COMPLEXES:
        path = REPO / "samples" / name
        if (only and name not in only) or not path.exists():
            if not only or name in only:
                print(f"{name}: not in samples/ (local data), skipped")
            continue
        built = receptor.from_complex(structures.read(str(path)), code)
        run: dict = {"ligand": code, "features": len(built.enabled),
                     "exclusions": len(built.exclusions),
                     "ours": _counts(_kinds(built))}  # fmt: skip
        for fmt in ("ph4", "pml"):
            file = folder / f"{Path(name).stem}.{fmt}"
            notes = writers.write(file, built)
            back = writers.read(file)
            run[fmt] = {"features": len(back.features), "exclusions": len(back.exclusions),
                        "by_type": _counts(_kinds(back)), "notes": list(notes)}  # fmt: skip
        run["cdpkit"] = _cdpkit_reads(folder / f"{Path(name).stem}.pml")
        made[name] = run
        print(f"{name} {code}: ours {run['features']}, .ph4 {run['ph4']['features']}, "
              f".pml {run['pml']['features']}, CDPKit {run['cdpkit']}", flush=True)  # fmt: skip
    (folder / "formats.json").write_text(json.dumps(made, indent=1, sort_keys=True))


def _kinds(hypothesis) -> list[dict]:
    return [{"kind": f.kind} for f in hypothesis.enabled]


def _cdpkit_reads(path: Path) -> dict:
    """What CDPKit's own ``.pml`` reader finds in a file we wrote: the comparator, never the
    app. Its feature types are its own integers, so they are reported by name."""
    try:
        import CDPL.Pharm as Pharm
    except ImportError:
        return {"read": False, "why": "CDPKit is not installed here"}
    named = {getattr(Pharm.FeatureType, n): n for n in
             ("H_BOND_ACCEPTOR", "H_BOND_DONOR", "HYDROPHOBIC", "NEGATIVE_IONIZABLE",
              "POSITIVE_IONIZABLE", "AROMATIC", "HALOGEN_BOND_DONOR", "EXCLUSION_VOLUME")
             if hasattr(Pharm.FeatureType, n)}  # fmt: skip
    found = Pharm.BasicPharmacophore()
    try:
        Pharm.PharmacophoreReader(str(path), "pml").read(found)
    except Exception as error:  # noqa: BLE001 — a comparator's refusal is the measurement
        return {"read": False, "why": str(error)}
    counts: dict[str, int] = {}
    for feature in found:
        kind = named.get(Pharm.getType(feature), str(Pharm.getType(feature)))
        counts[kind] = counts.get(kind, 0) + 1
    return {"read": True, "features": len(found), "by_type": counts}


def selfmatch(only: list[str]) -> None:
    """Gate 1: a native ligand's own conformer against its own receptor-derived hypothesis. The
    answer must be the identity: every required feature met, RMSD 0, the ligand not moved."""
    _app()
    from chemsuite.apps.viewer.chem import ligands
    from chemsuite.apps.viewer.pharmacophore import match as matching
    from chemsuite.apps.viewer.pharmacophore import receptor
    from chemsuite.apps.viewer.structure import io as structures

    out = {}
    for name, code in COMPLEXES:
        path = REPO / "samples" / name
        if (only and name not in only) or not path.exists():
            print(f"{name}: not in samples/ (local data), skipped")
            continue
        structure = structures.read(str(path))
        residue = receptor.residue_of_code(structure, code)
        hypothesis = receptor.from_complex(structure, residue)
        mol = ligands.to_mol(structure, residue).mol
        xyz = np.array(mol.GetConformer().GetPositions())
        start = time.perf_counter()
        found = matching.match_molecule(hypothesis, mol)
        seconds = time.perf_counter() - start
        optional = sum(1 for f in hypothesis.features if f.optional)
        row = {"features": len(hypothesis.enabled), "optional": optional,
               "needed": hypothesis.needed, "seconds": round(seconds, 4)}  # fmt: skip
        if found is None:
            row["matched"] = 0
            print(f"{name} {code}: NO MATCH of {row['features']} features", flush=True)
        else:
            row |= {"matched": len(found.pairs), "rmsd": round(found.rmsd, 4),
                    "score": round(found.score, 4),
                    "moved": round(float(np.abs(found.moved(xyz) - xyz).max()), 4)}  # fmt: skip
            print(f"{name} {code}: {row['matched']}/{row['features']} features, "
                  f"RMSD {row['rmsd']:.3f} Å, score {row['score']:.3f}, "
                  f"moved {row['moved']:.3f} Å, {seconds * 1000:.0f} ms", flush=True)  # fmt: skip
        out[name] = row
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "selfmatch.json").write_text(json.dumps(out, indent=1, sort_keys=True))


def speed(conformers: int) -> None:
    """Gate 4's own half: conformers matched a second on one core, with perception beside it, on
    conformers generated afresh from each complex's ligand."""
    _app()
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from chemsuite.apps.viewer.chem import ligands
    from chemsuite.apps.viewer.pharmacophore import match as matching
    from chemsuite.apps.viewer.pharmacophore import perceive, receptor
    from chemsuite.apps.viewer.structure import io as structures

    out = {}
    for name, code in COMPLEXES:
        path = REPO / "samples" / name
        if not path.exists():
            print(f"{name}: not in samples/ (local data), skipped")
            continue
        structure = structures.read(str(path))
        residue = receptor.residue_of_code(structure, code)
        hypothesis = receptor.from_complex(structure, residue)
        native = ligands.to_mol(structure, residue).mol
        probe = Chem.AddHs(Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RemoveHs(native))))
        if not len(AllChem.EmbedMultipleConfs(probe, numConfs=conformers, randomSeed=7)):
            print(f"{name} {code}: would not embed")
            continue
        ids = [c.GetId() for c in probe.GetConformers()]
        heavy = [atom.GetAtomicNum() != 1 for atom in probe.GetAtoms()]
        start = time.perf_counter()
        found = [perceive.perceive(probe, i) for i in ids]
        perceiving = time.perf_counter() - start
        start = time.perf_counter()
        hits = 0
        for i, features in zip(ids, found, strict=True):
            xyz = np.array(probe.GetConformer(i).GetPositions())
            hits += matching.match(hypothesis, features, xyz[heavy]) is not None
        matched = time.perf_counter() - start
        out[name] = {"ligand": code, "features": len(hypothesis.enabled),
                     "exclusions": len(hypothesis.exclusions), "conformers": len(ids),
                     "hits": hits, "match_ms": round(matched / len(ids) * 1000, 2),
                     "perceive_ms": round(perceiving / len(ids) * 1000, 2)}  # fmt: skip
        print(f"{name} {code}: {len(ids)} conformers, {hits} matched, "
              f"{len(ids) / matched:,.0f} a second ({out[name]['match_ms']:.1f} ms each), "
              f"perception {out[name]['perceive_ms']:.1f} ms each", flush=True)  # fmt: skip
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "speed.json").write_text(json.dumps(out, indent=1, sort_keys=True))


def _app() -> None:
    """chemsuite on the path, for the steps that use the engine."""
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))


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
    _gate_one()
    _gate_four()
    for gate, missing in (
        ("hit-set agreement with CDPKit (gate 2)",
         "Not measured: it needs CDPKit's own matcher (`Pharm.PharmacophoreAlignment`) fed the "
         "hypothesis ours is fed, which is not written yet."),
        ("enrichment on the ten DUD-E targets (gate 3)",
         "Not measured: it needs gate 2's screen and the ten DUD-E targets (`fetch`), which are "
         "not on this machine."),
    ):  # fmt: skip
        print(f"\n## {gate}\n\n{missing}")


def _gate_one() -> None:
    runs = _read(OUT / "selfmatch.json")
    print("\n## self-match (gate 1)\n")
    if not runs:
        print("Not measured yet: run `pharm_bench.py selfmatch`.")
        return
    print("| Complex | Features | Optional | Matched | RMSD Å | Score | Moved Å | ms |")
    print("|---|---|---|---|---|---|---|---|")
    for name, run in sorted(runs.items()):
        print(f"| {name} | {run['features']} | {run['optional']} | "
              f"{run['matched']}/{run['features']} | {run.get('rmsd', float('nan')):.3f} | "
              f"{run.get('score', float('nan')):.3f} | {run.get('moved', float('nan')):.3f} | "
              f"{run['seconds'] * 1000:.0f} |")  # fmt: skip


def _gate_four() -> None:
    runs = _read(OUT / "speed.json")
    print("\n## speed (gate 4)\n")
    if not runs:
        print("Not measured yet: run `pharm_bench.py speed`.")
        return
    print("| Complex | Ligand | Features | Exclusions | Conformers | Matched | "
          "Match ms | Perceive ms |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|")
    for name, run in sorted(runs.items()):
        print(f"| {name} | {run['ligand']} | {run['features']} | {run['exclusions']} | "
              f"{run['conformers']} | {run['hits']} | {run['match_ms']:.1f} | "
              f"{run['perceive_ms']:.1f} |")  # fmt: skip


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
    """Ours (chemsuite/apps/viewer/pharmacophore/receptor.py)."""
    _app()
    from importlib.util import find_spec

    if find_spec("chemsuite.apps.viewer.pharmacophore") is None:
        raise SystemExit("chemsuite/apps/viewer/pharmacophore does not exist yet: that is H1")
    from chemsuite.apps.viewer.pharmacophore import receptor
    from chemsuite.apps.viewer.structure import io as structures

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
    p_selfmatch = steps.add_parser("selfmatch")
    p_selfmatch.add_argument("--only", default="", help="complex files, comma separated")
    p_speed = steps.add_parser("speed")
    p_speed.add_argument("--conformers", type=int, default=50)
    p_formats = steps.add_parser("formats")
    p_formats.add_argument("--only", default="", help="complex files, comma separated")
    steps.add_parser("score")
    args = parser.parse_args()
    if args.step == "fetch":
        fetch(args.target or list(TARGETS))
    elif args.step == "hypothesis":
        hypothesis(args.engine, [n for n in args.only.split(",") if n])
    elif args.step == "selfmatch":
        selfmatch([n for n in args.only.split(",") if n])
    elif args.step == "speed":
        speed(args.conformers)
    elif args.step == "formats":
        formats([n for n in args.only.split(",") if n])
    else:
        score()


if __name__ == "__main__":
    main()
