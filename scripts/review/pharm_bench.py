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
DUD-E and LIT-PCBA state no license, so they are fetched for measuring only):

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
    python scripts/review/pharm_bench.py screen             # gates 2, 3, 5 and 6 (H8)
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

The table screen (H8, ``docs/pharmacophore/h7-review.md``) adds two of its own, which ``screen``
measures beside gates 2 and 3:

5. *throughput*: compounds screened a second, on one core and on a pool of workers;
6. *the prefilter loses nothing*: the cheap count-based filter a library is screened through
   (``perceive.counts`` and ``match.possible``) never drops a compound the matcher would hit.

CDPKit is the comparator and never the engine: ``CDPL.Pharm`` is imported here and nowhere in
the app (``tests/test_architecture.py`` holds that). It ships a wheel on Windows 3.10/3.12/3.14,
macOS 26+ arm64 and Linux x86-64, which is enough to measure on; the app runs everywhere.

``selfmatch`` (gate 1) and ``speed`` (gate 4's own half) came with H1's matcher. ``screen`` (H8)
is what closes **gates 2 and 3**: it gives both matchers the same query — CDPKit's interaction
pharmacophore of the target's own complex, written as a ``.pml`` and read back by each side's own
reader — over the same conformers, generated once by RDKit into one SDF. A *hit* means the same
thing to both (every query feature matched, exclusion clashes checked: ours a match,
CDPKit's a ``ScreeningProcessor`` hit with no feature omitted), so no score threshold is invented.
"""

from __future__ import annotations

import argparse
import json
import sys
import tarfile
import time
import urllib.request
from functools import lru_cache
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
    from chemsuite.apps.viewer.pharmacophore import receptor
    from chemsuite.apps.viewer.structure import io as structures
    from chemsuite.chem.pharmacophore import formats as writers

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
    from chemsuite.apps.viewer.ligands import molecules
    from chemsuite.apps.viewer.pharmacophore import receptor
    from chemsuite.apps.viewer.structure import io as structures
    from chemsuite.chem.pharmacophore import match as matching

    out = {}
    for name, code in COMPLEXES:
        path = REPO / "samples" / name
        if (only and name not in only) or not path.exists():
            print(f"{name}: not in samples/ (local data), skipped")
            continue
        structure = structures.read(str(path))
        residue = receptor.residue_of_code(structure, code)
        hypothesis = receptor.from_complex(structure, residue)
        mol = molecules.to_mol(structure, residue).mol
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

    from chemsuite.apps.viewer.ligands import molecules
    from chemsuite.apps.viewer.pharmacophore import receptor
    from chemsuite.apps.viewer.structure import io as structures
    from chemsuite.chem.pharmacophore import match as matching
    from chemsuite.chem.pharmacophore import perceive

    out = {}
    for name, code in COMPLEXES:
        path = REPO / "samples" / name
        if not path.exists():
            print(f"{name}: not in samples/ (local data), skipped")
            continue
        structure = structures.read(str(path))
        residue = receptor.residue_of_code(structure, code)
        hypothesis = receptor.from_complex(structure, residue)
        native = molecules.to_mol(structure, residue).mol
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


def screen(
    targets: list[str], actives: int, decoys: int, conformers: int, jobs: int, seed: int,
    omit: int, features: int,
) -> None:  # fmt: skip
    """Gates 2, 3, 5 and 6 on the DUD-E targets: one query, one set of conformers, two matchers.

    Both engines are given **the same query and the same conformers**, so what is measured is the
    matcher and neither the hypothesis generator nor the conformer generator:

    - the query is CDPKit's interaction pharmacophore of the target's own complex, written as a
      ``.pml`` by CDPKit and read back by each side's own reader (H4 showed the file carries every
      feature);
    - the conformers are RDKit's, generated once from the sampled SMILES into one SDF, which our
      matcher reads with RDKit and CDPKit's screening database is built from.

    A **hit** means the same thing to both: every feature of the query matched but the *omit* a
    screen is allowed to leave out, with exclusion clashes checked — ours a hypothesis whose
    ``required`` is lowered by that much, CDPKit's ``setMaxNumOmittedFeatures``. No score threshold
    is invented anywhere. G3PS measured both all-required and two-omitted, so *omit* is the knob
    its published ratios are read against.

    *features* trims the query to a screening-grade one (:func:`_trimmed`), because the first run
    showed the untrimmed interaction pharmacophore asks for 6 to 8 features at once and **both**
    engines then find about one hit in 1,100 compounds: a chemist prunes a pose's pharmacophore to
    three to five features before screening with it, and so must the benchmark
    (`docs/pharmacophore/h7-review.md`, gates 2 and 3). 0 leaves it whole.
    """
    _app()
    folder_out = OUT / "screen"
    folder_out.mkdir(parents=True, exist_ok=True)
    for target in targets:
        dude = ROOT / "dude" / target
        if not (dude / "receptor.pdb").exists():
            print(f"{target}: not fetched, skipped (pharm_bench.py fetch --target {target})")
            continue
        here = folder_out / target
        here.mkdir(parents=True, exist_ok=True)
        pml = here / (f"query-{features}.pml" if features else "query.pml")
        query = _dude_query(dude, pml, features)
        needed = max(1, query["features"] - omit)
        library = _dude_sample(dude, actives, decoys, seed)
        sdf = here / "conformers.sdf"
        made = _write_conformers(library, conformers, sdf, seed)
        ours = _our_screen(pml, sdf, jobs, needed)
        theirs = _cdpkit_screen(pml, sdf, here / f"library-{conformers}.psd", omit)
        out = {
            "query": {**query, "needed": needed, "omitted": omit},
            "library": {
                "actives": sum(1 for _n, _s, label in library if label),
                "decoys": sum(1 for _n, _s, label in library if not label),
                "embedded": made["embedded"],
                "conformers": made["conformers"],
                "asked": conformers,
                "seed": seed,
            },  # fmt: skip
            "chemsuite": ours,
            "cdpkit": theirs,
            "agreement": _agreement(ours, theirs),
            "prefilter": _prefilter_gate(ours),
            "labels": {name: int(label) for name, _smiles, label in library},
        }
        out["enrichment"] = {
            "chemsuite": _enrichment(library, ours["scores"]),
            "cdpkit": _enrichment(library, theirs["scores"]),
        }
        (folder_out / f"{target}.json").write_text(json.dumps(out, indent=1, sort_keys=True))
        _say_screen(target, out)


def _dude_query(dude: Path, path: Path, features: int = 0) -> dict:
    """CDPKit's interaction pharmacophore of the target's complex, written as a ``.pml`` for both
    matchers to read, and what is in it. With *features*, trimmed to that many first
    (:func:`_trimmed`)."""
    import CDPL.Biomol as Biomol
    import CDPL.Chem as CDPLChem
    import CDPL.Pharm as Pharm

    receptor = CDPLChem.BasicMolecule()
    Biomol.FilePDBMoleculeReader(str(dude / "receptor.pdb")).read(receptor)
    Pharm.prepareForPharmacophoreGeneration(receptor, True, False)
    ligand = CDPLChem.BasicMolecule()
    CDPLChem.FileMOL2MoleculeReader(str(dude / "crystal_ligand.mol2")).read(ligand)
    Pharm.prepareForPharmacophoreGeneration(ligand, True, False)
    found = Pharm.BasicPharmacophore()
    generator = Pharm.InteractionPharmacophoreGenerator()
    generator.addExclusionVolumes(True)
    generator.generate(ligand, receptor, found, True)
    if features:
        found = _trimmed(found, features)
    if not path.exists():
        Pharm.FilePMLFeatureContainerWriter(str(path)).write(found)
    kinds = {getattr(Pharm.FeatureType, n): n for n in dir(Pharm.FeatureType)
             if not n.startswith("_")}  # fmt: skip
    counts: dict[str, int] = {}
    exclusions = 0
    for feature in found:
        kind = kinds.get(Pharm.getType(feature), "UNKNOWN")
        if kind in ("EXCLUSION_VOLUME", "MAX_TYPE"):
            exclusions += 1
            continue
        counts[kind] = counts.get(kind, 0) + 1
    features = sum(counts.values())
    return {"features": features, "by_type": counts, "exclusions": exclusions,
            "needed": features, "file": str(path.relative_to(REPO))}  # fmt: skip


#: which feature types a chemist keeps first when pruning a pose's pharmacophore: the ones that
#: say something about chemistry, before the hydrophobes that most molecules can satisfy somewhere
TRIM_ORDER = (
    "POS_IONIZABLE", "NEG_IONIZABLE", "H_BOND_DONOR", "H_BOND_ACCEPTOR", "AROMATIC",
    "HALOGEN_BOND_DONOR", "HYDROPHOBIC",
)  # fmt: skip


#: two features of a pose's pharmacophore this close are the same place (CDPKit's interaction
#: generator puts several donor features on one atom, one a direction): keeping both would make a
#: query no geometry can be fitted to, and THRB's first trimmed query was three donors in one spot
SAME_PLACE = 0.5


def _trimmed(found, keep: int):
    """*found* cut down to *keep* features, exclusion volumes all kept.

    What a chemist does by hand: keep the features that say the most and that are spread out over
    the pocket. Here, in order — the type order of :data:`TRIM_ORDER`, and within the chosen set a
    greedy farthest-point walk, so the kept features are not three hydrophobes on one ring. The
    rule is the benchmark's own and is not anybody's published pruning: it exists so that both
    engines get *the same* plausible query, which is all gate 2 needs.
    """
    import CDPL.Chem as CDPLChem
    import CDPL.Pharm as Pharm

    kinds = {getattr(Pharm.FeatureType, n): n for n in dir(Pharm.FeatureType)
             if not n.startswith("_")}  # fmt: skip
    keepable, volumes = [], []
    for feature in found:
        name = kinds.get(Pharm.getType(feature), "UNKNOWN")
        if name in ("EXCLUSION_VOLUME", "MAX_TYPE"):
            volumes.append(feature)
        else:
            rank = TRIM_ORDER.index(name) if name in TRIM_ORDER else len(TRIM_ORDER)
            point = np.array(CDPLChem.get3DCoordinates(feature).toArray())
            keepable.append((rank, point, feature))
    if len(keepable) <= keep:
        return found
    best_rank = sorted({rank for rank, _p, _f in keepable})
    chosen: list[tuple] = []
    for rank in best_rank:  # fill by type priority, spreading out within each priority
        pool = [item for item in keepable if item[0] == rank]
        while pool and len(chosen) < keep:
            if not chosen:
                at = 0
            else:
                taken = np.array([p for _r, p, _f in chosen])
                apart = [min(np.linalg.norm(taken - p, axis=1)) for _r, p, _f in pool]
                if max(apart) < SAME_PLACE:  # only duplicates of what is already kept are left
                    break
                at = int(np.argmax(apart))
            chosen.append(pool[at])
            pool.pop(at)  # by place: an item holds a numpy point, so == on it is ambiguous
        if len(chosen) >= keep:
            break
    out = Pharm.BasicPharmacophore()
    for _rank, _point, feature in chosen:
        out.addFeature().assign(feature)
    for feature in volumes:
        out.addFeature().assign(feature)
    return out


def _dude_sample(dude: Path, actives: int, decoys: int, seed: int) -> list[tuple[str, str, int]]:
    """``(name, SMILES, 1 for an active)``: a sample of the target's actives and decoys, the same
    every run. DUD-E's ``.ism`` files are ``SMILES id`` a line."""
    rng = np.random.default_rng(seed)
    out: list[tuple[str, str, int]] = []
    for name, label, wanted in (("actives", 1, actives), ("decoys", 0, decoys)):
        lines = [line.split() for line in (dude / f"{name}_final.ism").read_text().splitlines()
                 if line.strip()]  # fmt: skip
        rows = [(parts[-1], parts[0]) for parts in lines if len(parts) >= 2]
        if 0 < wanted < len(rows):
            rows = [rows[i] for i in sorted(rng.choice(len(rows), wanted, replace=False))]
        out.extend((f"{name[:-1]}_{ident}", smiles, label) for ident, smiles in rows)
    return out


def _write_conformers(
    library: list[tuple[str, str, int]], conformers: int, path: Path, seed: int
) -> dict:
    """The sampled library's conformers, once, as one SDF both engines read: a record a conformer,
    a molecule's records together, which is how CDPKit's reader groups them again."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem

    if path.exists():
        made = {"embedded": 0, "conformers": 0, "cached": True}
        with rdBase.BlockLogs():
            names = {mol.GetProp("_Name") for mol in Chem.SDMolSupplier(str(path)) if mol}
        made["embedded"] = len(names)
        return made
    embedded, total = 0, 0
    with rdBase.BlockLogs(), Chem.SDWriter(str(path)) as writer:
        for name, smiles, _label in library:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                continue
            mol = Chem.AddHs(mol)
            mol.SetProp("_Name", name)
            if not len(AllChem.EmbedMultipleConfs(mol, numConfs=conformers, randomSeed=seed)):
                continue
            embedded += 1
            for conformer in mol.GetConformers():
                writer.write(mol, confId=conformer.GetId())
                total += 1
    print(f"  conformers: {total:,} for {embedded:,} of {len(library):,} compounds", flush=True)
    return {"embedded": embedded, "conformers": total, "cached": False}


def _our_screen(query: Path, sdf: Path, jobs: int, needed: int) -> dict:
    """Our matcher over the SDF: the best fit score a molecule's conformers reach, whether the
    cheap prefilter would have let it through, and what it cost."""
    from concurrent.futures import ProcessPoolExecutor

    work = [(str(query), needed, name, blocks) for name, blocks in _molecule_blocks(sdf)]
    start = time.perf_counter()
    if jobs > 1:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            found = list(pool.map(_match_one, work, chunksize=8))
    else:
        found = [_match_one(item) for item in work]
    wall = time.perf_counter() - start
    scores = {name: row["score"] for name, row in found if row is not None}
    return {
        "hits": sorted(name for name, row in found if row is not None and row["hit"]),
        "scores": scores,
        "possible": sorted(name for name, row in found if row is not None and row["possible"]),
        "molecules": len(work),
        "seconds": round(wall, 1),
        "ms_each": round(wall / max(1, len(work)) * 1000, 2),
        "jobs": jobs,
    }


def _match_one(item: tuple[str, int, str, list[str]]) -> tuple[str, dict | None]:
    """One molecule, its conformers already made: the cheap prefilter's verdict and the full
    match, both, so gate 6 can see whether the prefilter ever drops a hit."""
    from rdkit import Chem, rdBase

    from chemsuite.chem.pharmacophore import match as matching
    from chemsuite.chem.pharmacophore import perceive

    query_path, needed, name, blocks = item
    hypothesis = _query_of(query_path, needed)
    with rdBase.BlockLogs():
        mol = Chem.MolFromMolBlock(blocks[0], removeHs=False)
        if mol is None:
            return name, None
        for extra in blocks[1:]:
            other = Chem.MolFromMolBlock(extra, removeHs=False)
            if other is not None:
                mol.AddConformer(other.GetConformer(), assignId=True)
        allowed = matching.possible(hypothesis, perceive.counts(mol))
        best = matching.best_conformer(hypothesis, mol)
    score = 0.0 if best is None else float(best[1].score)
    return name, {"hit": best is not None, "score": score, "possible": allowed}


def _cdpkit_screen(query: Path, sdf: Path, psd: Path, omit: int) -> dict:
    """CDPKit's own screening pipeline over the same conformers: a hit is every query feature
    matched bar *omit* of them, exclusion clashes checked, which is what ours means by one too."""
    import CDPL.Chem as CDPLChem
    import CDPL.Pharm as Pharm

    built = 0.0
    if not psd.exists():
        start = time.perf_counter()
        creator = Pharm.PSDScreeningDBCreator(str(psd), Pharm.PSDScreeningDBCreator.CREATE, True)
        reader = CDPLChem.FileSDFMoleculeReader(str(sdf))
        mol = CDPLChem.BasicMolecule()
        while reader.read(mol):
            _cdpkit_prepare(mol)
            creator.process(mol)
            mol = CDPLChem.BasicMolecule()
        creator.close()
        built = time.perf_counter() - start
    accessor = Pharm.PSDScreeningDBAccessor(str(psd))
    query_pharm = Pharm.BasicPharmacophore()
    Pharm.FilePMLPharmacophoreReader(str(query)).read(query_pharm)
    processor = Pharm.ScreeningProcessor(accessor)
    processor.setHitReportMode(Pharm.ScreeningProcessor.BEST_MATCHING_CONF)
    processor.setMaxNumOmittedFeatures(omit)
    processor.checkXVolumeClashes(True)
    processor.seekBestAlignments(True)
    processor.setScoringFunction(Pharm.PharmacophoreFitScreeningScore())
    names: dict[int, str] = {}
    for index in range(accessor.getNumMolecules()):
        mol = CDPLChem.BasicMolecule()
        accessor.getMolecule(index, mol)
        names[index] = CDPLChem.getName(mol)
    found: dict[str, float] = {}

    def keep(hit, value) -> bool:
        found[names[hit.getHitMoleculeIndex()]] = float(value)
        return True  # go on searching: False ends the whole run at the first hit

    processor.setHitCallback(keep)
    start = time.perf_counter()
    reported = processor.searchDB(query_pharm)
    wall = time.perf_counter() - start
    return {
        "hits": sorted(found),
        "scores": {name: found.get(name, 0.0) for name in names.values()},
        "molecules": len(names),
        "reported": int(reported),
        "omitted": omit,
        "seconds": round(wall, 1),
        "ms_each": round(wall / max(1, len(names)) * 1000, 2),
        # the database holds each conformer's features, so CDPKit perceives while it is built:
        # the screen alone is not what a compound costs it (0.0 when the database was cached)
        "build_seconds": round(built, 1),
        "build_ms_each": round(built / max(1, len(names)) * 1000, 2),
    }


def _cdpkit_prepare(mol) -> None:
    """What CDPKit's own ``psd-create`` does to a molecule before it goes into a database."""
    import CDPL.Chem as CDPLChem
    import CDPL.Pharm as Pharm

    CDPLChem.calcBasicProperties(mol, False)
    CDPLChem.calcAtomCIPConfigurations(mol, False)
    CDPLChem.calcBondCIPConfigurations(mol, False)
    Pharm.prepareForPharmacophoreGeneration(mol, True, False)


def _agreement(ours: dict, theirs: dict) -> dict:
    """Gate 2: how much of CDPKit's hit set is ours, with every difference named."""
    mine, yours = set(ours["hits"]), set(theirs["hits"])
    shared = mine & yours
    return {
        "cdpkit_hits": len(yours),
        "chemsuite_hits": len(mine),
        "shared": len(shared),
        "of_cdpkit": round(len(shared) / len(yours), 3) if yours else None,
        "missed": sorted(yours - mine),
        "extra": sorted(mine - yours),
    }


def _prefilter_gate(ours: dict) -> dict:
    """Gate 6: what the cheap count-based prefilter drops, and whether it ever drops a hit."""
    allowed, hits = set(ours["possible"]), set(ours["hits"])
    molecules = ours["molecules"]
    return {
        "kept": len(allowed),
        "dropped": molecules - len(allowed),
        "dropped_share": round(1 - len(allowed) / molecules, 3) if molecules else None,
        "hits_dropped": sorted(hits - allowed),
    }


def _enrichment(library: list[tuple[str, str, int]], scores: dict) -> dict:
    """Gate 3's numbers from a molecule's best score: ROC-AUC, EF1% and BEDROC (α = 20)."""
    from chemsuite.chem.pharmacophore import score as scoring

    labels, values = [], []
    for name, _smiles, label in library:
        if name in scores:
            labels.append(label)
            values.append(scores[name])
    if not labels or not any(labels):
        return {"molecules": len(labels), "actives": int(sum(labels))}
    return {
        "molecules": len(labels),
        "actives": int(sum(labels)),
        "roc_auc": round(float(scoring.roc_auc(labels, values)), 3),
        "ef1": round(float(scoring.enrichment_factor(labels, values, 0.01)), 2),
        "bedroc": round(float(scoring.bedroc(labels, values, 20.0)), 3),
    }


def _say_screen(target: str, out: dict) -> None:
    agree, pre = out["agreement"], out["prefilter"]
    ours, theirs = out["enrichment"]["chemsuite"], out["enrichment"]["cdpkit"]
    shared = _percent(agree["of_cdpkit"])
    dropped = _percent(pre["dropped_share"])
    print(f"{target}: query {out['query']['features']} features "
          f"({out['query']['needed']} of them asked for), "
          f"{out['query']['exclusions']} exclusions; "
          f"{out['library']['actives']} actives, {out['library']['decoys']} decoys")  # fmt: skip
    print(f"  hits: ours {agree['chemsuite_hits']}, CDPKit's {agree['cdpkit_hits']}, "
          f"shared {agree['shared']} ({shared} of theirs)")  # fmt: skip
    print(f"  enrichment: ours ROC-AUC {ours.get('roc_auc', 'n/a')}, "
          f"EF1% {ours.get('ef1', 'n/a')}; CDPKit ROC-AUC {theirs.get('roc_auc', 'n/a')}, "
          f"EF1% {theirs.get('ef1', 'n/a')}")  # fmt: skip
    print(f"  prefilter: kept {pre['kept']}, dropped {pre['dropped']} ({dropped}), "
          f"hits dropped {len(pre['hits_dropped'])}")  # fmt: skip
    print(f"  cost: ours {out['chemsuite']['ms_each']} ms a compound on {out['chemsuite']['jobs']}"
          f" worker(s), CDPKit {out['cdpkit']['ms_each']} ms to screen plus "
          f"{out['cdpkit']['build_ms_each']} ms to perceive into its database",
          flush=True)  # fmt: skip


def _percent(share: float | None) -> str:
    return "n/a" if share is None else f"{share:.0%}"


@lru_cache(maxsize=4)
def _query_of(path: str, needed: int):
    """The query read by our own reader, kept once a worker process, asking for *needed* of its
    features (the rest are the ones a screen is allowed to leave out)."""
    from dataclasses import replace

    from chemsuite.chem.pharmacophore.formats import read

    return replace(read(path), required=needed)


def _molecule_blocks(sdf: Path) -> list[tuple[str, list[str]]]:
    """Per molecule, its name and one mol block a conformer: the SDF of
    :func:`_write_conformers`, whose records of one molecule sit together."""
    out: list[tuple[str, list[str]]] = []
    for record in sdf.read_text().split("$$$$"):
        if not record.strip():
            continue
        block = record.lstrip("\n")
        name = block.splitlines()[0].strip()
        if out and out[-1][0] == name:
            out[-1][1].append(block)
        else:
            out.append((name, [block]))
    return out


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
        center = [round(float(v), 3) for v in Chem.get3DCoordinates(feature)]
        features.append({"kind": kind, "centre": center,
                         "tolerance": round(float(Pharm.getTolerance(feature)), 3),
                         "directed": bool(Pharm.hasOrientation(feature))})  # fmt: skip
    return features, exclusions


def _chemsuite_hypothesis(path: Path, code: str) -> tuple[list[dict], int]:
    """Ours (chemsuite/apps/viewer/pharmacophore/receptor.py, on chemsuite/chem/pharmacophore)."""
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
    p_screen = steps.add_parser("screen")
    p_screen.add_argument("--target", action="append", default=[], choices=TARGETS)
    p_screen.add_argument("--actives", type=int, default=100, help="0: every one")
    p_screen.add_argument("--decoys", type=int, default=1000, help="0: every one")
    p_screen.add_argument("--conformers", type=int, default=10)
    p_screen.add_argument("--jobs", type=int, default=1, help="worker processes for ours")
    p_screen.add_argument("--seed", type=int, default=0xF00D)
    p_screen.add_argument("--omit", type=int, default=2,
                          help="features a hit may leave out, both engines")  # fmt: skip
    p_screen.add_argument("--features", type=int, default=0,
                          help="trim the query to this many (0: whole)")  # fmt: skip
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
    elif args.step == "screen":
        screen(args.target or list(TARGETS), args.actives, args.decoys, args.conformers,
               args.jobs, args.seed, args.omit, args.features)  # fmt: skip
    else:
        score()


if __name__ == "__main__":
    main()
