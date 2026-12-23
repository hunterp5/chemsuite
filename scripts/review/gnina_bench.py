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

"""Gnina's G0 measurements, for the gates in ``docs/dock/g0-review.md`` (docs/HISTORY.md §7a 2).

    python scripts/review/gnina_bench.py probe   OUT
    python scripts/review/gnina_bench.py redock  OUT [--modes rescore,none] [--no-gpu]
    python scripts/review/gnina_bench.py rescore OUT

*OUT* is a local folder (``samples/dock``, never committed). The receptor is the docking
tests' own fixture — the EGFR pocket of 5GNK with its inhibitor 80U — prepared exactly as
``tests/apps/viewer/dock/conftest.py`` prepares it, so a number here and a number from the Vina
tests mean the same thing.

**Gnina is never bundled and never a dependency.** The releases are one Linux-only CUDA asset
of about 2 GB, so it is an optional external program: on this PC it is ``/usr/local/bin/gnina``
inside WSL, and it only starts with its CUDA libraries named — without them it dies on a
missing ``libcudnn.so.9``. Only this script and the app's own ``dock.gnina`` ever run it.

The ligand goes in as SDF rather than PDBQT: gnina writes SDF back, so the bond orders are its
own and nothing has to be read through Meeko to compare poses. The receptor is Meeko's PDBQT,
the same file Vina is given, which is what makes the two engines comparable.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import time
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign

from chemsuite.apps.viewer.dock import box as box_tools
from chemsuite.apps.viewer.dock import pdbqt
from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.prepare import pipeline
from chemsuite.apps.viewer.structure import io

REPO = Path(__file__).resolve().parents[2]
#: the docking tests' fixture: the pocket cut out of 5GNK, with 80U where the crystal has it
FIXTURE = REPO / "tests" / "data" / "protein" / "5gnk_pocket.cif.gz"
LIGAND = "80U"
#: where gnina lives inside WSL, and the folder holding the CUDA libraries it needs
GNINA = "/usr/local/bin/gnina"
LIBS = "/home/hp/miniconda3/envs/gnina-cuda/lib"
#: Å: a redocked pose this close to the crystal pose is the right answer (Trott & Olson, 2010)
SUCCESS_RMSD = 2.0


def wsl_path(path: Path) -> str:
    """*path* as WSL sees it: ``C:/x`` -> ``/mnt/c/x``."""
    where = path.resolve().as_posix()
    return f"/mnt/{where[0].lower()}{where[2:]}"


def run_gnina(arguments: list[str], cwd: Path) -> tuple[str, float]:
    """Run gnina in WSL with its libraries named: what it printed, and seconds it took."""
    shell = (
        f"export LD_LIBRARY_PATH={LIBS}:$LD_LIBRARY_PATH; "
        f"cd {wsl_path(cwd)} && {GNINA} " + " ".join(arguments)
    )
    start = time.monotonic()
    done = subprocess.run(
        ["wsl", "-e", "bash", "-lc", shell], capture_output=True, text=True, check=False
    )
    seconds = time.monotonic() - start
    if done.returncode:
        raise SystemExit((done.stdout[-4000:] + done.stderr[-4000:]) or "gnina failed")
    return done.stdout, seconds


# ----------------------------------------------------------------------------- the fixture
def pocket(out: Path) -> tuple[Path, Path, list[str], Chem.Mol]:
    """Write the prepared receptor and the crystal ligand; give back the box arguments too."""
    out.mkdir(parents=True, exist_ok=True)
    prepared = pipeline.prepare(io.read(FIXTURE), pipeline.Options(loop_max=1)).structure
    residue = next(
        int(r) for r in molecules.ligand_residues(prepared) if str(prepared.res_name[r]) == LIGAND
    )
    mol = molecules.to_mol(prepared, residue).mol
    receptor = out / "receptor.pdbqt"
    receptor.write_text(pdbqt.receptor(prepared).pdbqt, encoding="utf-8")
    ligand = out / "ligand.sdf"
    Chem.SDWriter(str(ligand)).write(mol)
    box = box_tools.from_residue(prepared, residue)
    return receptor, ligand, box.arguments(), mol


def tags(path: Path) -> list[dict[str, float]]:
    """Every pose's scores, from the SDF tags gnina writes."""
    found = []
    for mol in Chem.SDMolSupplier(str(path), removeHs=False):
        if mol is None:
            continue
        scores = {}
        for name in ("CNNscore", "CNNaffinity", "minimizedAffinity"):
            if mol.HasProp(name):
                scores[name] = float(mol.GetProp(name))
        found.append(scores)
    return found


def poses(path: Path) -> list[Chem.Mol]:
    return [mol for mol in Chem.SDMolSupplier(str(path), removeHs=False) if mol is not None]


# ----------------------------------------------------------------------------- the commands
def probe(out: Path) -> None:
    """What this build is, and whether it sees the GPU: gate 0, the ground truth."""
    out.mkdir(parents=True, exist_ok=True)
    version, _ = run_gnina(["--version"], out)
    helped, _ = run_gnina(["--help"], out)
    (out / "gnina-help.txt").write_text(helped, encoding="utf-8")
    print(version.strip())
    flags = sorted(set(re.findall(r"--([a-z_]+)", helped)))
    for wanted in ("cnn_scoring", "pose_sort_order", "covalent_rec_atom", "no_gpu", "device"):
        print(f"  --{wanted}: {'yes' if wanted in flags else 'MISSING'}")
    print(f"  {len(flags)} options in all; help written to {out / 'gnina-help.txt'}")


def redock(out: Path, modes: list[str], no_gpu: bool) -> None:
    """Gate 1 and gate 3: does the top pose come back on the crystal, and how long it takes."""
    receptor, ligand, box, crystal = pocket(out)
    results = []
    for mode in modes:
        written = out / f"redock-{mode}{'-cpu' if no_gpu else ''}.sdf"
        arguments = [
            f"--receptor={receptor.name}",
            f"--ligand={ligand.name}",
            *box,
            f"--cnn_scoring={mode}",
            "--seed=42",
            "--cpu=1",
            f"--out={written.name}",
            *(["--no_gpu"] if no_gpu else []),
        ]
        _, seconds = run_gnina(arguments, out)
        top = poses(written)
        rmsd = rdMolAlign.CalcRMS(Chem.RemoveHs(top[0]), Chem.RemoveHs(crystal)) if top else None
        scores = tags(written)
        result = {
            "cnn_scoring": mode,
            "gpu": not no_gpu,
            "seconds": round(seconds, 1),
            "poses": len(top),
            "top_rmsd": None if rmsd is None else round(float(rmsd), 2),
            "top_scores": scores[0] if scores else {},
        }
        results.append(result)
        pose_word = "no pose" if rmsd is None else f"{rmsd:.2f} Å"
        verdict = "pass" if rmsd is not None and rmsd < SUCCESS_RMSD else "FAIL"
        print(f"{mode:<10} {seconds:6.1f} s  top pose {pose_word:>9}  {verdict}")
        print(f"           {json.dumps(result['top_scores'])}")
    (out / f"redock{'-cpu' if no_gpu else ''}.json").write_text(
        json.dumps(results, indent=2), encoding="utf-8"
    )


def rescore(out: Path) -> None:
    """Gate 2: what the CNN makes of the crystal pose, and of the same pose pushed away."""
    receptor, ligand, _box, crystal = pocket(out)
    pushed = Chem.Mol(crystal)
    conformer = pushed.GetConformer()
    for i in range(pushed.GetNumAtoms()):
        x, y, z = conformer.GetAtomPosition(i)
        conformer.SetAtomPosition(i, (x + 30.0, y, z))
    away = out / "pushed.sdf"
    Chem.SDWriter(str(away)).write(pushed)

    for name, path in (("crystal", ligand), ("pushed 30 Å", away)):
        written = out / f"score-{path.stem}.sdf"
        printed, seconds = run_gnina(
            [
                f"--receptor={receptor.name}",
                f"--ligand={path.name}",
                "--score_only",
                f"--out={written.name}",
            ],
            out,
        )
        scores = tags(written)
        print(f"{name:<12} {seconds:5.1f} s  {json.dumps(scores[0] if scores else {})}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("what", choices=("probe", "redock", "rescore"))
    parser.add_argument("out", type=Path)
    parser.add_argument("--modes", default="rescore,none")
    parser.add_argument("--no-gpu", action="store_true")
    args = parser.parse_args()
    if args.what == "probe":
        probe(args.out)
    elif args.what == "redock":
        redock(args.out, args.modes.split(","), args.no_gpu)
    else:
        rescore(args.out)


if __name__ == "__main__":
    main()
