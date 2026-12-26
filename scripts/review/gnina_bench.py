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
    python scripts/review/gnina_bench.py covalent OUT [--position] [--optimize-lig]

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
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign

from chemsuite.apps.viewer.dock import box as box_tools
from chemsuite.apps.viewer.dock import pdbqt
from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.prepare import pipeline
from chemsuite.apps.viewer.structure import io
from chemsuite.apps.viewer.structure.model import Structure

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
@dataclass(frozen=True)
class Fixture:
    """The prepared pocket as both engines are given it, and the crystal ligand to measure
    against. *structure* and *residue* are kept because the covalent gates read the bond the
    crystal itself records between the ligand and Cys797."""

    receptor: Path
    ligand: Path
    box: list[str]
    crystal: Chem.Mol
    structure: Structure
    residue: int


def pocket(out: Path) -> Fixture:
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
    return Fixture(receptor, ligand, box.arguments(), mol, prepared, residue)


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
    fixture = pocket(out)
    receptor, ligand, box, crystal = (
        fixture.receptor, fixture.ligand, fixture.box, fixture.crystal
    )  # fmt: skip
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
    fixture = pocket(out)
    receptor, ligand, crystal = fixture.receptor, fixture.ligand, fixture.crystal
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


# ------------------------------------------------------------------------- covalent docking
def attachment(structure: Structure, residue: int) -> tuple[str, int, tuple[float, float, float]]:
    """What the crystal itself says the ligand is bonded to: the receptor atom as gnina names
    it (``A:797:SG``), and the bonded ligand atom's place in the structure, with its
    coordinates.

    Read from the structure's own bonds rather than typed in, so the gates cannot be measured
    against the wrong atom (``structure/bonds.py`` keeps a file's ``struct_conn`` links, which
    is how a covalent inhibitor stays attached).
    """
    atoms = set(range(*structure.atoms_of(residue).indices(structure.n_atoms)))
    for i, j in structure.bonds:
        a, b = int(i), int(j)
        if (a in atoms) == (b in atoms):
            continue
        rec, lig = (b, a) if a in atoms else (a, b)
        chain = str(structure.chain_name[structure.chain_of[structure.residue_of[rec]]])
        where = int(structure.residue_of[rec])
        number = f"{structure.res_seq[where]}{structure.icode[where]}".strip()
        name = str(structure.name[rec]).strip()
        x, y, z = (float(v) for v in structure.coords[0][lig])
        return f"{chain}:{number}:{name}", lig, (x, y, z)
    raise SystemExit(f"{LIGAND} is not bonded to the receptor in this structure.")


def ligand_atom(mol: Chem.Mol, where: tuple[float, float, float]) -> int:
    """The molecule's atom standing at *where*: the ligand end of that bond, found by its
    place, since the cut-out molecule numbers its atoms its own way."""
    conformer = mol.GetConformer()
    for atom in range(mol.GetNumAtoms()):
        position = conformer.GetAtomPosition(atom)
        if max(abs(position.x - where[0]), abs(position.y - where[1]),
               abs(position.z - where[2])) < 1e-3:  # fmt: skip
            return atom
    raise SystemExit("The bonded ligand atom is not in the molecule that was cut out.")


def rooted_pattern(mol: Chem.Mol, atom: int) -> str:
    """A SMARTS matching *atom* and nothing else in *mol*, grown from its own surroundings.

    Gnina bonds the **first atom of the match**, so the pattern is written rooted at this
    one. The environment is widened until the pattern matches a single atom, which is checked
    here rather than hoped for: a pattern matching two atoms would make gnina dock two models
    and the gate would measure the wrong one.
    """
    for radius in (2, 3, 4, 5):
        bonds = list(Chem.FindAtomEnvironmentOfRadiusN(mol, radius, atom))
        if not bonds:
            continue
        atoms = {atom}
        for index in bonds:
            bond = mol.GetBondWithIdx(index)
            atoms.update((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        smiles = Chem.MolFragmentToSmiles(
            mol, atomsToUse=sorted(atoms), bondsToUse=bonds, rootedAtAtom=atom, canonical=False
        )
        pattern = f"[$({smiles})]"
        query = Chem.MolFromSmarts(pattern)
        if query is None:
            continue
        matches = mol.GetSubstructMatches(query)
        if len(matches) == 1 and matches[0][0] == atom:
            return pattern
    raise SystemExit("No SMARTS rooted at that atom matches it alone.")


def adduct(mol: Chem.Mol, atom: int) -> Chem.Mol:
    """*mol* with the warhead's double bond reduced: the form a covalent run wants.

    Gnina applies no reaction chemistry — the ligand goes in already in its bound form, with a
    hydrogen where the receptor will bond (the paper's own example is an epoxide already
    opened). 80U is cut out of the crystal as the **unreacted acrylamide**, so the Michael
    addition is done here: the C=C beside the attachment atom becomes a single bond and RDKit
    fills the hydrogens in.
    """
    editable = Chem.RWMol(mol)
    for bond in editable.GetAtomWithIdx(atom).GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE:
            bond.SetBondType(Chem.BondType.SINGLE)
            made = editable.GetMol()
            Chem.SanitizeMol(made)
            return made
    return Chem.Mol(mol)


def covalent(out: Path, modes: list[str], no_gpu: bool, position: bool, optimize: bool) -> None:
    """Gates C1 to C4: can gnina bond 80U to Cys797, where does the pose land, what comes
    back and what does it cost (``docs/dock/g0-review.md``, G5a)."""
    fixture = pocket(out)
    rec_atom, structure_atom, where = attachment(fixture.structure, fixture.residue)
    atom = ligand_atom(fixture.crystal, where)
    forms = {"deposited": fixture.crystal, "adduct": adduct(fixture.crystal, atom)}
    print(f"receptor atom {rec_atom}; ligand atom {structure_atom} "
          f"({fixture.crystal.GetAtomWithIdx(atom).GetSymbol()}{atom})")  # fmt: skip

    results = []
    for form, mol in forms.items():
        path = out / f"covalent-{form}.sdf"
        with Chem.SDWriter(str(path)) as writer:
            writer.write(mol)
        pattern = rooted_pattern(mol, atom)
        print(f"{form:<10} pattern {pattern}")
        for mode in modes:
            written = out / f"covalent-{form}-{mode}.sdf"
            arguments = [
                f"--receptor={fixture.receptor.name}",
                f"--ligand={path.name}",
                *fixture.box,
                f"--covalent_rec_atom={rec_atom}",
                f"--covalent_lig_atom_pattern={pattern}",
                "--covalent_bond_order=1",
                *(
                    [f"--covalent_lig_atom_position={where[0]},{where[1]},{where[2]}"]
                    if position
                    else []
                ),  # fmt: skip
                *(["--covalent_optimize_lig"] if optimize else []),
                f"--cnn_scoring={mode}",
                "--seed=42",
                "--cpu=1",
                f"--out={written.name}",
                *(["--no_gpu"] if no_gpu else []),
            ]
            printed, seconds = run_gnina(arguments, out)
            back = poses(written) if written.exists() else []
            rmsd = (
                rdMolAlign.CalcRMS(Chem.RemoveHs(back[0]), Chem.RemoveHs(fixture.crystal))
                if back
                else None
            )
            result = {
                "form": form,
                "cnn_scoring": mode,
                "position_given": position,
                "optimize_lig": optimize,
                "gpu": not no_gpu,
                "seconds": round(seconds, 1),
                "poses": len(back),
                # C3: the output should be the ligand alone, not the merged residue
                "atoms_in": Chem.RemoveHs(mol).GetNumAtoms(),
                "atoms_out": Chem.RemoveHs(back[0]).GetNumAtoms() if back else 0,
                "top_rmsd": None if rmsd is None else round(float(rmsd), 2),
                "top_scores": (tags(written) or [{}])[0],
                "warnings": [
                    line.strip()
                    for line in printed.splitlines()
                    if "warning" in line.lower() or "covalent" in line.lower()
                ][:5],
            }
            results.append(result)
            landed = "no pose" if rmsd is None else f"{rmsd:.2f} Å"
            verdict = "pass" if rmsd is not None and rmsd < SUCCESS_RMSD else "FAIL"
            print(f"{form:<10} {mode:<8} {seconds:6.1f} s  top pose {landed:>9}  "
                  f"{result['atoms_out']}/{result['atoms_in']} atoms  {verdict}")  # fmt: skip
            for said in result["warnings"]:
                print(f"           {said}")
    (out / "covalent.json").write_text(json.dumps(results, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("what", choices=("probe", "redock", "rescore", "covalent"))
    parser.add_argument("out", type=Path)
    parser.add_argument("--modes", default="rescore,none")
    parser.add_argument("--no-gpu", action="store_true")
    parser.add_argument(
        "--position",
        action="store_true",
        help="covalent: seed the bonding atom at its crystal place",
    )
    parser.add_argument(
        "--optimize-lig",
        action="store_true",
        help="covalent: let gnina relax the merged residue and ligand (UFF)",
    )
    args = parser.parse_args()
    if args.what == "probe":
        probe(args.out)
    elif args.what == "redock":
        redock(args.out, args.modes.split(","), args.no_gpu)
    elif args.what == "covalent":
        covalent(args.out, args.modes.split(","), args.no_gpu, args.position, args.optimize_lig)
    else:
        rescore(args.out)


if __name__ == "__main__":
    main()
