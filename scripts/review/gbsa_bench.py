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

"""MM/GBSA's G0 measurements against AmberTools' ``MMPBSA.py`` (``docs/GBSA_PLAN.md``).

    python scripts/review/gbsa_bench.py fetch   TARGET OUT
    python scripts/review/gbsa_bench.py split   TARGET OUT [--ligands N]
    python scripts/review/gbsa_bench.py amber   TARGET OUT [--batch N]
    python scripts/review/gbsa_bench.py ours    TARGET OUT [--batch N]
    python scripts/review/gbsa_bench.py score   TARGET OUT

*OUT* is a local folder (``samples/gbsa``, never committed). *TARGET* is a target of the Open
Force Field **protein-ligand-benchmark** (``tyk2``, ``cdk2``, ``p38``…), whose data is
**CC BY 4.0** (its ``LICENSE_DATA``; the code is MIT) — fetched on request only, never committed
and never shipped. Each target gives one prepared receptor, a congeneric ligand series posed in
that receptor's frame, and a measured affinity per ligand.

The comparison is deliberately arranged so that **both sides read the same Amber topologies**:
``amber`` builds them (ff14SB for the protein, GAFF2 with AM1-BCC charges for the ligand) and
runs ``MMPBSA.py`` with ``igb=8`` (GBn2) and no entropy, and ``ours`` reads those same
``prmtop`` files into OpenMM and evaluates GBn2 there. Nothing about the force field differs
between the two sides, so every difference that remains is the GB and nonpolar *implementation* —
which is what the gates are about. What chemsuite will really build its systems from (ff14SB +
OpenFF Sage with NAGL charges) is measured against the GAFF2 topology separately, as a
parameter-choice difference rather than an implementation error.

``MMPBSA.py`` is GPL-3.0 and lives in the WSL conda env ``AmberTools26`` (the one
``md_analysis_bench.py`` uses for cpptraj); the OpenMM side runs in ``cs-sim-m0``. Only this
script calls either of them — the app never does.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import urllib.request
from pathlib import Path

import numpy as np

REPO = "openforcefield/protein-ligand-benchmark"
RAW = f"https://raw.githubusercontent.com/{REPO}/main/data"
AMBER_ENV = "AmberTools26"
OPENMM_ENV = "cs-sim-m0"
#: MMPBSA.py's GB run: GBn2, no salt, every term printed, and no entropy
MMPBSA_INPUT = """MM/GBSA, chemsuite G0
&general
   startframe=1, endframe=1, interval=1, verbose=2, keep_files=0,
/
&gb
   igb=8, saltcon=0.0,
/
"""
#: kcal/mol in a kJ/mol
KCAL = 1.0 / 4.184


def wsl_path(path: Path) -> str:
    """*path* as WSL sees it: ``C:/x`` -> ``/mnt/c/x``."""
    where = path.resolve().as_posix()
    return f"/mnt/{where[0].lower()}{where[2:]}"


def in_wsl(env: str, command: str, quiet: bool = False) -> str:
    """Run *command* in the WSL conda env *env*, and give back its output."""
    shell = f"source ~/miniconda3/etc/profile.d/conda.sh && conda activate {env} && {command}"
    done = subprocess.run(["wsl", "-e", "bash", "-lc", shell], capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(done.stdout[-4000:] + done.stderr[-4000:])
    if not quiet and done.stdout.strip():
        print(done.stdout[-2000:])
    return done.stdout


# ----------------------------------------------------------------------------- fetch and split


def fetch(target: str, out: Path) -> None:
    """The target's receptor, its ligands and their measured affinities, from the benchmark."""
    folder = out / target
    folder.mkdir(parents=True, exist_ok=True)
    for name, where in (
        ("protein.pdb", f"{target}/01_protein/crd/protein.pdb"),
        ("ligands.sdf", f"{target}/02_ligands/ligands.sdf"),
        ("ligands.yml", f"{target}/00_data/ligands.yml"),
        ("target.yml", f"{target}/00_data/target.yml"),
    ):
        url = f"{RAW}/{where}"
        with urllib.request.urlopen(url, timeout=120) as answer:
            (folder / name).write_bytes(answer.read())
        print(f"{name}: {(folder / name).stat().st_size} bytes")
    (folder / "CREDIT.txt").write_text(
        "Data from the Open Force Field protein-ligand-benchmark\n"
        f"https://github.com/{REPO}\n"
        "Licensed CC BY 4.0 (its LICENSE_DATA); the repository's code is MIT.\n"
        "Fetched for local measurement only. Never committed, never shipped.\n",
        encoding="utf-8",
    )


def measured(folder: Path) -> dict[str, float]:
    """Each ligand's measured affinity as a ΔG in kcal/mol, from ``ligands.yml``.

    The file is plain enough to read without a YAML dependency: a ligand's name at the margin,
    then an indented ``measurement`` block with ``type`` (ki or ic50), ``unit`` and ``value``.
    """
    units = {"uM": 1e-6, "nM": 1e-9, "mM": 1e-3, "M": 1.0}
    found: dict[str, float] = {}
    name, kind, unit, value = "", "", "", float("nan")
    for line in (folder / "ligands.yml").read_text(encoding="utf-8").splitlines():
        if line and not line[0].isspace():
            name = line.rstrip(":").strip()
            kind, unit, value = "", "", float("nan")
        else:
            text = line.strip()
            if text.startswith("type:"):
                kind = text.split(":", 1)[1].strip()
            elif text.startswith("unit:"):
                unit = text.split(":", 1)[1].strip()
            elif text.startswith("value:"):
                value = float(text.split(":", 1)[1])
        if name and kind in ("ki", "ic50") and unit in units and value == value:
            # RT ln K at 300 K, in kcal/mol: the benchmark's own convention
            found[name] = 0.001987204 * 300.0 * float(np.log(value * units[unit]))
            name = ""
    return found


def split(target: str, out: Path, ligands: int) -> None:
    """One SDF per ligand, with its formal charge, as ``ligands/<name>.sdf``."""
    from rdkit import Chem

    folder = out / target
    where = folder / "ligands"
    where.mkdir(parents=True, exist_ok=True)
    affinity = measured(folder)
    manifest = []
    supplier = Chem.SDMolSupplier(str(folder / "ligands.sdf"), removeHs=False, sanitize=True)
    for mol in supplier:
        if mol is None:
            print("a ligand would not read; skipped")
            continue
        name = mol.GetProp("_Name")
        charge = Chem.GetFormalCharge(mol)
        Chem.MolToMolFile(mol, str(where / f"{name}.sdf"))
        manifest.append(
            {
                "name": name,
                "charge": charge,
                "atoms": mol.GetNumAtoms(),
                "elements": sorted({a.GetSymbol() for a in mol.GetAtoms()}),
                "dg_exp": affinity.get(name),
            }
        )
        if ligands and len(manifest) >= ligands:
            break
    (folder / "ligands.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    print(
        f"{len(manifest)} ligands; {sum(1 for m in manifest if m['dg_exp'] is None)} "
        "without a measured affinity"
    )


# ------------------------------------------------------------------------------ the Amber side

#: tleap: the complex, the receptor and the ligand, from the cleaned receptor and the ligand's
#: GAFF2 mol2. ``set default PBRadii mbondi3`` is GBn2's radius set, which is what ``igb=8``
#: expects and what OpenMM's own GBn2 assigns from the topology.
TLEAP = """source leaprc.protein.ff14SB
source leaprc.gaff2
set default PBRadii mbondi3
rec = loadPdb receptor.pdb
lig = loadMol2 ligand.mol2
loadAmberParams ligand.frcmod
com = combine {rec lig}
saveAmberParm rec receptor.prmtop receptor.inpcrd
saveAmberParm lig ligand.prmtop ligand.inpcrd
saveAmberParm com complex.prmtop complex.inpcrd
savePdb com complex.pdb
quit
"""


def kept(path: Path, manifest: list[dict]) -> dict:
    """What an earlier call of a step already measured, for the ligands still in *manifest*.

    Each step saves after every ligand and skips the ones it has, so a run that is stopped part
    way (the full tyk2 series was, once, when the machine ran low on memory) picks up where it
    left off instead of starting again.
    """
    if not path.exists():
        return {}
    names = {entry["name"] for entry in manifest}
    saved = json.loads(path.read_text(encoding="utf-8"))
    return {name: value for name, value in saved.items() if name in names}


def amber(target: str, out: Path, batch: int = 0) -> None:
    """Build the three topologies per ligand and run ``MMPBSA.py`` on the posed complex.

    At most *batch* ligands not yet measured are done in one call (0: all of them).
    """
    folder = out / target
    manifest = json.loads((folder / "ligands.json").read_text(encoding="utf-8"))
    base = wsl_path(folder)
    saved = folder / "amber.json"
    results = kept(saved, manifest)
    if not (folder / "receptor.pdb").exists():
        # the receptor once: pdb4amber strips waters and anything else tleap would not know
        in_wsl(
            AMBER_ENV,
            f"cd {base} && pdb4amber -i protein.pdb -o receptor.pdb --dry --nohyd "
            "--reduce > pdb4amber.log 2>&1 || "
            "pdb4amber -i protein.pdb -o receptor.pdb --dry > pdb4amber.log 2>&1",
        )
    done = 0
    for entry in manifest:
        name, charge = entry["name"], entry["charge"]
        if name in results:
            continue
        if batch and done >= batch:
            break
        work = folder / "work" / name
        work.mkdir(parents=True, exist_ok=True)
        here = wsl_path(work)
        (work / "mmpbsa.in").write_text(MMPBSA_INPUT, encoding="utf-8")
        (work / "tleap.in").write_text(TLEAP, encoding="utf-8")
        steps = " && ".join(
            [
                f"cd {here}",
                f"cp {base}/receptor.pdb .",
                f"cp {base}/ligands/{name}.sdf ligand.sdf",
                f"antechamber -i ligand.sdf -fi sdf -o ligand.mol2 -fo mol2 -c bcc -at gaff2 "
                f"-nc {charge} -s 2 -pf y > antechamber.log 2>&1",
                "parmchk2 -i ligand.mol2 -f mol2 -o ligand.frcmod -s gaff2",
                "tleap -f tleap.in > tleap.log 2>&1",
                # one frame: the posed complex as tleap wrote it
                "printf 'parm complex.prmtop\\ntrajin complex.inpcrd\\ntrajout traj.mdcrd "
                "crd\\ngo\\nquit\\n' > cpptraj.in",
                "cpptraj -i cpptraj.in > cpptraj.log 2>&1",
                "MMPBSA.py -O -i mmpbsa.in -o results.dat -eo results.csv -cp complex.prmtop "
                "-rp receptor.prmtop -lp ligand.prmtop -y traj.mdcrd > mmpbsa.log 2>&1",
            ]
        )
        print(f"- {name} (charge {charge:+d})", flush=True)
        in_wsl(AMBER_ENV, steps, quiet=True)
        results[name] = read_mmpbsa(work / "results.csv")
        saved.write_text(json.dumps(results, indent=1), encoding="utf-8")
        done += 1
    print(f"{len(results)} of {len(manifest)} ligands measured by MMPBSA.py")


#: the terms MMPBSA.py's ``-eo`` CSV holds for a GB run, as we name them
TERMS = {"VDWAALS": "vdw", "EEL": "elec", "EGB": "egb", "ESURF": "esurf"}


def read_mmpbsa(csv_path: Path) -> dict:
    """The complex, receptor and ligand energies of frame 1, from ``MMPBSA.py -eo``.

    The file is written as three labelled blocks (``Complex Energy Terms``,
    ``Receptor…``, ``Ligand…``), each a header row then one row per frame.
    """
    found: dict[str, dict[str, float]] = {}
    which, header = "", []
    for row in csv.reader(csv_path.read_text(encoding="utf-8").splitlines()):
        if not row:
            which, header = "", []
            continue
        first = row[0].strip()
        if first.endswith("Energy Terms"):
            which = first.split()[0].lower()
            header = []
            found[which] = {}
        elif which and not header:
            header = [c.strip() for c in row]
        elif which and header and first.isdigit():
            for column, value in zip(header, row, strict=False):
                if column in TERMS:
                    found[which][TERMS[column]] = float(value)
            which = ""  # frame 1 only
    out = {
        "complex": found.get("complex", {}),
        "receptor": found.get("receptor", {}),
        "ligand": found.get("ligand", {}),
    }
    out["delta"] = {
        term: out["complex"].get(term, float("nan"))
        - out["receptor"].get(term, float("nan"))
        - out["ligand"].get(term, float("nan"))
        for term in ("vdw", "elec", "egb", "esurf")
    }
    out["delta"]["total"] = sum(out["delta"].values())
    return out


# ----------------------------------------------------------------------------- our (OpenMM) side

#: Read the same three prmtops, build GBn2 as OpenMM does, and report each term of each system
#: at the coordinates tleap wrote. ``gbsaModel`` is given twice so the nonpolar (ACE) term can
#: be separated from the polar GB one, and the charges are zeroed in a copy to separate van der
#: Waals from electrostatics. ``extdiel`` 80.0 and no cutoff match MMPBSA.py's sander input.
OPENMM_SCRIPT = r"""
import json, sys, time
import openmm, openmm.app as app, openmm.unit as u

KCAL = 1.0 / 4.184
work = sys.argv[1]
out = {}
for which in ("complex", "receptor", "ligand"):
    prmtop = app.AmberPrmtopFile(work + "/" + which + ".prmtop")
    crd = app.AmberInpcrdFile(work + "/" + which + ".inpcrd")
    energies = {}
    for label, sa in (("gb_ace", "ACE"), ("gb_only", None)):
        for zeroed in (False, True):
            system = prmtop.createSystem(implicitSolvent=app.GBn2, soluteDielectric=1.0,
                                         solventDielectric=80.0, implicitSolventSaltConc=0.0,
                                         nonbondedMethod=app.NoCutoff, constraints=None,
                                         gbsaModel=sa, removeCMMotion=False)
            groups = {}
            for i, force in enumerate(system.getForces()):
                force.setForceGroup(i)
                groups[type(force).__name__] = i
                if zeroed and isinstance(force, openmm.NonbondedForce):
                    for p in range(force.getNumParticles()):
                        q, sigma, eps = force.getParticleParameters(p)
                        force.setParticleParameters(p, 0.0, sigma, eps)
                    for e in range(force.getNumExceptions()):
                        p1, p2, qq, sigma, eps = force.getExceptionParameters(e)
                        force.setExceptionParameters(e, p1, p2, 0.0, sigma, eps)
            context = openmm.Context(system, openmm.VerletIntegrator(0.001),
                                     openmm.Platform.getPlatformByName("Reference"))
            context.setPositions(crd.positions)
            tag = label + ("_novdwq" if zeroed else "")
            for name, group in groups.items():
                state = context.getState(getEnergy=True, groups={group})
                value = state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole) * KCAL
                energies[tag + "/" + name] = value
            del context
    out[which] = energies
json.dump(out, open(work + "/openmm.json", "w"), indent=1)
"""


#: The GB radius and screen OpenMM gives every atom of the complex, beside the ones tleap wrote
#: into the prmtop (``set default PBRadii mbondi3``). A GBn2 ``CustomGBForce``'s per-particle
#: parameters are ``charge``, ``or`` (the offset radius) and ``sr`` (the scaled offset radius),
#: then GBn2's own alpha, beta and gamma. The radius is ``or + 0.0195141`` nm — GBn2's offset,
#: not the 0.009 nm of the older models, which is easy to get wrong and makes every radius look
#: 0.105 Å too small — and the screen is ``sr / or``.
RADII_SCRIPT = r"""
import json, sys
import openmm, openmm.app as app
work = sys.argv[1]
prmtop = app.AmberPrmtopFile(work + "/complex.prmtop")
system = prmtop.createSystem(implicitSolvent=app.GBn2, nonbondedMethod=app.NoCutoff,
                             constraints=None, removeCMMotion=False)
gb = [f for f in system.getForces() if isinstance(f, openmm.CustomGBForce)][0]
rows = []
for atom in prmtop.topology.atoms():
    params = list(gb.getParticleParameters(atom.index))
    charge, offset, scaled = params[0], params[1], params[2]
    alpha, beta, gamma = (params[3:6] + [0.0, 0.0, 0.0])[:3]
    rows.append({"index": atom.index, "name": atom.name, "residue": atom.residue.name,
                 "element": atom.element.symbol if atom.element else "?",
                 "radius": (offset + 0.0195141) * 10.0,  # GBn2's own offset, in nm
                 "screen": scaled / offset if offset else 0.0,
                 "alpha": alpha, "beta": beta, "gamma": gamma})
json.dump(rows, open(work + "/openmm_radii.json", "w"))
"""
#: the same two numbers as tleap wrote them, through parmed
PARMED_SCRIPT = r"""
import json, sys
import parmed
work = sys.argv[1]
top = parmed.load_file(work + "/complex.prmtop")
json.dump([{"index": a.idx, "name": a.name, "residue": a.residue.name,
            "radius": a.solvent_radius, "screen": a.screen} for a in top.atoms],
          open(work + "/amber_radii.json", "w"))
"""


def radii(target: str, out: Path) -> None:
    """Gate 4: the GB radius and screen of every atom, ours beside tleap's, ligand included."""
    folder = out / target
    manifest = json.loads((folder / "ligands.json").read_text(encoding="utf-8"))
    ours_script, theirs_script = folder / "radii_openmm.py", folder / "radii_parmed.py"
    ours_script.write_text(RADII_SCRIPT, encoding="utf-8")
    theirs_script.write_text(PARMED_SCRIPT, encoding="utf-8")
    report = {}
    for entry in manifest:
        work = folder / "work" / entry["name"]
        if not (work / "complex.prmtop").exists():
            continue
        in_wsl(OPENMM_ENV, f"python -I {wsl_path(ours_script)} {wsl_path(work)}", quiet=True)
        in_wsl(AMBER_ENV, f"python -I {wsl_path(theirs_script)} {wsl_path(work)}", quiet=True)
        mine = json.loads((work / "openmm_radii.json").read_text(encoding="utf-8"))
        theirs = json.loads((work / "amber_radii.json").read_text(encoding="utf-8"))
        ligand = {a["residue"] for a in mine} - {a["residue"] for a in mine[: len(theirs) - 1]}
        differences = []
        for a, b in zip(mine, theirs, strict=True):
            if abs(a["radius"] - b["radius"]) > 1e-4:
                differences.append(
                    {
                        "index": a["index"],
                        "atom": f"{a['residue']}:{a['name']}",
                        "element": a["element"],
                        "ours": [round(a["radius"], 4), round(a["screen"], 4)],
                        "amber": [round(b["radius"], 4), round(b["screen"], 4)],
                    }
                )
        default = [a for a in mine if (a["alpha"], a["beta"], a["gamma"]) == (1.0, 0.8, 4.851)]
        screens = sorted(
            {
                (a["element"], round(a["screen"], 4), round(b["screen"], 4))
                for a, b in zip(mine, theirs, strict=True)
            }
        )
        report[entry["name"]] = {
            "atoms": len(mine),
            "radius_differences": differences,
            "screens_ours_vs_prmtop": [
                {"element": e, "ours": o, "prmtop": p} for e, o, p in screens
            ],
            "atoms_on_gbn2_defaults": [
                {"atom": f"{a['residue']}:{a['name']}", "element": a["element"]} for a in default
            ],
            "ligand_residues": sorted(ligand),
        }
        print(
            f"— {entry['name']}: {len(differences)} of {len(mine)} radii differ from "
            f"tleap's, {len(default)} atoms on GBn2's default alpha/beta/gamma"
        )
    (folder / "radii.json").write_text(json.dumps(report, indent=1), encoding="utf-8")


def ours(target: str, out: Path, batch: int = 0) -> None:
    """OpenMM's GBn2 on the same topologies, per ligand; *batch* as for :func:`amber`."""
    folder = out / target
    manifest = json.loads((folder / "ligands.json").read_text(encoding="utf-8"))
    script = folder / "openmm_side.py"
    script.write_text(OPENMM_SCRIPT, encoding="utf-8")
    saved = folder / "ours.json"
    found = kept(saved, manifest)
    done = 0
    for entry in manifest:
        name = entry["name"]
        work = folder / "work" / name
        if name in found:
            continue
        if not (work / "complex.prmtop").exists():
            print(f"- {name}: no topology yet; skipped")
            continue
        if batch and done >= batch:
            break
        print(f"- {name}", flush=True)
        in_wsl(OPENMM_ENV, f"python -I {wsl_path(script)} {wsl_path(work)}", quiet=True)
        found[name] = terms_of(json.loads((work / "openmm.json").read_text("utf-8")))
        saved.write_text(json.dumps(found, indent=1), encoding="utf-8")
        done += 1
    print(f"{len(found)} of {len(manifest)} ligands measured by OpenMM")


def terms_of(raw: dict) -> dict:
    """OpenMM's energies, named as MMPBSA.py names its own, and the three-system difference.

    ``vdw`` is the nonbonded energy with every charge zeroed; ``elec`` is what the charges add;
    ``egb`` is the polar GB term (the GB force without its nonpolar part, charges on);
    ``esurf`` is what the ACE nonpolar term adds. Bonded terms are reported as they stand so
    that their cancellation in the difference can be checked rather than assumed.
    """
    kept: dict[str, dict[str, float]] = {}
    for which, energies in raw.items():
        nb = "gb_ace/NonbondedForce"
        gb = "gb_ace/CustomGBForce"
        gb_only = "gb_only/CustomGBForce"
        bonded = sum(
            value
            for key, value in energies.items()
            if key.startswith("gb_ace/")
            and key.split("/")[1]
            in ("HarmonicBondForce", "HarmonicAngleForce", "PeriodicTorsionForce")
        )
        kept[which] = {
            "vdw": energies[f"gb_ace_novdwq/{nb.split('/')[1]}"],
            "elec": energies[nb] - energies[f"gb_ace_novdwq/{nb.split('/')[1]}"],
            "egb": energies[gb_only],
            "esurf": energies[gb] - energies[gb_only],
            "bonded": bonded,
        }
    delta = {
        term: kept["complex"][term] - kept["receptor"][term] - kept["ligand"][term]
        for term in ("vdw", "elec", "egb", "esurf", "bonded")
    }
    delta["total"] = sum(delta[t] for t in ("vdw", "elec", "egb", "esurf"))
    return {**kept, "delta": delta}


# ------------------------------------------------------------------------------------- scoring


def spearman(a: list[float], b: list[float]) -> float:
    """Spearman's ρ, without scipy (this script runs where numpy alone is sure to be)."""
    x, y = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = rank(x[ok]), rank(y[ok])
    if len(x) < 3:
        return float("nan")
    x, y = x - x.mean(), y - y.mean()
    return float(x @ y / np.sqrt((x @ x) * (y @ y)))


def rank(values: np.ndarray) -> np.ndarray:
    """Ranks, ties averaged."""
    order = np.argsort(values, kind="stable")
    out = np.empty(len(values), float)
    out[order] = np.arange(len(values), dtype=float)
    for value in np.unique(values):
        same = values == value
        if same.sum() > 1:
            out[same] = out[same].mean()
    return out


def score(target: str, out: Path) -> None:
    """The tables ``docs/gbsa/g0-review.md`` quotes."""
    folder = out / target
    manifest = json.loads((folder / "ligands.json").read_text(encoding="utf-8"))
    amber_side = json.loads((folder / "amber.json").read_text(encoding="utf-8"))
    our_side = json.loads((folder / "ours.json").read_text(encoding="utf-8"))
    rows, exp, theirs = [], [], []
    for entry in manifest:
        name = entry["name"]
        if name not in amber_side or name not in our_side:
            continue
        a, b = amber_side[name]["delta"], our_side[name]["delta"]
        rows.append(
            {
                "ligand": name,
                "elements": "".join(entry["elements"]),
                **{f"d_{t}": round(a[t] - b[t], 4) for t in ("vdw", "elec", "egb", "esurf")},
                "amber_total": round(a["total"], 3),
                "ours_total": round(b["total"], 3),
                "bonded_ours": round(b["bonded"], 6),
                "dg_exp": entry["dg_exp"],
            }
        )
        if entry["dg_exp"] is not None:
            exp.append(entry["dg_exp"])
            theirs.append(a["total"])
    summary = {
        "target": target,
        "ligands": len(rows),
        "worst_abs_difference_kcal": {
            term: round(max(abs(r[f"d_{term}"]) for r in rows), 4) if rows else None
            for term in ("vdw", "elec", "egb", "esurf")
        },
        "worst_bonded_residual_kcal": round(
            max((abs(r["bonded_ours"]) for r in rows), default=float("nan")), 6
        ),
        "mmpbsa_spearman_vs_experiment": round(spearman(theirs, exp), 3),
        "rows": rows,
    }
    (folder / "score.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "rows"}, indent=1))
    # ASCII only: a Windows console writes cp1252 and a delta would not encode
    print(
        f"\n{'ligand':<14}{'d_vdw':>9}{'d_elec':>9}{'d_EGB':>9}{'d_ESURF':>9}"
        f"{'amber':>10}{'ours':>10}"
    )
    for r in rows:
        print(
            f"{r['ligand']:<14}{r['d_vdw']:9.3f}{r['d_elec']:9.3f}{r['d_egb']:9.3f}"
            f"{r['d_esurf']:9.3f}{r['amber_total']:10.2f}{r['ours_total']:10.2f}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("fetch", "split", "amber", "radii", "ours", "score"))
    parser.add_argument("target")
    parser.add_argument("out", type=Path)
    parser.add_argument("--ligands", type=int, default=0, help="at most this many ligands")
    parser.add_argument(
        "--batch", type=int, default=0, help="amber, ours: at most this many new ligands"
    )
    args = parser.parse_args()
    if args.step == "fetch":
        fetch(args.target, args.out)
    elif args.step == "split":
        split(args.target, args.out, args.ligands)
    elif args.step == "amber":
        amber(args.target, args.out, args.batch)
    elif args.step == "radii":
        radii(args.target, args.out)
    elif args.step == "ours":
        ours(args.target, args.out, args.batch)
    else:
        score(args.target, args.out)


if __name__ == "__main__":
    main()
