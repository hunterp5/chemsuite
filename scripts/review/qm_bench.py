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

"""X0's measurements for the semi-empirical layer (``docs/QM_PLAN.md``).

    python scripts/review/qm_bench.py strain  LIGANDS OUT [--reference SDF] [--names CSV] [--level]
    python scripts/review/qm_bench.py repeat  LIGANDS OUT [--limit N] [--times 2]
    python scripts/review/qm_bench.py charges LIGANDS OUT [--limit N]
    python scripts/review/qm_bench.py method  LIGANDS OUT [--limit N]
    python scripts/review/qm_bench.py refuse  OUT
    python scripts/review/qm_bench.py report  OUT
    python scripts/review/qm_bench.py poses   DOCUMENT.cspx OUT [--limit N]
    python scripts/review/qm_bench.py torsion LIGANDS OUT [--limit N] [--points 36]
    python scripts/review/qm_bench.py solvent LIGANDS OUT [--limit N] [--solvent water]
    python scripts/review/qm_bench.py tautomer PAIRS OUT [--limit N] [--conformers 5] [--jobs 1]

*LIGANDS* is an SDF of posed ligands with hydrogens — **LigBoundConf 2.0**'s
``ligboundconf_2_raw.sdf``, the geometries as the PDB deposited them. *OUT* is a local folder
(``samples/qm``, never committed). The set is fetched by hand rather than by this script: its
license has to be read before it is used for anything, and if it states none it is treated as
DUD-E and LIT-PCBA are — local measurement only, never committed or shipped.

**What the set actually carries, which is not what the plan assumed.** There is no published
strain to read off a tag: the SD files hold no tags at all and not even a molecule name. What
they hold is the same ligands three times over — as deposited, relaxed with GFN2-xTB at
``crude``, and from a CREST search (see which file is which, below) — and the DFT
single points behind the paper's own strain are in a parquet of RDKit binary objects, which the
app's interpreter has no reader for and is not getting one. The paper's number is in any case a
*global* strain at ``ωB97M-D3(BJ)/def2-TZVPPD``, which is X3's business and not this layer's.

So gate 1 compares what is actually comparable, and it is a closer comparison than a published
number would have been: the set ships a **published GFN2 relaxation of the same structures**, and
chemsuite relaxes them itself and single-points theirs.

**The two reference files are swapped against their names, and the names are not to be trusted.**
``ligboundconf_2_crest_global_min.sdf`` holds the GFN2 *local* minima — 0.10 Å from the raw pose,
which is what the paper's "average RMS displacement of 0.20 Å" describes — and
``ligboundconf_2_xtb_local_min.sdf`` holds the CREST *global* minima, 1.44 Å away. The card's own
file list names them a third way again (``_crest_local_min``, ``_xtb_global_min``), and the commit
history shows both were renamed in place. What identifies them is the measurement, not the name,
so pass ``--reference ligboundconf_2_crest_global_min.sdf`` for gate 1. Measuring against the
other file is a preview of X3's global strain, which is a different question.

Two minima of one method on one molecule, so the energies are on the same scale and subtract:
*gap* is theirs minus ours in kcal/mol, and *apart* is how far the two geometries sit. Run it at
``--level crude``, the level the published minima were made at, and chemsuite should land where
they landed; at chemsuite's own ``normal`` it should land at or below them, because ``crude``
stops earlier.

The three files are paired by canonical SMILES rather than by line order — they hold 3,199,
2,728 and 3,137 records, so there is no line order to trust — and only where the key belongs to
exactly one record in each, which is 1,870 ligands. ``--names SMILES.csv`` puts the PDB ligand
ids back on the rows, so a chemist can read gate 5's column and disagree with it by name.

Which gate each subcommand feeds (``docs/qm/x0-review.md``):

- ``strain`` — gates 1 and 2: the strain of every ligand, and what it cost in seconds.
- ``repeat`` — gate 4: the same ligands run again, to see whether the number moves. Run it on both
  machines; the gate is about agreement across them as much as within one.
- ``charges`` — gate 5: what charge and how many unpaired electrons chemsuite derives for each
  ligand, for a chemist to read down the column and disagree with.
- ``method`` — gate 6: GFN-FF against GFN2 on the same ligands.
- ``refuse`` — gate 3: the awkward molecules, each turned down by name against the real binary.
- ``report`` — the tables the review quotes, from whatever the others have written.

``poses`` belongs to **X1** rather than to X0's gates, and measures something the sets above
cannot: the strain of **real docked poses**, read straight out of a saved viewer document
(``.cspx``), under each of the three preparations :mod:`~chemsuite.chem.qm.strain` offers.
A docked pose is not a deposited one — meeko places its hydrogens and Vina never moves a bond
length — so how much of its apparent strain is the geometry and how much is the method
disagreeing with whatever built the molecule is a question only docked poses can answer
(``docs/qm/x1-review.md``).

``torsion`` and ``solvent`` are X4's (``docs/qm/x4-review.md``): a bond's GFN2 profile against
MMFF94's, and the same profile in an implicit solvent against the gas phase.

``tests/chem/qm/`` holds gate 3 against a stand-in; ``refuse`` is the same list against
the real binary, because what the review has to know is that chemsuite turns a molecule down
*before* xtb does, and says something more useful than xtb would.

**This script is the only thing that measures xtb against a published set.** The app never reads
these files, and nothing here is imported by it.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import re
import statistics
import subprocess
import sys
import tempfile
import time
from dataclasses import asdict, dataclass
from pathlib import Path

from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from chemsuite.chem.qm import molecule, run, strain, tautomers  # noqa: E402
from chemsuite.chem.qm.errors import NotInstalled, QmError  # noqa: E402
from chemsuite.chem.qm.program import Program, configured  # noqa: E402


@dataclass
class Row:
    """One ligand's measurement, as a line of the CSV the review reads."""

    name: str
    atoms: int
    charge: int
    unpaired: int
    strain: float | None = None
    pose: float | None = None
    relaxed: float | None = None
    moved: float | None = None
    #: how far the preparation moved the heavy atoms before the energy was taken (Å)
    settled: float | None = None
    seconds: float | None = None
    #: the published minimum's energy, single-pointed with the same settings (Hartree)
    published: float | None = None
    #: kcal/mol, theirs minus ours: positive where chemsuite found the lower minimum
    gap: float | None = None
    #: Å, heavy-atom RMSD between chemsuite's minimum and the published one
    apart: float | None = None
    refused: str = ""


def engine(threads: int = 1) -> Program:
    """The xtb to measure: whatever this machine has, said plainly if it has none.

    X0 is the phase that decides which build gets pinned, so the benchmark deliberately does not
    go through :func:`install.download` — there is nothing pinned to download yet. Point it at a
    conda-forge or package-manager xtb and record the version in the review.
    """
    try:
        return configured(threads=threads)
    except NotInstalled as absent:
        raise SystemExit(
            f"{absent} Install one (conda-forge has every platform) and put it on PATH; "
            "its version goes in docs/qm/x0-review.md."
        ) from absent


def ligands(path: Path, limit: int = 0) -> list[Chem.Mol]:
    """The molecules in *path*, hydrogens kept, at most *limit* of them."""
    RDLogger.DisableLog("rdApp.warning")
    found: list[Chem.Mol] = []
    for mol in Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True):
        if mol is None:
            continue
        found.append(mol)
        if limit and len(found) >= limit:
            break
    if not found:
        raise SystemExit(f"{path} has no molecules chemsuite could read.")
    return found


def key(mol: Chem.Mol) -> str:
    """What pairs one record with the same ligand in another of the set's files.

    The canonical SMILES of the heavy-atom skeleton: the files carry no name and no tag, and
    their record counts differ, so there is no line order to pair by.
    """
    return Chem.MolToSmiles(Chem.RemoveHs(mol))


def labels(path: Path | None) -> dict[str, str]:
    """PDB ligand ids by key, from the set's ``SMILES.csv``, where one id owns the key."""
    if path is None or not path.is_file():
        return {}
    found: dict[str, list[str]] = {}
    with open(path, newline="", encoding="utf-8") as held:
        for row in csv.DictReader(held):
            mol = Chem.MolFromSmiles(row.get("SMILES", ""))
            if mol is not None:
                found.setdefault(key(mol), []).append(row["ligand_id"])
    return {held_key: ids[0] for held_key, ids in found.items() if len(ids) == 1}


def published(path: Path | None) -> dict[str, Chem.Mol]:
    """The published minima by key, where the key belongs to exactly one record."""
    if path is None:
        return {}
    found: dict[str, list[Chem.Mol]] = {}
    for mol in ligands(path):
        found.setdefault(key(mol), []).append(mol)
    return {held_key: mols[0] for held_key, mols in found.items() if len(mols) == 1}


@dataclass(frozen=True)
class Reference:
    """The published set to measure against: its minima, and the ids to name rows by."""

    minima: dict[str, Chem.Mol]
    ids: dict[str, str]

    @classmethod
    def none(cls) -> Reference:
        """Nothing to measure against: the subcommands that need no published set."""
        return cls({}, {})

    @classmethod
    def read(cls, args: argparse.Namespace) -> Reference:
        minima = published(getattr(args, "reference", None))
        ids = labels(getattr(args, "names", None))
        if minima or ids:
            print(f"{len(minima)} published minima, {len(ids)} named ligands")
        return cls(minima, ids)


def named(mol: Chem.Mol, number: int, against: Reference) -> str:
    """The ligand's PDB id where the set gives one, else its place in the file.

    LigBoundConf 2.0's SD files carry no molecule name at all, so the ``_Name`` an SDF would
    normally hold is empty and the id has to come back through the SMILES index.
    """
    held = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
    return held or against.ids.get(key(mol)) or f"ligand-{number}"


def describe(mol: Chem.Mol, number: int, against: Reference) -> Row:
    """A row with what is known before anything is run."""
    from chemsuite.chem.qm import molecule

    return Row(
        name=named(mol, number, against),
        atoms=mol.GetNumAtoms(),
        charge=molecule.charge_of(mol),
        unpaired=molecule.unpaired_of(mol),
    )


def measure(
    mol: Chem.Mol,
    number: int,
    program: Program,
    options: run.Options,
    against: Reference | None = None,
    prepare: str = strain.AS_IS,
    force: float = strain.FORCE_CONSTANT,
) -> Row:
    """One ligand's strain, or the reason there is none. Never raises for a bad molecule."""
    against = against or Reference.none()
    row = describe(mol, number, against)
    try:
        found, relaxed = strain.local(mol, program, options, prepare=prepare, force_constant=force)
    except QmError as refused:
        row.refused = str(refused)
        return row
    row.strain = found.kcal
    row.pose = found.pose
    row.relaxed = found.relaxed
    row.moved = found.moved
    row.settled = found.settled
    row.seconds = found.seconds
    theirs = against.minima.get(key(mol))
    if theirs is not None:
        _compare(row, relaxed, theirs, program, options)
    return row


def _compare(
    row: Row, ours: Chem.Mol, theirs: Chem.Mol, program: Program, options: run.Options
) -> None:
    """Gate 1: the published minimum single-pointed with the same settings, against ours.

    Both numbers are GFN2 energies of one molecule, so they subtract. A positive *gap* means
    chemsuite's optimizer found the lower minimum, which is what ``normal`` against the published
    ``crude`` should give; a large negative one would mean it stopped somewhere worse.
    """
    from rdkit.Chem import rdMolAlign

    try:
        at_theirs = run.single_point(theirs, program, options)
    except QmError as refused:
        row.refused = f"the published minimum: {refused}"
        return
    row.published = at_theirs.energy
    row.gap = (at_theirs.energy - (row.relaxed or 0.0)) * run.HARTREE_KCAL
    try:
        row.apart = rdMolAlign.GetBestRMS(Chem.RemoveHs(Chem.Mol(ours)), Chem.RemoveHs(theirs))
    except RuntimeError:  # the two records are the same ligand but RDKit could not map them
        row.apart = None


def write(rows: list[Row], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(asdict(rows[0])))
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)
    print(f"wrote {len(rows)} rows to {path}")


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as held:
        return list(csv.DictReader(held))


def options_from(args: argparse.Namespace, method: str = run.GFN2) -> run.Options:
    return run.Options(
        method=method, solvent=args.solvent, level=getattr(args, "level", run.NORMAL)
    )


# -- the subcommands ----------------------------------------------------------------------------
def do_strain(args: argparse.Namespace) -> None:
    """Gates 1 and 2: every ligand's strain and what it cost."""
    program = engine(args.threads)
    print(f"xtb {run.version(program)}, {args.threads} thread(s), solvent={args.solvent or 'gas'}")
    against = Reference.read(args)
    rows: list[Row] = []
    started = time.monotonic()
    for number, mol in enumerate(ligands(args.ligands, args.limit), 1):
        rows.append(
            measure(
                mol,
                number,
                program,
                options_from(args),
                against,
                args.prepare,
                args.force_constant,
            )  # fmt: skip
        )
        if number % 25 == 0:
            print(f"  {number} ligands, {time.monotonic() - started:.0f} s")
    name = f"strain-{args.solvent or 'gas'}-{args.level}"
    if args.prepare:  # X0's own files have no suffix, and are not to be written over
        name = f"{name}-{args.prepare}"
    if args.prepare == strain.RESTRAINED:
        name = f"{name}-{args.force_constant:g}"
    write(rows, args.out / f"{name}.csv")


@dataclass
class PoseRow:
    """One docked pose under all three preparations, as a line of X1's CSV."""

    protein: str
    run: int
    ligand: str
    rank: int
    atoms: int
    charge: int
    affinity: float
    #: strain in kcal/mol, the heavy-atom RMSD its relaxation shed (Å), and the seconds it cost,
    #: one set per preparation. "" where that preparation refused the pose, with why in *refused*.
    as_is: float | None = None
    as_is_moved: float | None = None
    as_is_seconds: float | None = None
    hydrogens: float | None = None
    hydrogens_moved: float | None = None
    hydrogens_seconds: float | None = None
    restrained: float | None = None
    restrained_moved: float | None = None
    restrained_seconds: float | None = None
    refused: str = ""


def docked_poses(document: Path, limit: int = 0) -> list[tuple[str, int, object]]:
    """Every pose in the viewer document at *document*: ``(protein, run number, pose)``.

    Read through the viewer's own session reader, so what is measured is exactly what docking
    produced and what the Poses pane shows — no export step to go wrong in between.
    """
    from chemsuite.apps.viewer.workspace import file as session
    from chemsuite.apps.viewer.workspace.poses import runs_from_json

    try:
        state = session.read(document).state or {}
    except session.SessionFileError as bad:
        raise SystemExit(f"{document}: {bad}") from bad
    found: list[tuple[str, int, object]] = []
    for protein, saved in (state.get("poses") or {}).items():
        for each in runs_from_json(saved):
            for pose in each.poses:
                found.append((protein, each.number, pose))
                if limit and len(found) >= limit:
                    return found
    if not found:
        raise SystemExit(f"{document} holds no docked poses; dock a set in the viewer first.")
    return found


def measure_pose(
    protein: str,
    number: int,
    pose,
    program: Program,
    options: run.Options,
    force: float = strain.FORCE_CONSTANT,
) -> PoseRow:
    """One pose's strain under each preparation. Never raises for a pose xtb cannot do."""
    from chemsuite.chem.qm import molecule

    RDLogger.DisableLog("rdApp.warning")
    mol = Chem.MolFromMolBlock(pose.molblock, removeHs=False)
    if mol is None or not mol.GetNumAtoms():
        return PoseRow(protein, number, pose.ligand, pose.rank, 0, 0, pose.affinity,
                       refused="its pose could not be read")  # fmt: skip
    row = PoseRow(
        protein=protein,
        run=number,
        ligand=pose.ligand,
        rank=pose.rank,
        atoms=mol.GetNumAtoms(),
        charge=molecule.charge_of(mol),
        affinity=pose.affinity,
    )
    for prepare, name in (
        (strain.AS_IS, "as_is"),
        (strain.HYDROGENS, "hydrogens"),
        (strain.RESTRAINED, "restrained"),
    ):
        try:
            found, _relaxed = strain.local(
                mol, program, options, prepare=prepare, force_constant=force
            )
        except QmError as refused:
            row.refused = f"{name or 'as it stands'}: {refused}"
            continue
        setattr(row, name, found.kcal)
        setattr(row, f"{name}_moved", found.moved)
        setattr(row, f"{name}_seconds", found.seconds)
    return row


@dataclass
class TorsionRow:
    """One bond scanned both ways — GFN2 and MMFF94 — as a line of X4's CSV."""

    ligand: str
    atoms: int
    bond: str
    #: how far the worst point of the GFN2 scan ended from the angle it was asked for (degrees)
    drift: float | None = None
    #: the GFN2 profile's highest point above its lowest, in kcal/mol: the barrier it found
    gfn2_barrier: float | None = None
    gfn2_seconds: float | None = None
    #: the same, from MMFF94's scan of the same bond at the same points
    mmff_barrier: float | None = None
    mmff_seconds: float | None = None
    #: the largest disagreement between the two profiles, each read above its own lowest point
    apart: float | None = None
    #: where each method puts the bond's lowest point, in degrees
    gfn2_best: float | None = None
    mmff_best: float | None = None
    #: what a cheaper walk costs the profile, against the full one, in kcal/mol
    one_way: float | None = None
    half_points: float | None = None
    third_points: float | None = None
    two_starts: float | None = None
    #: the same scan run twice: the largest difference between the two profiles (gate 5)
    repeated: float | None = None
    refused: str = ""


def _apart(one, two) -> float:
    """How far two profiles sit apart, in kcal/mol, each read above its own lowest point."""
    import numpy as np

    return float(np.abs((one - one.min()) - (two - two.min())).max())


def _best_angle(profile) -> float:
    """Where a profile's lowest point is, in degrees."""
    import numpy as np

    from chemsuite.chem.torsions import histogram

    return float(histogram.CENTERS[int(np.argmin(profile.energies))])


def measure_torsion(
    mol: Chem.Mol,
    name: str,
    torsion,
    program: Program,
    options: run.Options,
    library,
    args: argparse.Namespace,
) -> TorsionRow:
    """One bond: the GFN2 profile, the MMFF94 profile of the same bond, what the cheaper walks
    cost, and whether the same scan twice gives the same answer."""
    from chemsuite.chem.torsions import energy as mm
    from chemsuite.chem.torsions import gfn2 as qm

    b, c = torsion.bond
    row = TorsionRow(ligand=name, atoms=mol.GetNumAtoms(), bond=f"{b}-{c}")
    quad = qm.quad_of(torsion, library)
    shape = {
        "points": args.points,
        "both_ways": True,
        "starts": (0.0,),
        "tolerance": args.tolerance,
        "bond": torsion.bond,
    }
    try:
        started = time.monotonic()
        full, seen = qm.walked(mol, quad, program, options=options, **shape)
        row.gfn2_seconds = round(time.monotonic() - started, 2)
    except QmError as refused:
        row.refused = str(refused)
        return row
    row.gfn2_barrier = round(float(full.energies.max()), 2)
    row.gfn2_best = _best_angle(full)
    row.drift = round(max(point.drift for point in seen), 2)

    started = time.monotonic()
    force_field = mm.for_torsion(mol, torsion, library, points=args.points)
    row.mmff_seconds = round(time.monotonic() - started, 2)
    if force_field:
        row.mmff_barrier = round(float(force_field.energies.max()), 2)
        row.mmff_best = _best_angle(force_field)
        row.apart = round(_apart(full.energies, force_field.energies), 2)

    cheaper = {
        "one_way": {**shape, "both_ways": False},
        "half_points": {**shape, "points": max(1, args.points // 2)},
        "third_points": {**shape, "points": max(1, args.points // 3)},
        "two_starts": {**shape, "starts": (0.0, 90.0)},
        "repeated": shape,
    }
    for field, kwargs in cheaper.items():
        try:
            other = qm.scan(mol, quad, program, options=options, **kwargs)
        except QmError as refused:
            row.refused = f"{field}: {refused}"
            continue
        setattr(row, field, round(_apart(full.energies, other.energies), 3))
    return row


def do_torsion(args: argparse.Namespace) -> None:
    """X4: the GFN2 relaxed scan against MMFF94's, and what each shape of walk costs."""
    from chemsuite.chem.torsions.bonds import torsions
    from chemsuite.chem.torsions.library import shipped

    program = engine(args.threads)
    print(f"xtb {run.version(program)}, {args.threads} thread(s), solvent={args.solvent or 'gas'}")
    library = shipped()
    against = Reference.read(args)
    rng = random.Random(args.seed)
    rows, started = [], time.monotonic()
    for number, mol in enumerate(ligands(args.ligands, args.limit), 1):
        name = named(mol, number, against)
        found = torsions(mol)
        if not found:
            continue
        for torsion in rng.sample(found, min(args.per, len(found))):
            rows.append(
                measure_torsion(mol, name, torsion, program, options_from(args), library, args)
            )
            print(f"  {len(rows)} bonds, {time.monotonic() - started:.0f} s"
                  f" · {name} {rows[-1].bond} {rows[-1].refused}")  # fmt: skip
    if not rows:
        raise SystemExit("no rotatable bonds were scanned")
    solvent = f"-{args.solvent}" if args.solvent else ""
    write(rows, args.out / f"torsion-{args.points}-{args.level}{solvent}.csv")
    _torsion_summary(rows)


@dataclass
class SolventRow:
    """One bond scanned in the gas phase and in a solvent, as a line of X4's solvent CSV."""

    ligand: str
    atoms: int
    charge: int
    bond: str
    gas_seconds: float | None = None
    wet_seconds: float | None = None
    #: how far the worst point of each scan ended from the angle it was asked for (degrees)
    gas_drift: float | None = None
    wet_drift: float | None = None
    #: each profile's highest point above its lowest (kcal/mol)
    gas_barrier: float | None = None
    wet_barrier: float | None = None
    #: the largest disagreement between the two, each read above its own lowest point
    apart: float | None = None
    #: where each puts the bond's lowest point, in degrees
    gas_best: float | None = None
    wet_best: float | None = None
    refused: str = ""


def measure_solvent(mol, name: str, torsion, program: Program, library, args) -> SolventRow:
    """One bond's GFN2 profile in the gas phase and in *args.solvent*, from the same pose."""
    from chemsuite.chem.torsions import gfn2 as qm

    b, c = torsion.bond
    row = SolventRow(name, mol.GetNumAtoms(), Chem.GetFormalCharge(mol), f"{b}-{c}")
    quad = qm.quad_of(torsion, library)
    found = {}
    for which, solvent in (("gas", run.GAS), ("wet", args.solvent)):
        started = time.monotonic()
        try:
            profile, seen = qm.walked(
                mol, quad, program, bond=torsion.bond, points=args.points,
                tolerance=args.tolerance, options=run.Options(solvent=solvent, level=args.level),
            )  # fmt: skip
        except QmError as refused:
            row.refused = f"{which}: {refused}"
            return row
        setattr(row, f"{which}_seconds", round(time.monotonic() - started, 2))
        setattr(row, f"{which}_drift", round(max(point.drift for point in seen), 2))
        setattr(row, f"{which}_barrier", round(float(profile.energies.max()), 2))
        setattr(row, f"{which}_best", _best_angle(profile))
        found[which] = profile
    row.apart = round(_apart(found["gas"].energies, found["wet"].energies), 2)
    return row


def do_solvent(args: argparse.Namespace) -> None:
    """X4: the GFN2 relaxed scan in an implicit solvent against the gas phase, bond by bond.

    ``--jobs`` bonds are scanned at once. A bond's two scans run one after the other under the
    same load, so what the solvent costs is read from their ratio, not from the seconds.
    """
    from concurrent.futures import ThreadPoolExecutor

    from chemsuite.chem.torsions.bonds import torsions
    from chemsuite.chem.torsions.library import shipped

    args.solvent = args.solvent or "water"
    program = engine(args.threads)
    print(f"xtb {run.version(program)}, {args.threads} thread(s), {args.solvent} against gas")
    library, against, rng = shipped(), Reference.read(args), random.Random(args.seed)
    drawn = []
    for number, mol in enumerate(ligands(args.ligands, args.limit), 1):
        found = torsions(mol)  # the same draw as do_torsion's, so the same bonds
        for torsion in rng.sample(found, min(args.per, len(found))):
            drawn.append((mol, named(mol, number, against), torsion))

    def measured(one) -> SolventRow:
        row = measure_solvent(*one, program, library, args)
        print(f"  {row}", flush=True)
        return row

    with ThreadPoolExecutor(max(1, args.jobs)) as pool:
        rows = list(pool.map(measured, drawn))
    if not rows:
        raise SystemExit("no rotatable bonds were scanned")
    write(rows, args.out / f"solvent-{args.points}-{args.level}-{args.solvent}.csv")
    done = [row for row in rows if not row.refused]
    ratios = [row.wet_seconds / row.gas_seconds for row in done]
    if ratios:
        print(
            f"the solvent costs {statistics.median(ratios):.2f} times gas, {max(ratios):.2f} worst"
        )
    for name in ("gas_seconds", "wet_seconds", "gas_drift", "wet_drift",
                 "gas_barrier", "wet_barrier", "apart"):  # fmt: skip
        values = sorted(getattr(row, name) for row in done)
        if values:
            ninetieth = values[min(len(values) - 1, int(0.9 * len(values)))]
            print(f"{name:<12}{statistics.median(values):>9.2f}{ninetieth:>9.2f}{values[-1]:>9.2f}")
    moved = [r for r in done if abs((r.gas_best - r.wet_best + 180.0) % 360.0 - 180.0) > 30.0]
    print(f"the lowest point moves more than 30 degrees on {len(moved)} of {len(done)} bonds; "
          f"{len(rows) - len(done)} refused")  # fmt: skip


@dataclass
class TautomerRow:
    """One experimental tautomer pair, as X5a gate 1 reads it."""

    name: str
    #: the pair as it was given, canonical
    smiles_a: str
    smiles_b: str
    #: which of the two the measurement says dominates in water: "a" or "b"
    measured: str
    #: which one GFN2 put lower, or "" where it could not say (a near-tie, or a refusal)
    picked: str = ""
    #: kcal/mol, B minus A: positive where A is the lower form
    delta: float | None = None
    #: what the thermal part of the free energy adds to *delta*, with --thermal (gate 5)
    thermal: float | None = None
    #: the same difference from the measured log K, NaN where the pairs file does not carry one
    expected: float = math.nan
    #: whether the pair's own two forms were inside NEAR_TIE_KCAL of each other
    near_tie: bool = False
    #: whether a form that is neither of the pair came out lowest
    third_lowest: bool = False
    #: which one RDKit's canonical tautomer picks, and which one the pKa model puts lower: the
    #: two comparators gate 6 asks for
    rdkit_picks: str = ""
    pka_picks: str = ""
    #: forms enumerated for the pair, and forms GFN2 actually measured
    enumerated: int = 0
    measured_forms: int = 0
    seconds: float | None = None
    refused: str = ""

    @property
    def right(self) -> bool:
        return bool(self.picked) and self.picked == self.measured


def _flat(smiles: str) -> str:
    """*smiles* without stereo: what says two forms are the same tautomer.

    Tautobase marks an enol's double bond E or Z and the enumerators mostly leave it open, so
    matching on the exact SMILES called a third of its pairs "not enumerated" when they were.
    """
    mol = Chem.MolFromSmiles(smiles)
    Chem.RemoveStereochemistry(mol)
    return Chem.CanonSmiles(Chem.MolToSmiles(mol))


def _pair_forms(found, smiles_a: str, smiles_b: str) -> tuple | None:
    """The pair's two forms as measured, or None when they were not both measured.

    The ranking enumerates more forms than the pair holds, so the two are looked up by name
    among the forms measured. Where a form was measured as several stereoisomers the lowest of
    them is the form's energy, which is the first met, the forms being sorted.
    """
    lowest = {}
    for form in found.forms:
        lowest.setdefault(_flat(form.smiles), form)
    one, two = lowest.get(_flat(smiles_a)), lowest.get(_flat(smiles_b))
    return None if one is None or two is None else (one, two)


_THERMAL = re.compile(r"G\(RRHO\) contrib\.\s+(-?\d+\.\d+)\s*Eh")


def _thermal(mol: Chem.Mol, program: Program, options: run.Options) -> float:
    """xtb's own G(RRHO) contribution at *mol*'s minimum (kcal/mol, 298.15 K), for gate 5.

    Here and not in :mod:`chemsuite.chem.qm`: Hessians are out of the layer's scope, and this
    only measures whether leaving them out changes the ranking.
    """
    prepared = molecule.prepared(mol)
    with tempfile.TemporaryDirectory(prefix="chemsuite-hess-") as folder:
        (Path(folder) / prepared.name).write_text(prepared.xyz, encoding="utf-8")
        done = subprocess.run(
            program.command([prepared.name, "--hess", "--chrg", str(prepared.charge),
                             "--uhf", str(prepared.unpaired), *options.arguments()]),
            cwd=folder, env=program.environment(), capture_output=True, text=True, timeout=600,
        )  # fmt: skip
    found = _THERMAL.search(done.stdout)
    if done.returncode or not found:
        raise QmError("xtb gave no thermal contribution")
    return float(found.group(1)) * run.HARTREE_KCAL


def measure_tautomer(pair: dict[str, str], program: Program, args) -> TautomerRow:
    """One pair through the ranking, timed."""
    smiles_a = Chem.CanonSmiles(pair["smiles_a"])
    smiles_b = Chem.CanonSmiles(pair["smiles_b"])
    row = TautomerRow(
        name=pair.get("id") or smiles_a,
        smiles_a=smiles_a,
        smiles_b=smiles_b,
        measured=pair["prefers"].strip().lower(),
    )
    if pair.get("logk"):  # K is B over A, so a positive log K is a B that sits lower
        row.expected = -math.log(10.0) * tautomers.KT_KCAL * float(pair["logk"])
    settings = tautomers.TautomerSettings(
        level=args.level,
        solvent=args.solvent or run.WATER,
        conformers=args.conformers,
        limit=args.forms,
    )
    row.rdkit_picks = _rdkit_picks(smiles_a, smiles_b)
    started = time.monotonic()
    try:
        found = tautomers.of(Chem.AddHs(Chem.MolFromSmiles(smiles_a)), program, settings)
    except QmError as refused:
        row.refused = str(refused)
        return row
    row.seconds = time.monotonic() - started
    row.enumerated, row.measured_forms = found.enumerated, len(found.forms)
    forms = _pair_forms(found, smiles_a, smiles_b)
    if forms is not None:
        row.delta = forms[1].delta - forms[0].delta
        if args.thermal:
            one, two = (_thermal(form.mol, program, settings.options()) for form in forms)
            row.thermal = two - one
        row.near_tie = abs(row.delta) <= tautomers.NEAR_TIE_KCAL
        row.picked = "" if row.near_tie else ("a" if row.delta > 0 else "b")
    if found.best is not None:
        row.third_lowest = _flat(found.best.smiles) not in (_flat(smiles_a), _flat(smiles_b))
    # every refusal is kept, and not only the row's that measured nothing: a form of the pair
    # that xtb reacted away is why the pair has no answer
    row.refused = "; ".join(f"{smiles}: {why}" for smiles, why in found.refused)
    return row


def _rdkit_picks(smiles_a: str, smiles_b: str) -> str:
    """Which of the pair RDKit canonicalizes to, or "" when it picks neither."""
    from rdkit.Chem.MolStandardize import rdMolStandardize

    canonical = _flat(
        Chem.MolToSmiles(
            rdMolStandardize.TautomerEnumerator().Canonicalize(Chem.MolFromSmiles(smiles_a))
        )
    )
    if canonical == _flat(smiles_a):
        return "a"
    return "b" if canonical == _flat(smiles_b) else ""


def _pka_picks(smiles_a: str, smiles_b: str) -> str:
    """Which of the pair chemsuite's own pKa model puts lower.

    At one charge the proton count is the same, so the free energies compare directly and no pH
    comes into it.
    """
    from chemsuite.chem.ionization.unipka.weights import predictor

    model = predictor()
    return "a" if model.free_energy(smiles_a) < model.free_energy(smiles_b) else "b"


def do_tautomer(args: argparse.Namespace) -> None:
    """X5a gates 1, 2 and 6: GFN2+ALPB against measured tautomer preferences in water.

    ``pairs`` is the CSV ``scripts/review/tautobase_pairs.py`` makes from Tautobase's aqueous
    pairs (CC BY-NC 4.0: it lives in git-ignored ``samples/qm/`` and nothing of it is committed
    or shipped). ``--limit`` draws at random, seeded: the table is grouped by chemistry, so its
    first rows are one kind of molecule.
    """
    from concurrent.futures import ThreadPoolExecutor

    program = engine(args.threads)
    solvent = args.solvent or run.WATER
    print(f"xtb {run.version(program)}, {args.threads} thread(s), {solvent}, "
          f"{args.conformers} conformers a form")  # fmt: skip
    pairs = read(args.pairs)
    if args.limit and args.limit < len(pairs):
        pairs = random.Random(args.seed).sample(pairs, args.limit)

    def measured(pair: dict[str, str]) -> TautomerRow:
        row = measure_tautomer(pair, program, args)
        verdict = "right" if row.right else "WRONG" if row.picked else "tie"
        verdict = "none" if row.delta is None else verdict
        shown = "" if row.delta is None else f"{row.delta:.2f}"
        print(f"  {row.name[:40]:<40} {verdict:<6} {shown:>8} {row.expected:>8.2f}", flush=True)
        return row

    with ThreadPoolExecutor(max(1, args.jobs)) as pool:
        rows = list(pool.map(measured, pairs))
    if not rows:
        raise SystemExit("no pairs were measured")
    for row in rows:
        row.pka_picks = _pka_picks(row.smiles_a, row.smiles_b)
    write(rows, args.out / f"tautomer-{args.conformers}-{args.level}-{solvent}{args.tag}.csv")
    _tautomer_summary(rows)


def _share(right: int, of: int) -> str:
    return f"{right}/{of} ({right / of:.0%})" if of else "0/0"


def _tautomer_summary(rows: list[TautomerRow]) -> None:
    """What the review quotes: gate 1's hit rate, gate 2's cost, gate 6's comparators."""
    answered = [row for row in rows if row.picked]
    # a pair with no delta had one of its own two forms missing, which is not a tie and must not
    # be counted as one: a hit rate over the pairs chemsuite happened to measure would flatter it
    paired = [row for row in rows if row.delta is not None]
    missing = [row for row in rows if row.delta is None]
    reacted = [row for row in missing if row.refused]
    print()
    print(f"{len(rows)} pairs: {len(answered)} answered, {len(paired) - len(answered)} too close "
          f"to call, {len(missing) - len(reacted)} with a form not enumerated, "
          f"{len(reacted)} with a form refused")  # fmt: skip
    print(f"gate 1: {_share(sum(row.right for row in answered), len(answered))} right of the "
          f"pairs it would call; a form outside the pair lowest on "
          f"{sum(row.third_lowest for row in rows)}")  # fmt: skip
    errors = [row.delta - row.expected for row in paired if math.isfinite(row.expected)]
    if errors:
        print(f"gate 1: error {statistics.median(map(abs, errors)):.2f} kcal/mol median, "
              f"{statistics.mean(map(abs, errors)):.2f} mean, "
              f"{math.sqrt(statistics.mean(e * e for e in errors)):.2f} RMS")  # fmt: skip
    warmed = [row for row in paired if row.thermal is not None]
    if warmed:
        flips = [row for row in warmed if (row.delta > 0) != (row.delta + row.thermal > 0)]
        right = sum((row.delta + row.thermal > 0) == (row.measured == "a") for row in warmed)
        before = sum((row.delta > 0) == (row.measured == "a") for row in warmed)
        sizes = [abs(row.thermal) for row in warmed]
        print(f"gate 5: the thermal part is {statistics.median(sizes):.2f} kcal/mol median, "
              f"{max(sizes):.2f} worst, and changes the order on {len(flips)} of {len(warmed)}; "
              f"right {_share(before, len(warmed))} without it, "
              f"{_share(right, len(warmed))} with")  # fmt: skip
    # the comparators always answer, so GFN2 is made to as well: same pairs, no ties. Split by
    # how decided the measurement itself is, since a set of eight-log-unit ketones is easy
    print("gate 6, every method made to choose, on the pairs GFN2 measured:")
    for title, low, high in (
        ("all", 0.0, math.inf),
        ("under 1 kcal/mol", 0.0, 1.0),
        ("1 to 3", 1.0, 3.0),
        ("3 to 6", 3.0, 6.0),
        ("6 and over", 6.0, math.inf),
    ):
        some = [row for row in paired if title == "all" or low <= abs(row.expected) < high]
        gfn2 = sum(("a" if row.delta > 0 else "b") == row.measured for row in some)
        rdkit = sum(row.rdkit_picks == row.measured for row in some)
        pka = sum(row.pka_picks == row.measured for row in some)
        print(f"  {title:<18} GFN2 {_share(gfn2, len(some)):<16} "
              f"RDKit {_share(rdkit, len(some)):<16} "
              f"pKa model {_share(pka, len(some))}")  # fmt: skip
    print(f"  RDKit canonicalizes to neither form on {sum(not row.rdkit_picks for row in paired)}, "
          "counted against it")  # fmt: skip
    seconds = sorted(row.seconds for row in rows if row.seconds is not None)
    if seconds:
        ninetieth = seconds[min(len(seconds) - 1, int(0.9 * len(seconds)))]
        print(f"gate 2: {statistics.median(seconds):.1f} s a molecule at the median, "
              f"{ninetieth:.1f} at the ninetieth, {seconds[-1]:.1f} worst")  # fmt: skip
    forms = sorted(row.enumerated for row in rows)
    print(f"forms enumerated: {statistics.median(forms):.0f} at the median, {forms[-1]} most")


def _torsion_summary(rows: list[TorsionRow]) -> None:
    """What the review quotes: the cost of each shape of walk, and GFN2 against MMFF94."""

    def shown(name: str) -> list[float]:
        return [v for v in (getattr(row, name) for row in rows) if v is not None]

    print()
    for name, unit in (("gfn2_seconds", "s a bond"), ("mmff_seconds", "s a bond"),
                       ("gfn2_barrier", "kcal/mol"), ("mmff_barrier", "kcal/mol"),
                       ("apart", "kcal/mol"), ("one_way", "kcal/mol"),
                       ("half_points", "kcal/mol"), ("third_points", "kcal/mol"),
                       ("two_starts", "kcal/mol"), ("repeated", "kcal/mol")):  # fmt: skip
        values = shown(name)
        if not values:
            print(f"{name:<16}{'none measured':>34}")
            continue
        ordered = sorted(values)
        ninetieth = ordered[min(len(ordered) - 1, int(0.9 * len(ordered)))]
        print(f"{name:<16}{statistics.median(values):>9.2f}{ninetieth:>9.2f}"
              f"{max(values):>9.2f}{len(values):>5}   {unit}")  # fmt: skip
    moved = [
        row for row in rows
        if row.gfn2_best is not None and row.mmff_best is not None
        and abs((row.gfn2_best - row.mmff_best + 180.0) % 360.0 - 180.0) > 30.0
    ]  # fmt: skip
    both = [row for row in rows if row.gfn2_best is not None and row.mmff_best is not None]
    print(f"\nGFN2 puts the lowest point more than 30 degrees from MMFF94's on "
          f"{len(moved)} of {len(both)} bonds")  # fmt: skip
    refused = [row for row in rows if row.refused]
    print(f"{len(refused)} of {len(rows)} bonds were refused")
    for row in refused[:10]:
        print(f"  {row.ligand} {row.bond}: {row.refused}")


def do_poses(args: argparse.Namespace) -> None:
    """X1: the strain of real docked poses under each of the three preparations."""
    program = engine(args.threads)
    print(f"xtb {run.version(program)}, {args.threads} thread(s), solvent={args.solvent or 'gas'}")
    poses = docked_poses(args.document, args.limit)
    print(f"{len(poses)} poses from {args.document.name}")
    rows, started = [], time.monotonic()
    for index, (protein, number, pose) in enumerate(poses, 1):
        rows.append(
            measure_pose(protein, number, pose, program, options_from(args), args.force_constant)
        )
        print(f"  {index}/{len(poses)} {pose.ligand} #{pose.rank}"
              f" · {time.monotonic() - started:.0f} s")  # fmt: skip
    write(rows, args.out / f"poses-{args.level}-{args.force_constant:g}.csv")
    _poses_summary(rows)


def _poses_summary(rows: list[PoseRow]) -> None:
    """What the review quotes: each preparation's median strain, spread and cost."""
    print()
    print(f"{'preparation':<14}{'median':>9}{'90th':>9}{'max':>9}{'moved':>9}{'s/pose':>9}{'n':>5}")
    for name in ("as_is", "hydrogens", "restrained"):
        values = [v for v in (getattr(row, name) for row in rows) if v is not None]
        if not values:
            print(f"{name:<14}{'none measured':>41}")
            continue
        shifted = [v for v in (getattr(row, f"{name}_moved") for row in rows) if v is not None]
        cost = [v for v in (getattr(row, f"{name}_seconds") for row in rows) if v is not None]
        ordered = sorted(values)
        ninetieth = ordered[min(len(ordered) - 1, int(0.9 * len(ordered)))]
        print(
            f"{name:<14}{statistics.median(values):>9.2f}{ninetieth:>9.2f}{max(values):>9.2f}"
            f"{statistics.median(shifted or [0]):>9.2f}{statistics.median(cost or [0]):>9.1f}"
            f"{len(values):>5}"
        )
    refused = [row for row in rows if row.refused]
    print(f"{len(refused)} of {len(rows)} poses were refused somewhere")
    for row in refused[:10]:
        print(f"  {row.ligand} #{row.rank}: {row.refused}")


def do_repeat(args: argparse.Namespace) -> None:
    """Gate 4: the same ligands again, so the review can see whether the number moved."""
    program = engine(args.threads)
    against = Reference.read(args)
    for attempt in range(1, args.times + 1):
        rows = [
            measure(mol, number, program, options_from(args), against)
            for number, mol in enumerate(ligands(args.ligands, args.limit), 1)
        ]
        write(rows, args.out / f"repeat-{attempt}.csv")


#: Gate 5's own set, because **LigBoundConf 2.0 has no charged ligand in it** — it is the paper's
#: neutral subset, and all 3,199 records come back at charge 0, so it cannot measure the thing
#: gate 5 is about. These are the ionization states a medicinal chemist would set at pH 7.4,
#: each with the charge and the unpaired count they would write beside it, so the column can be
#: read and disagreed with. Built in code rather than kept as a file: gate 5 has to be measurable
#: on the PC without carrying sample data between machines.
CHARGED: tuple[tuple[str, str, int, int], ...] = (
    ("aspirin, carboxylate", "CC(=O)Oc1ccccc1C(=O)[O-]", -1, 0),
    ("ibuprofen, carboxylate", "CC(C)Cc1ccc(cc1)C(C)C(=O)[O-]", -1, 0),
    ("propranolol, ammonium", "CC(C)[NH2+]CC(O)COc1cccc2ccccc12", 1, 0),
    ("arylpyridine, iminium", "Cc1ccc(cc1)c1ccnc(c1)[NH+]=C", 1, 0),
    (
        "methotrexate, dianion",
        "Nc1nc(N)c2nc(CN(C)c3ccc(cc3)C(=O)NC(CCC(=O)[O-])C(=O)[O-])cnc2n1",
        -2,
        0,
    ),
    ("phosphoserine, zwitterion", "[NH3+]C(COP(=O)([O-])[O-])C(=O)[O-]", -2, 0),
    ("glycine, zwitterion", "[NH3+]CC(=O)[O-]", 0, 0),
    ("sulfonamide anion", "Cc1ccc(cc1)S(=O)(=O)[N-]c1ccccn1", -1, 0),
    ("tetrazolate", "c1ccc(cc1)c1nnn[n-]1", -1, 0),
    ("guanidinium", "NC(=[NH2+])NCCCC(=O)[O-]", 0, 0),
)


def do_charges(args: argparse.Namespace) -> None:
    """Gate 5: what chemsuite derives for each ligand, to be read and disagreed with."""
    program = engine(args.threads)
    against = Reference.read(args)
    rows = [
        describe(mol, number, against)
        for number, mol in enumerate(ligands(args.ligands, args.limit), 1)
    ]
    charged = [row for row in rows if row.charge]
    print(f"{len(charged)} of {len(rows)} ligands in the file carry a charge.")
    rows += _derived(program, options_from(args))
    write(rows, args.out / "charges.csv")


def _derived(program: Program, options: run.Options) -> list[Row]:
    """Gate 5's set run through xtb: the charge chemsuite derives is the charge xtb is given."""
    from rdkit.Chem import AllChem

    found: list[Row] = []
    for number, (label, smiles, charge, unpaired) in enumerate(CHARGED, 1):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMolecule(mol, randomSeed=7)
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
        row = measure(mol, number, program, options)
        row.name = f"{label} (a chemist would set {charge:+d}, {unpaired} unpaired)"
        agreed = row.charge == charge and row.unpaired == unpaired
        mark = "agrees" if agreed else f"DISAGREES: derived {row.charge:+d}/{row.unpaired}"
        print(f"  {label:30s} {mark}{'' if not row.refused else ' — ' + row.refused[:60]}")
        if not agreed and not row.refused:
            row.refused = f"chemsuite derived {row.charge:+d} and {row.unpaired} unpaired"
        found.append(row)
    return found


def do_method(args: argparse.Namespace) -> None:
    """Gate 6: GFN-FF against GFN2 on the same ligands."""
    program = engine(args.threads)
    against = Reference.read(args)
    for method in (run.GFN2, run.GFNFF):
        rows = [
            measure(mol, number, program, options_from(args, method), against)
            for number, mol in enumerate(ligands(args.ligands, args.limit), 1)
        ]
        write(rows, args.out / f"method-{method}.csv")


def awkward() -> list[tuple[str, Chem.Mol | None]]:
    """Gate 3's cases, each a molecule chemsuite has to turn down rather than answer for.

    Built here rather than read from a file so the list is the same on both machines and needs
    no sample data. The last one is a geometry rather than a molecule: two carbons on top of one
    another, which is the cheapest way to make a real SCF fail.
    """
    from rdkit.Chem import AllChem

    def built(smiles: str, *, hydrogens: bool = True, embed: bool = True) -> Chem.Mol | None:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is None:
            return None
        Chem.SanitizeMol(mol, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES, catchErrors=True)
        if hydrogens:
            mol = Chem.AddHs(mol)
        if embed:
            AllChem.EmbedMolecule(mol, randomSeed=7)
        return mol

    collapsed = built("CCO")
    if collapsed is not None and collapsed.GetNumConformers():
        conformer = collapsed.GetConformer()
        conformer.SetAtomPosition(1, conformer.GetAtomPosition(0))  # the two carbons, one place
    return [
        ("no 3D conformer", built("CCO", embed=False)),
        ("implicit hydrogens", built("CCO", hydrogens=False)),
        ("an element past radon", built("[U]C")),
        ("an open-shell molecule", built("C[CH2]")),
        ("two atoms in one place", collapsed),
    ]


def do_refuse(args: argparse.Namespace) -> None:
    """Gate 3: every awkward case, against the real binary, with what chemsuite said."""
    program = engine(args.threads)
    rows: list[Row] = []
    for number, (what, mol) in enumerate(awkward(), 1):
        if mol is None:
            print(f"{what}: RDKit would not build it; left out")
            continue
        row = measure(mol, number, program, options_from(args))
        row.name = what
        if not row.refused:
            row.refused = f"NOTHING — it answered {row.strain:.2f} kcal/mol"
        print(f"  {what:24s} {row.refused}")
        rows.append(row)
    answered = [row for row in rows if row.strain is not None]
    write(rows, args.out / "refuse.csv")
    print(f"{len(rows) - len(answered)} of {len(rows)} refused; {len(answered)} answered anyway.")
    missing = engine_absent()
    print(f"  {'no xtb set up':24s} {missing}")


def engine_absent() -> str:
    """What chemsuite says when the path it was given holds no xtb: gate 3's last case."""
    try:
        configured("/nowhere/at/all/xtb")
    except NotInstalled as absent:
        return f"{type(absent).__name__}: {absent}"
    return "NOTHING — it found an xtb at a path that holds none"


def do_report(args: argparse.Namespace) -> None:
    """The tables the review quotes, from whatever has been written."""
    summary: dict[str, object] = {}
    for path in sorted(args.out.glob("*.csv")):
        rows = read(path)
        done = [r for r in rows if r["strain"]]
        summary[path.name] = _summarize(rows, done)
    gate_one = _against_reference(args.out)
    if gate_one:
        summary["gate 1: against the published reference"] = gate_one
    gate_four = _repeatability(args.out)
    if gate_four:
        summary["gate 4: the same input twice"] = gate_four
    gate_six = _methods(args.out)
    if gate_six:
        summary["gate 6: GFN-FF against GFN2"] = gate_six
    text = json.dumps(summary, indent=2, sort_keys=True)
    (args.out / "summary.json").write_text(text + "\n", encoding="utf-8")
    print(text)


def _summarize(rows: list[dict[str, str]], done: list[dict[str, str]]) -> dict[str, object]:
    strains = [float(r["strain"]) for r in done]
    seconds = [float(r["seconds"]) for r in done if r["seconds"]]
    refused: dict[str, int] = {}
    for row in rows:
        if row["refused"]:
            refused[row["refused"][:60]] = refused.get(row["refused"][:60], 0) + 1
    found: dict[str, object] = {"ligands": len(rows), "measured": len(done), "refused": refused}
    if strains:
        found["strain kcal/mol"] = {
            "median": round(statistics.median(strains), 2),
            "mean": round(statistics.fmean(strains), 2),
            "p90": round(sorted(strains)[int(0.9 * (len(strains) - 1))], 2),
            "max": round(max(strains), 2),
        }
    if seconds:
        found["seconds a ligand"] = {
            "median": round(statistics.median(seconds), 2),
            "mean": round(statistics.fmean(seconds), 2),
            "max": round(max(seconds), 2),
        }
        found["seconds by size"] = _by_size(done)
    return found


#: gate 2 asks where the cost stops being affordable, so the seconds are cut by atom count
SIZES = ((0, 30), (30, 45), (45, 60), (60, 75), (75, 10_000))


def _by_size(done: list[dict[str, str]]) -> dict[str, object]:
    """Gate 2: what a ligand cost, in bands of atom count."""
    found: dict[str, object] = {}
    for low, high in SIZES:
        band = [float(r["seconds"]) for r in done if low <= int(r["atoms"]) < high and r["seconds"]]
        if band:
            name = f"{low}-{high} atoms" if high < 10_000 else f"{low}+ atoms"
            found[name] = {
                "ligands": len(band),
                "median": round(statistics.median(band), 2),
                "max": round(max(band), 2),
            }
    return found


def _against_reference(out: Path) -> dict[str, object] | None:
    """Gate 1: chemsuite's minimum against the published GFN2 one, for each run that paired."""
    found = {path.name: _one_reference(path) for path in sorted(out.glob("strain-*.csv"))}
    paired = {name: held for name, held in found.items() if held}
    return paired or None


def _one_reference(path: Path) -> dict[str, object] | None:
    rows = [r for r in read(path) if r["gap"]]
    if not rows:
        return None
    gaps = [float(r["gap"]) for r in rows]
    apart = [float(r["apart"]) for r in rows if r["apart"]]
    lower = [gap for gap in gaps if gap >= 0]
    found: dict[str, object] = {
        "compared": len(rows),
        "gap kcal/mol (theirs - ours)": {
            "median": round(statistics.median(gaps), 3),
            "mean": round(statistics.fmean(gaps), 3),
            "worst above ours": round(max(gaps), 3),
            "worst below ours": round(min(gaps), 3),
            "ours at or below theirs": f"{len(lower)} of {len(gaps)}",
        },
    }
    if apart:
        found["geometries apart, A"] = {
            "median": round(statistics.median(apart), 3),
            "p90": round(sorted(apart)[int(0.9 * (len(apart) - 1))], 3),
            "worst": round(max(apart), 3),
        }
    return found


def _methods(out: Path) -> dict[str, object] | None:
    """Gate 6: GFN-FF against GFN2 on the same ligands — how close, and how much cheaper."""
    slow, quick = out / f"method-{run.GFN2}.csv", out / f"method-{run.GFNFF}.csv"
    if not (slow.is_file() and quick.is_file()):
        return None
    theirs = {r["name"]: r for r in read(slow) if r["strain"]}
    ours = {r["name"]: r for r in read(quick) if r["strain"]}
    shared = sorted(set(theirs) & set(ours))
    if len(shared) < 3:
        return {"note": "the two methods measured too few ligands in common"}
    gfn2 = [float(theirs[name]["strain"]) for name in shared]
    gfnff = [float(ours[name]["strain"]) for name in shared]
    differences = [abs(a - b) for a, b in zip(gfn2, gfnff, strict=True)]
    seconds = (
        statistics.fmean(float(theirs[name]["seconds"]) for name in shared),
        statistics.fmean(float(ours[name]["seconds"]) for name in shared),
    )
    return {
        "compared": len(shared),
        "both measured": f"{len(theirs)} GFN2, {len(ours)} GFN-FF, of {len(read(slow))} ligands",
        "strain difference kcal/mol": {
            "median absolute": round(statistics.median(differences), 2),
            "mean absolute": round(statistics.fmean(differences), 2),
            "worst": round(max(differences), 2),
        },
        "correlation": {
            "pearson": round(_pearson(gfn2, gfnff), 3),
            "spearman": round(_pearson(_ranked(gfn2), _ranked(gfnff)), 3),
        },
        "mean seconds a ligand": {
            "gfn2": round(seconds[0], 2),
            "gfnff": round(seconds[1], 3),
            "times cheaper": round(seconds[0] / seconds[1], 1) if seconds[1] else None,
        },
    }


def _ranked(values: list[float]) -> list[float]:
    """The values' ranks, ties sharing the average rank, for a Spearman correlation."""
    order = sorted(range(len(values)), key=lambda index: values[index])
    ranks = [0.0] * len(values)
    place = 0
    while place < len(order):
        last = place
        while last + 1 < len(order) and values[order[last + 1]] == values[order[place]]:
            last += 1
        shared = (place + last) / 2 + 1
        for index in order[place : last + 1]:
            ranks[index] = shared
        place = last + 1
    return ranks


def _pearson(first: list[float], second: list[float]) -> float:
    """Pearson's r, written out rather than imported: scipy is not a dependency and will not be."""
    mean_first, mean_second = statistics.fmean(first), statistics.fmean(second)
    one = [value - mean_first for value in first]
    two = [value - mean_second for value in second]
    top = sum(a * b for a, b in zip(one, two, strict=True))
    bottom = (sum(a * a for a in one) * sum(b * b for b in two)) ** 0.5
    return top / bottom if bottom else 0.0


def _repeatability(out: Path) -> dict[str, object] | None:
    """Gate 4: how far apart two runs of the same input came out."""
    first, second = out / "repeat-1.csv", out / "repeat-2.csv"
    if not (first.is_file() and second.is_file()):
        return None
    before = {r["name"]: r["strain"] for r in read(first) if r["strain"]}
    after = {r["name"]: r["strain"] for r in read(second) if r["strain"]}
    shared = sorted(set(before) & set(after))
    if not shared:
        return {"note": "the two runs measured no ligand in common"}
    gaps = [abs(float(before[name]) - float(after[name])) for name in shared]
    return {
        "compared": len(shared),
        "largest difference kcal/mol": round(max(gaps), 6),
        "identical": sum(1 for gap in gaps if gap == 0.0),
    }


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    subs = parser.add_subparsers(dest="command", required=True)
    for name, handler, takes in (
        ("strain", do_strain, "ligands"),
        ("refuse", do_refuse, ""),
        ("repeat", do_repeat, "ligands"),
        ("charges", do_charges, "ligands"),
        ("method", do_method, "ligands"),
        ("report", do_report, ""),
        ("poses", do_poses, "document"),
        ("torsion", do_torsion, "ligands"),
        ("solvent", do_solvent, "ligands"),
        ("tautomer", do_tautomer, "pairs"),
    ):
        needs_ligands = takes == "ligands"
        sub = subs.add_parser(name, help=handler.__doc__.splitlines()[0])
        if takes:
            sub.add_argument(takes, type=Path)
        sub.add_argument("out", type=Path)
        sub.add_argument("--limit", type=int, default=0, help="only the first N ligands")
        sub.add_argument("--solvent", default=run.GAS, help="an ALPB solvent, or empty for gas")
        sub.add_argument("--threads", type=int, default=1)
        sub.add_argument(
            "--level", default=run.NORMAL, choices=run.LEVELS, help="how hard to converge"
        )
        sub.add_argument("--times", type=int, default=2, help="repeat: how many runs")
        sub.add_argument(
            "--prepare",
            default=strain.AS_IS,
            choices=strain.PREPARATIONS,
            help="what is done to the pose before its energy is taken",
        )
        sub.add_argument("--jobs", type=int, default=1, help="solvent, tautomer: how many at once")
        sub.add_argument("--thermal", action="store_true", help="tautomer: gate 5")
        sub.add_argument("--tag", default="", help="tautomer: ends the written file's name")
        sub.add_argument(
            "--conformers",
            type=int,
            default=tautomers.CONFORMERS,
            help="tautomer: conformers embedded per form",
        )
        sub.add_argument(
            "--forms",
            type=int,
            default=tautomers.LIMIT,
            help="tautomer: most forms measured for one molecule",
        )
        sub.add_argument("--per", type=int, default=1, help="torsion: bonds a ligand")
        sub.add_argument("--seed", type=int, default=20261224, help="torsion: which bonds")
        sub.add_argument(
            "--points", type=int, default=36, help="torsion: angles scanned around the circle"
        )
        sub.add_argument(
            "--tolerance",
            type=float,
            default=5.0,
            help="torsion: how far a point may end from the angle it was asked for (degrees)",
        )
        sub.add_argument(
            "--force-constant",
            type=float,
            default=strain.FORCE_CONSTANT,
            help="how hard a restrained preparation holds the heavy atoms (Eh/Bohr²)",
        )
        if needs_ligands:
            sub.add_argument(
                "--reference",
                type=Path,
                help="an SDF of published minima of the same ligands (gate 1)",
            )
            sub.add_argument(
                "--names", type=Path, help="the set's SMILES.csv, to name rows by ligand id"
            )
        sub.set_defaults(handler=handler)
    args = parser.parse_args(argv)
    args.handler(args)


if __name__ == "__main__":
    main()
