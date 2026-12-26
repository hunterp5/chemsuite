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

"""X2's and X3's measurements: the table's own strain and ranking columns, on real ligands.

    python scripts/review/qm_table_bench.py column LIGANDS OUT [--limit 20]
    python scripts/review/qm_table_bench.py rank   LIGANDS OUT [--limit 30] [--jobs 6]

*LIGANDS* and *OUT* are ``qm_bench.py``'s: LigBoundConf 2.0's raw SDF and git-ignored
``samples/qm``. Both go through the code the dialogs run (:mod:`chemsuite.chem.qm.batch`,
:mod:`chemsuite.chem.qm.ensemble`), on ligands drawn at random with a fixed seed.

- ``column`` — ``docs/qm/x2-review.md``: the seconds a row, whether a column that lost its hydrogens
  gives the strains of the same ligands with them on, and whether the viewer agrees.
- ``rank`` — ``docs/qm/x3-review.md``: every conformer of a default ensemble is relaxed once, with
  no window, and the window is applied to the result. So the same run says what the window keeps
  and whether it throws the global minimum away.
"""

from __future__ import annotations

import argparse
import math
import random
import statistics
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcNumRotatableBonds

sys.path.insert(0, str(Path(__file__).resolve().parent))

import qm_bench as bench

from chemsuite.chem.conformers import defaults, energies, etkdg
from chemsuite.chem.qm import batch, ensemble, run, strain
from chemsuite.core.mols import mol_to_blob

SEED = 20261224
#: a conformer property that outlives the ranking's own relabeling: the force field's ΔE
FORCE_FIELD_DELTA = "bench delta"


def drawn(args: argparse.Namespace) -> list[tuple[str, Chem.Mol]]:
    """*args.limit* ligands at random, named by PDB id where the set gives one."""
    found = bench.ligands(args.ligands)
    against = bench.Reference({}, bench.labels(args.ligands.parent / "SMILES.csv"))
    picked = random.Random(SEED).sample(range(len(found)), min(args.limit, len(found)))
    return [(bench.named(found[at], at + 1, against), found[at]) for at in picked]


# -- X2 --------------------------------------------------------------------------------------------
@dataclass
class ColumnRow:
    name: str
    atoms: int
    #: strain with the set's hydrogens, with chemsuite's, and by the viewer's own route
    kept: float
    placed: float
    viewer: float
    #: where each relaxation ended, placed minus kept (kcal/mol): not zero is another minimum
    minimum: float
    settled_kept: float
    settled_placed: float


def do_column(args: argparse.Namespace) -> None:
    """X2: a column of crystal poses, with and without their hydrogens."""
    from chemsuite.apps.viewer.commands.qm import strain as viewer

    program = bench.engine()
    ligands = drawn(args)
    settings = batch.StrainSettings()
    kept = [mol_to_blob(mol) for _name, mol in ligands]
    bare = [mol_to_blob(Chem.RemoveHs(mol)) for _name, mol in ligands]
    started = time.monotonic()
    one = batch.strain_cells(kept, program, settings, workers=1)
    alone = time.monotonic() - started
    started = time.monotonic()
    two = batch.strain_cells(bare, program, settings)
    wide = time.monotonic() - started

    def seen(item: tuple[str, Chem.Mol]) -> float:
        name, mol = item
        return viewer.strain_of(name, Chem.MolToMolBlock(mol), program, settings).kcal

    with ThreadPoolExecutor(args.jobs) as pool:
        shown = list(pool.map(seen, ligands))
    rows = [
        ColumnRow(
            name, mol.GetNumAtoms(), one.kcal[at], two.kcal[at], shown[at],
            (two.relaxed[at] - one.relaxed[at]) * run.HARTREE_KCAL,
            one.settled[at], two.settled[at],
        )
        for at, (name, mol) in enumerate(ligands)
    ]  # fmt: skip
    bench.write(rows, args.out / "column.csv")
    for row in rows:
        print(f"  {row.name[:22]:<22}{row.atoms:>4}{row.kept:>8.2f}{row.placed:>8.2f}"
              f"{row.viewer:>8.2f}{row.minimum:>9.3f}")  # fmt: skip
    print(f"{len(rows)} rows: {alone / len(rows):.2f} s a row one at a time, "
          f"{wide / len(rows):.2f} s a row as the column runs ({wide:.0f} s in all)")  # fmt: skip
    print(f"hydrogens placed on {two.hydrogens_added}; refused {one.refused} {two.refused}")
    apart = sorted(abs(row.placed - row.kept) for row in rows)
    print(f"placed against kept: median {statistics.median(apart):.3f} kcal/mol, worst "
          f"{apart[-1]:.3f}, over 0.5 on {sum(value > 0.5 for value in apart)}")  # fmt: skip
    print(f"viewer against table: worst {max(abs(r.viewer - r.kept) for r in rows):.4f} kcal/mol")


# -- X3 --------------------------------------------------------------------------------------------
@dataclass
class RankRow:
    name: str
    atoms: int
    rotors: int
    conformers: int
    #: conformers within the window the dialog opens with
    inside: int
    refused: int
    seconds: float
    #: whether GFN2 puts another conformer first, among those inside the window
    reordered: bool
    #: how far above GFN2's own best the force field's first choice sits (kcal/mol, GFN2)
    first_costs: float
    #: ... counting only a different minimum: the same geometry found twice is not a reordering
    same_minimum: bool
    #: the force field's ΔE of the conformer GFN2 puts first, out of every conformer
    winner_delta: float
    #: what the window costs: the best inside it, above the best of all (kcal/mol)
    window_costs: float
    spearman: float
    #: the crystal pose: its local strain, its global one, and the global one worked out directly
    local: float = math.nan
    global_: float = math.nan
    direct: float = math.nan
    #: its own minimum minus the ensemble's (kcal/mol): negative is one the ensemble never found
    gap: float = math.nan


def measure_rank(item: tuple[str, Chem.Mol], program, settings) -> RankRow | str:
    name, pose = item
    made = etkdg.generate(Chem.MolFromSmiles(bench.key(pose)), defaults.default_settings())
    if made.mol is None:
        return f"{name}: no conformers ({made.error})"
    stored = energies.rows(made.mol)
    if not stored:
        return f"{name}: the ensemble carries no energies"
    for conformer, row in zip(made.mol.GetConformers(), stored, strict=True):
        conformer.SetDoubleProp(FORCE_FIELD_DELTA, row.delta)
    started = time.monotonic()
    ranked = ensemble.rank(made.mol, program, settings, math.inf)
    seconds = time.monotonic() - started
    if ranked.mol is None:
        return f"{name}: nothing ranked ({ranked.refused[0][1]})"
    # GFN2's order, each with the ΔE the force field had given it
    field = [c.GetDoubleProp(FORCE_FIELD_DELTA) for c in ranked.mol.GetConformers()]
    gfn2 = [(energy - ranked.minimum) * run.HARTREE_KCAL for energy in ranked.hartree]
    inside = [at for at, delta in enumerate(field) if delta <= ensemble.WINDOW_KCAL]
    first = min(range(len(field)), key=lambda at: field[at])
    best = inside[0] if inside else 0
    row = RankRow(
        name, made.mol.GetNumAtoms(), CalcNumRotatableBonds(made.mol),
        made.count, len(inside), len(ranked.refused), seconds,
        reordered=first != best,
        first_costs=gfn2[first] - gfn2[best],
        same_minimum=abs(gfn2[first] - gfn2[best]) < 0.05,
        winner_delta=field[0],
        window_costs=gfn2[best],
        spearman=bench._pearson(bench._ranked(field), bench._ranked(gfn2))
        if len(field) > 2 else math.nan,
    )  # fmt: skip
    try:
        found = strain.local(pose, program, settings.options(), prepare=settings.prepare,
                             force_constant=settings.force_constant)[0]  # fmt: skip
    except bench.QmError as refused:
        print(f"  {name}: the crystal pose was refused: {refused}")
        return row
    row.local = found.kcal
    row.global_ = ensemble.global_strain(found.kcal, found.relaxed, ranked.minimum)
    row.direct = (found.pose - ranked.minimum) * run.HARTREE_KCAL
    row.gap = (found.relaxed - ranked.minimum) * run.HARTREE_KCAL
    return row


def do_rank(args: argparse.Namespace) -> None:
    """X3: how often GFN2 disagrees with MMFF94 about which conformer is lowest."""
    program, settings = bench.engine(), batch.StrainSettings()
    print(defaults.default_settings())

    def one(item: tuple[str, Chem.Mol]) -> RankRow | str:
        found = measure_rank(item, program, settings)
        print(f"  {found}", flush=True)
        return found

    # the floppiest first, so the run does not end on one of them alone
    ligands = sorted(drawn(args), key=lambda item: -CalcNumRotatableBonds(item[1]))
    with ThreadPoolExecutor(args.jobs) as pool:
        every = list(pool.map(one, ligands))
    rows = [row for row in every if isinstance(row, RankRow)]
    bench.write(rows, args.out / "rank.csv")
    print(f"{len(rows)} of {len(every)} ligands ranked, {sum(r.conformers for r in rows)} "
          f"conformers, {sum(r.refused for r in rows)} refused")  # fmt: skip
    moved = [row for row in rows if row.reordered]
    real = [row for row in moved if not row.same_minimum]
    print(f"another conformer first: {len(moved)}, of them a different minimum: {len(real)}")
    for title, values in (
        ("MMFF94's first choice sits above GFN2's (kcal/mol)", [r.first_costs for r in rows]),
        ("seconds a conformer", [r.seconds / r.conformers for r in rows]),
        ("seconds a ligand", [r.seconds for r in rows]),
        ("conformers made", [r.conformers for r in rows]),
        ("conformers inside the window", [r.inside for r in rows]),
        ("what the window costs (kcal/mol)", [r.window_costs for r in rows]),
        ("Spearman, MMFF94 against GFN2", [r.spearman for r in rows]),
        ("local strain of the crystal pose", [r.local for r in rows]),
        ("global strain of the crystal pose", [r.global_ for r in rows]),
        ("the pose's minimum above the ensemble's", [r.gap for r in rows]),
    ):
        some = sorted(value for value in values if math.isfinite(value))
        if some:
            ninetieth = some[min(len(some) - 1, int(0.9 * len(some)))]
            print(f"{title:<52}{some[0]:>8.2f}{statistics.median(some):>8.2f}"
                  f"{ninetieth:>8.2f}{some[-1]:>8.2f}")  # fmt: skip
    lost = sum(row.window_costs > 0.05 for row in rows)
    print(f"the window throws the global minimum away on {lost}")
    print(f"the pose's own minimum is below the ensemble's on {sum(r.gap < -0.05 for r in rows)}")
    apart = [abs(r.global_ - r.direct) for r in rows if math.isfinite(r.direct) and r.direct > 0]
    print(f"local plus the gap against the direct difference: worst {max(apart):.6f} kcal/mol")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    subs = parser.add_subparsers(required=True)
    for name, handler, limit in (("column", do_column, 20), ("rank", do_rank, 30)):
        sub = subs.add_parser(name, help=handler.__doc__.splitlines()[0])
        sub.add_argument("ligands", type=Path)
        sub.add_argument("out", type=Path)
        sub.add_argument("--limit", type=int, default=limit)
        sub.add_argument("--jobs", type=int, default=6)
        sub.set_defaults(run=handler)
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
