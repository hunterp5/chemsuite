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
"""An ensemble ranked by GFN2, and the global minimum it gives.

What is worth testing here is the decisions, not xtb: which conformers the window selects, that
the order really comes back by GFN2 energy with the method label rewritten, that a conformer xtb
will not do is counted while the rest rank, and that global strain is local plus the gap between
the two minima rather than a second subtraction coded twice.
"""

from __future__ import annotations

import math

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.chem.conformers import energies
from chemsuite.chem.qm import batch, ensemble, run
from chemsuite.core.jobs import Canceled, CancelToken
from chemsuite.core.mols import mol_to_blob

from .conftest import BANNER, fake_xtb


def ensemble_of(smiles: str = "CCCCO", count: int = 4, deltas=None) -> Chem.Mol:
    """A generated ensemble: *count* conformers carrying force-field energies."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=count, randomSeed=11)
    assert len(ids) == count
    given = deltas if deltas is not None else [0.0] * count
    energies.annotate(mol, [-10.0 + delta for delta in given], "MMFF94")
    return mol


@pytest.fixture
def by_order(tmp_path):
    """A stand-in xtb whose energy falls with each call, so the last conformer relaxed is the
    lowest: the order it returns must therefore be the reverse of the order it was asked in."""
    return fake_xtb(
        tmp_path,
        f"""
        marker = Path(os.environ["CHEMSUITE_CALLS"])
        seen = len(marker.read_text().split()) if marker.exists() else 0
        marker.write_text((marker.read_text() + " x") if marker.exists() else "x")
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-42.0 - seen))
        """,
    )


@pytest.fixture
def flat(tmp_path):
    """A stand-in that answers the same energy to every conformer."""
    return fake_xtb(
        tmp_path,
        f"""
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-42.0))
        """,
    )


# -- the window ----------------------------------------------------------------------------
def test_the_window_keeps_the_conformers_within_it(monkeypatch) -> None:
    monkeypatch.setattr(ensemble, "relaxed_energies", lambda _mol: [-3.0, 6.5, -5.0, 35.0])
    chosen, windowless = ensemble.within_window(ensemble_of(count=4), 10.0)
    assert chosen == [0, 2], "within ten of the lowest, whichever conformer that is"
    assert not windowless


def test_a_clashed_conformer_is_not_dropped_for_its_clash() -> None:
    """CONFORGE writes its conformers unrelaxed, so their ΔE is mostly atoms sitting too close:
    here two hydrogens nearly touch, which any relaxation lets go of at once."""
    mol = ensemble_of(count=2)
    clashed = mol.GetConformer(1)
    ends = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() == 1][:2]
    one, two = (clashed.GetAtomPosition(at) for at in ends)
    clashed.SetAtomPosition(ends[0], two + (one - two) * 0.4)
    before = clashed.GetPositions()
    field = AllChem.MMFFGetMoleculeProperties(mol)
    as_made = [AllChem.MMFFGetMoleculeForceField(mol, field, confId=at).CalcEnergy()
               for at in (0, 1)]  # fmt: skip
    energies.annotate(mol, as_made, "MMFF94")
    assert energies.delta_of(mol, 1) > 10.0, "outside the window as it stands"
    assert ensemble.within_window(mol, 10.0)[0] == [0, 1]
    assert clashed.GetPositions() == pytest.approx(before), "only a copy is relaxed"


def test_an_ensemble_gfn2_ranked_is_windowed_on_its_own_energies(monkeypatch) -> None:
    monkeypatch.setattr(ensemble, "relaxed_energies", lambda _mol: [0.0, 0.0, 0.0])
    mol = ensemble_of(count=3)
    energies.annotate(mol, [0.0, 4.0, 40.0], ensemble.GFN2_LABEL)
    assert ensemble.within_window(mol, 10.0)[0] == [0, 1]


def test_a_molecule_no_force_field_can_do_keeps_the_energies_it_came_with(monkeypatch) -> None:
    monkeypatch.setattr(ensemble, "relaxed_energies", lambda _mol: [])
    mol = ensemble_of(count=3, deltas=[0.0, 4.0, 40.0])
    assert ensemble.within_window(mol, 10.0)[0] == [0, 1]


def test_dropping_the_conformer_that_came_first_is_a_reordering(flat, monkeypatch) -> None:
    monkeypatch.setattr(ensemble, "relaxed_energies", lambda _mol: [40.0, 0.0])
    found = ensemble.rank(ensemble_of(count=2), flat)
    assert found.ranked == 1 and found.reordered


def test_an_ensemble_with_no_energies_considers_every_conformer() -> None:
    """An imported SD file of conformers has no ΔE to window on, and ranking only the first few
    would be a lie about what was compared."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCO"))
    assert len(AllChem.EmbedMultipleConfs(mol, numConfs=3, randomSeed=5)) == 3
    chosen, windowless = ensemble.within_window(mol, 1.0)
    assert chosen == [0, 1, 2]
    assert windowless


# -- ranking -------------------------------------------------------------------------------
def test_it_orders_by_gfn2_energy_and_says_the_order_changed(
    by_order, monkeypatch, tmp_path
) -> None:
    monkeypatch.setenv("CHEMSUITE_CALLS", str(tmp_path / "calls.txt"))
    mol = ensemble_of(count=3, deltas=[0.0, 1.0, 2.0])
    found = ensemble.rank(mol, by_order)
    assert found.ranked == 3 and found.considered == 3 and not found.skipped
    assert found.hartree == sorted(found.hartree), "lowest energy first"
    assert found.minimum == min(found.hartree)
    assert found.reordered, "the last conformer relaxed was the lowest, so the first changed"
    assert found.mol is not None and found.mol.GetNumConformers() == 3


def test_the_ranked_conformers_carry_gfn2_energies_and_the_method_label(flat) -> None:
    mol = ensemble_of(count=2)
    found = ensemble.rank(mol, flat)
    assert energies.force_field(found.mol) == ensemble.GFN2_LABEL
    rows = energies.rows(found.mol)
    assert len(rows) == 2
    assert rows[0].delta == pytest.approx(0.0)
    assert rows[0].energy == pytest.approx(-42.0 * run.HARTREE_KCAL)
    assert sum(row.population for row in rows) == pytest.approx(1.0)


def test_conformers_outside_the_window_are_left_out_and_counted(flat, monkeypatch) -> None:
    """Carrying them would put MMFF94 ΔE and GFN2 ΔE in one list with no way to tell which is
    which, so the ranked ensemble holds what was ranked and the message says the rest."""
    monkeypatch.setattr(ensemble, "relaxed_energies", lambda _mol: [0.0, 1.0, 50.0, 60.0])
    mol = ensemble_of(count=4)
    found = ensemble.rank(mol, flat, window=10.0)
    assert found.considered == 2 and found.skipped == 2
    assert found.mol.GetNumConformers() == 2
    assert energies.force_field(found.mol) == ensemble.GFN2_LABEL


def test_relaxed_is_the_default_and_as_generated_keeps_the_coordinates(tmp_path) -> None:
    moved = fake_xtb(
        tmp_path,
        f"""
        lines = Path("input.xyz").read_text().splitlines()
        count = int(lines[0])
        out = [lines[0], ""]
        for line in lines[2:2 + count]:
            parts = line.split()
            out.append(f"{{parts[0]}} {{float(parts[1]) + 1.0:.10f}} {{parts[2]}} {{parts[3]}}")
        Path("xtbopt.xyz").write_text("\\n".join(out) + "\\n")
        print({BANNER!r}.format(energy=-42.0))
        """,
    )
    mol = ensemble_of(count=1)
    before = mol.GetConformer(0).GetPositions()
    relaxed = ensemble.rank(Chem.Mol(mol), moved).mol.GetConformer().GetPositions()
    kept = ensemble.rank(Chem.Mol(mol), moved, relaxed_geometries=False)
    assert relaxed[0][0] == pytest.approx(before[0][0] + 1.0), "the GFN2 minimum itself"
    assert kept.mol.GetConformer().GetPositions() == pytest.approx(before), "only re-ordered"


def test_a_conformer_xtb_will_not_do_is_counted_while_the_rest_rank(tmp_path, monkeypatch) -> None:
    mol = ensemble_of(count=2)
    stops = fake_xtb(
        tmp_path,
        f"""
        marker = Path(os.environ["CHEMSUITE_CALLS"])
        first = not marker.exists()
        marker.write_text("x")
        if first:
            sys.exit(1)
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-42.0))
        """,
    )
    monkeypatch.setenv("CHEMSUITE_CALLS", str(tmp_path / "calls.txt"))
    found = ensemble.rank(mol, stops)
    assert found.ranked == 1
    assert len(found.refused) == 1
    assert found.mol is not None and found.mol.GetNumConformers() == 1


def test_nothing_rankable_gives_no_molecule(tmp_path) -> None:
    stops = fake_xtb(tmp_path, "sys.exit(1)")
    found = ensemble.rank(ensemble_of(count=2), stops)
    assert found.mol is None and math.isnan(found.minimum) and found.ranked == 0


# -- global strain -------------------------------------------------------------------------
def test_global_strain_is_local_plus_the_gap_between_the_two_minima() -> None:
    """The identity the column rests on, rather than a second subtraction coded twice."""
    local, own, best = 5.0, -41.9, -42.0
    gap = (own - best) * run.HARTREE_KCAL
    assert ensemble.global_strain(local, own, best) == pytest.approx(local + gap)
    assert ensemble.global_strain(local, own, best) > local, "a worse conformer costs more"


def test_global_strain_of_the_best_conformer_is_its_local_strain() -> None:
    assert ensemble.global_strain(5.0, -42.0, -42.0) == pytest.approx(5.0)


def test_a_pose_that_relaxes_below_the_ensemble_has_no_gap_to_add() -> None:
    """The ensemble can miss the best minimum, and the pose can be the one that finds it. Its own
    minimum is then the lowest known, so global strain is local strain and never less."""
    assert ensemble.global_strain(5.0, -42.01, -42.0) == pytest.approx(5.0)


def test_global_strain_is_never_negative_and_passes_nan_through() -> None:
    assert ensemble.global_strain(0.0, -42.000001, -42.0) == 0.0
    assert math.isnan(ensemble.global_strain(math.nan, -42.0, -42.0))
    assert math.isnan(ensemble.global_strain(1.0, math.nan, -42.0))
    assert math.isnan(ensemble.global_strain(1.0, -42.0, math.nan))


def test_the_relaxed_energy_a_strain_leaves_behind_is_what_global_adds_to(flat) -> None:
    """``batch`` carries the pose's own minimum so global strain needs no second relaxation."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert AllChem.EmbedMolecule(mol, randomSeed=3) == 0
    found = batch.strain_cells([mol_to_blob(mol)], flat, workers=1)
    assert found.relaxed == pytest.approx([-42.0])
    assert len(found.relaxed) == len(found.kcal)


# -- a column of ensembles -------------------------------------------------------------------
def test_rank_cells_ranks_every_row_and_counts_the_rest(flat) -> None:
    cells = [mol_to_blob(ensemble_of(count=2)), "CCO", "", mol_to_blob(ensemble_of(count=1))]
    found = ensemble.rank_cells(cells, flat, workers=1)
    assert len(found) == 4
    assert found.ranked_rows == 2
    assert found.blobs[1] == b"" and found.blobs[2] == b""
    assert found.not_3d == 1  # the SMILES: a molecule with no coordinates
    assert found.relaxed == 3
    assert math.isnan(found.minima[1])
    assert found.minima[0] == pytest.approx(-42.0)


def test_cancelling_a_column_keeps_the_rows_already_ranked(flat) -> None:
    cancel = CancelToken()
    cells = [mol_to_blob(ensemble_of(count=1))] * 4

    def progress(done: int, _total: int) -> None:
        if done >= 2:
            cancel.cancel()

    with pytest.raises(Canceled) as stopped:
        ensemble.rank_cells(cells, flat, workers=1, progress=progress, cancel=cancel)
    partial = stopped.value.partial
    assert isinstance(partial, ensemble.RankResults)
    assert 2 <= len(partial) < 4
    assert partial.ranked_rows == len(partial)
