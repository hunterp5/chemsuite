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

"""The GFN2 tautomer ranking (``docs/QM_PLAN.md`` X5a), against the stand-in xtb.

Most of what this module decides is arithmetic and bookkeeping — which forms there are, how a
near-tie is reported, that a column's lists stay the same length — and those are tested on their
own functions rather than through a subprocess. What does need the stand-in is the ranking itself
and the refusals.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.chem.qm import run, tautomers
from chemsuite.chem.qm.errors import QmError
from chemsuite.chem.qm.program import Program
from chemsuite.core.jobs import Canceled, CancelToken
from chemsuite.core.mols import mol_to_blob
from tests.fake_xtb import BANNER, fake_xtb


@pytest.fixture
def by_geometry(tmp_path: Path) -> Program:
    """A stand-in whose energy depends on the geometry it was given, so forms differ.

    The real thing's energy depends on where the atoms are; this one's depends on the sum of
    their x coordinates, which is enough to make two tautomers rank and to make the ranking
    repeat exactly for the same input.
    """
    return fake_xtb(
        tmp_path,
        f"""
        lines = Path("input.xyz").read_text().splitlines()
        count = int(lines[0])
        rows = [line.split() for line in lines[2:2 + count]]
        total = sum(float(parts[1]) for parts in rows)
        moved = [lines[0], ""] + [" ".join(parts) for parts in rows]
        Path("xtbopt.xyz").write_text("\\n".join(moved) + "\\n")
        print({BANNER!r}.format(energy=-40.0 - abs(total) / 1000.0))
        """,
    )


@pytest.fixture
def refuses_everything(tmp_path: Path) -> Program:
    """A stand-in that gives up the way xtb gives up: exit 0, and a line saying it failed."""
    return fake_xtb(
        tmp_path,
        """
        print("#ERROR! Geometry optimization failed to converge geometry optimization")
        """,
    )


def pyridone() -> Chem.Mol:
    """2-hydroxypyridine, whose other form (2-pyridone) is the classic tautomer pair."""
    mol = Chem.AddHs(Chem.MolFromSmiles("Oc1ccccn1"))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    return mol


def a_form(delta: float, smiles: str = "x", *, as_drawn: bool = False) -> tautomers.Form:
    """A Form with only the fields the properties under test read."""
    return tautomers.Form(
        mol=Chem.MolFromSmiles("C"),
        smiles=smiles,
        hartree=-40.0 - delta,
        delta=delta,
        population=0.0,
        relaxed=1,
        as_drawn=as_drawn,
    )


class TestFormsOf:
    def test_finds_the_other_tautomer_of_the_classic_pair(self):
        found, total = tautomers.forms_of(pyridone())
        assert total >= 2
        assert Chem.CanonSmiles("O=c1cccc[nH]1") in found, found

    def test_the_drawn_form_comes_first(self):
        found, _total = tautomers.forms_of(pyridone())
        assert found[0] == Chem.MolToSmiles(Chem.RemoveHs(pyridone()))

    def test_every_form_keeps_the_input_charge(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)[O-]"))
        assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
        found, _total = tautomers.forms_of(mol)
        for smiles in found:
            assert Chem.GetFormalCharge(Chem.MolFromSmiles(smiles)) == -1, smiles

    def test_the_forms_are_deduplicated(self):
        found, _total = tautomers.forms_of(pyridone())
        assert len(found) == len(set(found))

    def test_the_limit_caps_the_list_and_the_total_still_counts(self):
        found, total = tautomers.forms_of(pyridone(), limit=1)
        assert len(found) == 1
        assert total >= 2

    def test_a_molecule_with_one_form_gives_itself(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
        found, _total = tautomers.forms_of(mol)
        assert found == ["CC"]


class TestPopulations:
    def test_they_sum_to_one(self):
        shares = tautomers.populations([0.0, 0.5, 2.0])
        assert sum(shares) == pytest.approx(1.0)

    def test_the_lowest_form_takes_the_largest_share(self):
        shares = tautomers.populations([0.0, 1.0, 3.0])
        assert shares[0] == max(shares)

    def test_a_far_form_is_effectively_absent(self):
        shares = tautomers.populations([0.0, 10.0])
        assert shares[1] < 1e-6

    def test_one_form_holds_everything(self):
        assert tautomers.populations([0.0]) == [1.0]

    def test_no_forms_is_no_shares(self):
        assert tautomers.populations([]) == []

    def test_energies_beyond_the_exponential_still_answer(self):
        shares = tautomers.populations([0.0, 1e6])
        assert sum(shares) == pytest.approx(1.0)
        assert shares[0] == pytest.approx(1.0)


class TestTellingFormsApart:
    def test_a_clear_winner_is_the_dominant_form(self):
        found = tautomers.Tautomers(forms=[a_form(0.0), a_form(3.0)])
        assert found.told_apart
        assert found.dominant is found.best

    def test_a_near_tie_has_no_dominant_form(self):
        found = tautomers.Tautomers(forms=[a_form(0.0), a_form(tautomers.NEAR_TIE_KCAL / 2)])
        assert not found.told_apart
        assert found.dominant is None
        assert found.best is not None  # a review still asks which came out lower

    def test_a_single_form_has_nothing_to_be_confused_with(self):
        found = tautomers.Tautomers(forms=[a_form(0.0)])
        assert found.told_apart
        assert found.dominant is not None

    def test_a_single_form_has_no_gap_rather_than_an_infinite_one(self):
        assert math.isnan(tautomers.Tautomers(forms=[a_form(0.0)]).gap)

    def test_nothing_measured_is_no_dominant_form(self):
        found = tautomers.Tautomers()
        assert not found.told_apart
        assert found.dominant is None
        assert found.best is None

    def test_reordered_when_the_drawn_form_is_not_the_lowest(self):
        found = tautomers.Tautomers(forms=[a_form(0.0, "a"), a_form(3.0, "b", as_drawn=True)])
        assert found.reordered

    def test_not_reordered_when_the_drawn_form_wins(self):
        found = tautomers.Tautomers(forms=[a_form(0.0, "a", as_drawn=True), a_form(3.0, "b")])
        assert not found.reordered

    def test_nothing_measured_is_not_a_reordering(self):
        assert not tautomers.Tautomers().reordered


class TestRanking:
    def test_the_forms_come_back_lowest_first(self, by_geometry: Program):
        found = tautomers.of(pyridone(), by_geometry)
        assert found.forms
        deltas = [form.delta for form in found.forms]
        assert deltas == sorted(deltas)
        assert deltas[0] == 0.0

    def test_every_share_is_accounted_for(self, by_geometry: Program):
        found = tautomers.of(pyridone(), by_geometry)
        assert sum(form.population for form in found.forms) == pytest.approx(1.0)

    def test_the_drawn_form_is_marked(self, by_geometry: Program):
        found = tautomers.of(pyridone(), by_geometry)
        assert sum(form.as_drawn for form in found.forms) == 1

    def test_each_form_carries_only_the_geometry_its_energy_belongs_to(self, by_geometry: Program):
        """Several conformers are embedded per form and one of them is the minimum reported.

        The others are where the force field left them, so carrying them along would attach one
        GFN2 energy to several geometries — the mismatch :mod:`.ensemble` avoids by the same
        means.
        """
        flexible = Chem.AddHs(Chem.MolFromSmiles("CCCC(=O)CC(=O)OCC"))
        assert AllChem.EmbedMolecule(flexible, randomSeed=42) == 0
        found = tautomers.of(
            flexible, by_geometry, tautomers.TautomerSettings(conformers=5, limit=2)
        )
        assert found.forms
        # the assertion below is only worth making if more than one conformer was really relaxed
        assert max(form.relaxed for form in found.forms) > 1
        for form in found.forms:
            assert form.mol.GetNumConformers() == 1, form.smiles

    def test_it_runs_in_water_by_default(self):
        assert tautomers.TautomerSettings().options().solvent == run.WATER

    def test_the_same_input_ranks_the_same_way_twice(self, by_geometry: Program):
        once = tautomers.of(pyridone(), by_geometry)
        twice = tautomers.of(pyridone(), by_geometry)
        assert [form.smiles for form in once.forms] == [form.smiles for form in twice.forms]
        assert [form.hartree for form in once.forms] == [form.hartree for form in twice.forms]

    def test_a_form_xtb_refuses_is_counted_by_name(self, refuses_everything: Program):
        found = tautomers.of(pyridone(), refuses_everything)
        assert not found.forms
        assert found.refused
        assert "converge" in found.refused[0][1].lower()

    def test_forms_past_the_limit_are_counted(self, by_geometry: Program):
        found = tautomers.of(
            pyridone(), by_geometry, tautomers.TautomerSettings(limit=1, conformers=1)
        )
        assert len(found.forms) == 1
        assert found.skipped >= 1


class TestColumns:
    def test_every_column_is_the_same_length(self, by_geometry: Program):
        cells = [mol_to_blob(pyridone()), b"", mol_to_blob(pyridone())]
        found = tautomers.cells(cells, by_geometry, workers=1)
        assert len(found) == len(cells)
        for column in (found.blobs, found.displays, found.gap, found.population, found.counted):
            assert len(column) == len(cells)

    def test_a_cell_with_no_molecule_is_counted_not_an_error(self, by_geometry: Program):
        found = tautomers.cells([b""], by_geometry, workers=1)
        assert found.unreadable == 1
        assert found.blobs == [b""]
        assert math.isnan(found.population[0])

    def test_no_cells_is_no_work(self, by_geometry: Program):
        assert len(tautomers.cells([], by_geometry)) == 0

    def test_progress_is_reported_once_a_cell(self, by_geometry: Program):
        seen: list[tuple[int, int]] = []
        tautomers.cells(
            [mol_to_blob(pyridone())] * 2,
            by_geometry,
            workers=1,
            progress=lambda done, total: seen.append((done, total)),
        )
        assert seen == [(1, 2), (2, 2)]

    def test_a_cancel_keeps_the_rows_already_finished(self, by_geometry: Program):
        token = CancelToken()

        def progress(done: int, _total: int) -> None:
            if done == 1:
                token.cancel()

        with pytest.raises(Canceled) as stopped:
            tautomers.cells(
                [mol_to_blob(pyridone())] * 4,
                by_geometry,
                workers=1,
                progress=progress,
                cancel=token,
            )
        partial = stopped.value.partial
        assert partial is not None
        assert len(partial) >= 1


class TestRefusals:
    def test_a_tautomer_that_cannot_be_read_back_is_refused_by_name(self, by_geometry: Program):
        settings = tautomers.TautomerSettings()
        with pytest.raises(QmError, match="read this tautomer back"):
            tautomers._lowest("not a smiles", by_geometry, settings.options(), settings, None)

    def test_the_near_tie_is_the_layers_own_refusal_not_an_exception(self):
        found = tautomers.Tautomers(forms=[a_form(0.0), a_form(0.1)])
        assert found.dominant is None
        assert not math.isnan(found.gap)


def test_the_zwitterion_of_an_amino_acid_is_one_of_its_forms():
    """Only the pKa model's microstates reach it, and they get there by way of the next charge:
    held to one charge, that enumerator takes no step and returns the molecule it was given."""
    found, _count = tautomers.forms_of(Chem.MolFromSmiles("NCC(=O)O"))
    assert Chem.CanonSmiles("[NH3+]CC(=O)[O-]") in found
    assert all(Chem.GetFormalCharge(Chem.MolFromSmiles(smiles)) == 0 for smiles in found)
