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

"""Ligand sites: forms from a microstate model (here :class:`Stub`, standing in for chemsuite
pKa), written back."""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem

from chemsuite.ionisation.unipka import microstates
from chemsuite.macromolecule.prepare import (
    hydrogens,
    ligand_sites,
    pipeline,
    repair,
    sites,
    solve,
    templates,
)
from tests.macromolecule.conftest import load
from tests.macromolecule.prepare.test_hydrogens import _on

BENZAMIDINE_PH = 7.5
LN10 = float(np.log(10.0))
MEAN = 6.0
BASE_PKA, ACID_PKA = 10.0, 4.0
UNLIKELY = 50.0  # kT


class Stub:
    """Each N⁺ a base of pKa :data:`BASE_PKA`, each O⁻ or S⁻ an acid of :data:`ACID_PKA`
    (any other charge :data:`UNLIKELY`), independent of one another: ``E(pH) = G + ln10·n·
    (pH − μ)`` crosses over at the pKa when one proton costs ``−ln10·(pKa − μ)``."""

    name = "stub"
    mean = MEAN

    def __init__(self, base_pka: float = BASE_PKA, acid_pka: float = ACID_PKA) -> None:
        self.base_pka, self.acid_pka = base_pka, acid_pka
        self.asked: list[str] = []

    def microstates(self, mol: Chem.Mol, lower: int, upper: int):
        return microstates.ensemble(mol, lower, upper)

    def free_energy(self, mol: Chem.Mol) -> float:
        self.asked.append(Chem.MolToSmiles(mol))
        g = 0.0
        for a in mol.GetAtoms():
            q, n = a.GetFormalCharge(), a.GetAtomicNum()
            if q > 0:
                g += -LN10 * (self.base_pka - MEAN) if n == 7 else UNLIKELY
            elif q < 0:
                g += LN10 * (self.acid_pka - MEAN) if n in (8, 16) else UNLIKELY
        return g


def _protonated(name: str) -> hydrogens.Protonated:
    s = load(name)
    s = s.subset(s.element != 1)  # neutron entries: their H and D atoms off
    library = templates.Library()
    return hydrogens.add_hydrogens(repair.build_missing(repair.one_location(s), library), library)


@pytest.fixture(scope="module")
def trypsin() -> hydrogens.Protonated:
    """Trypsin with benzamidine (5MO0), cut to the pocket."""
    return _protonated("5mo0_pocket.cif.gz")


@pytest.fixture(scope="module")
def benzamidine(trypsin) -> sites.Site:
    found, notes = ligand_sites.find(trypsin, BENZAMIDINE_PH, pka=Stub())
    assert not notes
    (site,) = [x for x in found if str(trypsin.structure.res_name[x.residue]) == "BEN"]
    return site


def _forms(site: sites.Site) -> dict[str, list[sites.State]]:
    out: dict[str, list[sites.State]] = {}
    for st in site.states:
        out.setdefault(st.form, []).append(st)
    return out


def test_benzamidine_is_drawn_neutral_and_may_take_a_proton(benzamidine) -> None:
    forms = _forms(benzamidine)
    assert set(forms) == {ligand_sites.AS_DRAWN, "+H N1"}
    assert benzamidine.titrating and benzamidine.kind == sites.LIGAND
    charged = forms["+H N1"][0]
    assert charged.protons - forms[ligand_sites.AS_DRAWN][0].protons == 1
    assert charged.unlike == 1 and forms[ligand_sites.AS_DRAWN][0].unlike == 0
    assert sum(1 for p in charged.parents if p == "N1") == 2
    formal = dict(zip(charged.names, charged.formal, strict=True))
    partial = dict(zip(charged.names, charged.partial, strict=True))
    assert formal["N1"] == 1 and formal["N2"] == 0
    assert partial["N1"] == pytest.approx(0.5) and partial["N2"] == pytest.approx(0.5)


def test_apply_writes_the_ligand_form(trypsin, benzamidine) -> None:
    k = next(i for i, st in enumerate(benzamidine.states) if st.form == "+H N1")
    done = solve.apply(trypsin, [benzamidine], [k])
    s, r = done.structure, benzamidine.residue
    assert len(_on(s, r, "N1")) == 2 and len(_on(s, r, "N2")) == 2
    span = s.atoms_of(r)
    n1 = next(i for i in range(span.start, span.stop) if s.name[i] == "N1")
    assert int(s.charge[n1]) == 1
    assert done.states[r] == "+H N1"


def test_rotors_on_a_ligand_sites_atoms_are_left_to_it(trypsin) -> None:
    found = pipeline._sites(trypsin, pipeline.Options(ph=BENZAMIDINE_PH), None, frozenset(), [],
                            None, Stub())  # fmt: skip
    ligand = np.concatenate([x.moving for x in found if x.kind == sites.LIGAND])
    for site in found:
        if site.kind == sites.ROTOR:
            assert not np.isin(site.moving, ligand).any()


def test_a_phenol_near_its_pka_may_lose_its_proton() -> None:
    """T4 lysozyme's 2-propylphenol at pH 9, an acid of pKa 9.5: the phenol and the
    phenolate are its forms."""
    s = _protonated("3htb.cif.gz")
    found, _notes = ligand_sites.find(s, 9.0, pka=Stub(acid_pka=9.5))
    (site,) = found
    assert str(s.structure.res_name[site.residue]) == "JZ4"
    assert set(_forms(site)) == {ligand_sites.AS_DRAWN, "−H OAB"}  # OAB: its O


def test_atp_s_phosphates_are_ionized_and_its_amine_takes_no_proton() -> None:
    """PKA's ATP has more microstates than the model is given, drawn as its component draws it
    (every phosphate OH protonated). Every phosphorus OH goes by rule, the terminal one's
    second too, and no form gives one a proton back. The stub makes any N⁺ a base of pKa 10,
    yet no form puts a proton on the adenine's N6: its ring takes it."""
    p = _protonated("1atp.cif.gz")
    s = p.structure
    (atp,) = np.flatnonzero(s.res_name == "ATP")
    span = s.atoms_of(int(atp))
    ruled = [i for i in range(span.start, span.stop)
             if s.element[i] == 8 and s.charge[i] == -1]  # fmt: skip
    assert len(ruled) == 4
    found, notes = ligand_sites.find(p, 7.0, pka=Stub())
    assert not [n for n in notes if n.residue == atp]  # not kept as drawn
    (site,) = [x for x in found if x.residue == atp]
    names = {str(s.name[i]) for i in ruled}
    assert "O3G" in names or "O2G" in names
    for st in site.states:
        formal = dict(zip(st.names, st.formal, strict=True))
        assert all(formal.get(n, -1) == -1 for n in names)
        assert formal.get("N6", 0) == 0
    # the ring nitrogens are the stub's bases, so some form takes a proton there
    assert any(q > 0 for st in site.states for q in st.formal)


@pytest.mark.parametrize(
    ("smiles", "amine"),
    [
        ("Nc1nc2[nH]c(=O)[nH]c2c(=O)[nH]1", True),  # 8-oxoguanine's N2
        ("Nc1ncnc2[nH]cnc12", True),  # adenine's N6
        ("Nc1cc[nH]c(=O)n1", True),  # cytosine's N4
        ("Nc1ccncc1", True),  # 4-aminopyridine: its ring N is the base
        ("Nc1nccs1", True),  # 2-aminothiazole
        ("Nc1ccccc1", False),  # aniline keeps its anilinium
        ("NCc1ccccn1", False),  # an amine on a CH2 is its own base
        ("NC(=N)c1ccccc1", False),  # benzamidine, an open amidine
    ],
)
def test_an_amine_on_a_ring_with_a_ring_nitrogen_is_not_a_base(smiles, amine) -> None:
    mol = Chem.MolFromSmiles(smiles)
    assert (ligand_sites.ring_amines(mol) == {0}) is amine
