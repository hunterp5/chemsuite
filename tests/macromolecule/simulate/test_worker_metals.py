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

"""How the worker treats each metal site (``worker_metals``), run in this interpreter: the
decision needs no OpenMM, so the worker's script is loaded without starting its loop."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.simulate import worker

ZINC = 30


@pytest.fixture(scope="module")
def script() -> dict:
    namespace: dict = {"__name__": "chemsuite_worker"}
    source = worker.source().replace("\n\nmain()\n", "\n")
    exec(compile(source, "<openmm worker>", "exec"), namespace)
    return namespace


def _spec(with_ligand: bool = False, charge: int = 2) -> dict:
    """A zinc (atom 3) with a water (atoms 0–2) and, if asked, a ligand's oxygen (atom 4)."""
    kinds = ["water", "ion"] + (["molecule"] if with_ligand else [])
    labels = ["A/HOH 1", "A/ZN 2"] + (["A/LIG 3"] if with_ligand else [])
    return {
        "atoms": {"element": [8, 1, 1, ZINC] + ([8] if with_ligand else []),
                  "formal": [0, 0, 0, charge] + ([0] if with_ligand else [])},
        "residues": {"kind": kinds, "label": labels, "first": [0, 3, 4][: len(kinds)],
                     "count": [3, 1, 1][: len(kinds)]},
    }  # fmt: skip


def _treat(script, protocol: dict, contacts, with_ligand: bool = False, charge: int = 2):
    return script["_metal_sites"](_spec(with_ligand, charge), protocol, contacts)


def test_a_metal_is_held_by_default(script) -> None:
    (site,) = _treat(script, {}, [(3, 0)])
    assert site["treatment"] == "restrain" and site["partners"] == [0]


def test_a_validated_metal_is_modeled_when_the_run_models_metals(script) -> None:
    validated = {"metals": "model", "validated_metals": [ZINC]}
    assert _treat(script, validated, [(3, 0)])[0]["treatment"] == "model"
    # not validated: held, as it would be without models
    assert _treat(script, {"metals": "model"}, [(3, 0)])[0]["treatment"] == "restrain"


def test_a_metal_holding_a_ligand_stays_held(script) -> None:
    """No model here covers a ligand bound to a metal (the user's call, 2026-12-06)."""
    validated = {"metals": "model", "validated_metals": [ZINC]}
    (site,) = _treat(script, validated, [(3, 0), (3, 4)], with_ligand=True)
    assert site["treatment"] == "restrain" and site["molecules"] == ["A/LIG 3"]
    # the review's measurement models it anyway
    every = {"metals": "model", "model_every_metal": True}
    assert _treat(script, every, [(3, 0), (3, 4)], with_ligand=True)[0]["treatment"] == "model"


def test_a_modeled_metal_needs_no_contact_and_a_held_one_does(script) -> None:
    validated = {"metals": "model", "validated_metals": [ZINC]}
    assert _treat(script, validated, [])[0]["treatment"] == "model"
    with pytest.raises(script["Problems"]) as refused:
        _treat(script, {}, [])
    assert "no contact to hold it" in str(refused.value)


def test_refusing_metals_refuses_every_one(script) -> None:
    with pytest.raises(script["Problems"]) as refused:
        _treat(script, {"metals": "refuse"}, [(3, 0)])
    assert "needs a bonded force-field model" in str(refused.value)


def test_a_contact_must_name_a_metal(script) -> None:
    with pytest.raises(ValueError, match="not a metal"):
        _treat(script, {}, [(0, 3)])


def test_the_watch_measures_across_a_triclinic_boundary(script) -> None:
    """A rhombic dodecahedron's vectors (OpenMM's reduced form): a water just across the
    boundary is 2 Å from the metal, not a box length."""
    d = 40.0
    box = np.array([[d, 0, 0], [0, d, 0], [d / 2, d / 2, d * 2**0.5 / 2]])
    metal = np.array([0.5, 0.5, 0.5])
    across = metal - [2.0, 0, 0] + box[2] + box[0]
    delta = script["_image"](np.array([across - metal]), box)
    assert np.linalg.norm(delta) == pytest.approx(2.0)


def test_the_12_6_4_ions_typed_from_the_paper_give_parmeds_c4() -> None:
    """Li and Merz's Table 2 gives Rmin/2, ε and κ; C4 follows from their eq. 4. ParmEd's own
    table (``add1264.DEFAULT_C4_PARAMS["TIP3P"]``), made independently, is the check on the
    transcription."""
    from chemsuite.macromolecule.simulate.worker_metals import C4_WATER

    parmed = {30: 231.6, 28: 212.8, 27: 209.7, 29: 290.9, 26: 163.0, 25: 146.1, 48: 185.6}
    assert {z: round(C4_WATER[(z, 2)], 1) for z in parmed} == parmed


def test_an_ion_the_12_6_4_model_lacks_is_held(script) -> None:
    """Prepare's FE is Fe³⁺, and the 12-6-4 set here is divalent: that site is held."""
    model = {"metals": "model", "metal_model": "1264", "model_every_metal": True}
    assert _treat(script, model, [(3, 0)])[0]["treatment"] == "model"
    assert _treat(script, model, [(3, 0)], charge=3)[0]["treatment"] == "restrain"


def test_each_atom_gets_its_polarizability(script) -> None:
    """A water's on its oxygen, none on a hydrogen on oxygen, a carbon's and an oxygen's by
    their neighbours, an ion's by its charge, and none on a metal."""
    # water (0-2), methanol C (3) O (4) H on O (5) H on C (6-8), Na+ (9), Zn (10), a C=O (11, 12)
    spec = {
        "atoms": {"element": [8, 1, 1, 6, 8, 1, 1, 1, 1, 11, 30, 6, 8],
                  "formal": [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0]},
        "residues": {"kind": ["water", "molecule", "ion", "ion", "molecule"],
                     "label": ["W", "M", "NA", "ZN", "K"], "first": [0, 3, 9, 10, 11],
                     "count": [3, 6, 1, 1, 2]},
        "bonds": [[0, 1, 1], [0, 2, 1], [3, 4, 1], [4, 5, 1], [3, 6, 1], [3, 7, 1], [3, 8, 1],
                  [11, 12, 2]],
    }  # fmt: skip
    got = script["_polarizabilities"](spec)
    assert got == [1.444, 0.0, 0.0, 1.061, 0.637, 0.0, 0.387, 0.387, 0.387, 0.2495, 0.0,
                   1.352, 0.569]  # fmt: skip


# -- the polarized zinc residues (D6, phase C) -------------------------------------------------
#: each ff14SB form's net charge, which the polarized residues must keep
FORM_TOTAL = {"CYM": -1, "HID": 0, "HIE": 0, "GLU": -1, "ASP": -1}
SYMBOL = {"N": 7, "O": 8, "S": 16, "C": 6, "H": 1}


def test_each_polarized_residue_keeps_its_forms_total() -> None:
    """Fitted with each residue's total fixed (both papers), so a run's net charge and its
    counter-ions are what they were: a mistyped charge shows here."""
    from chemsuite.macromolecule.simulate.worker_metals import POLARIZED_CHARGES

    assert set(POLARIZED_CHARGES) == set(FORM_TOTAL)
    for form, table in POLARIZED_CHARGES.items():
        assert sum(table.values()) == pytest.approx(FORM_TOTAL[form], abs=1e-4), form


def _names(form: str) -> list[str]:
    from chemsuite.macromolecule.simulate.worker_metals import CARBOXYLATE, POLARIZED_CHARGES

    names = [n for n in POLARIZED_CHARGES[form] if n not in ("bound", "free")]
    return names + list(CARBOXYLATE.get(form, ()))


def _site(*ligands: tuple[str, str], water: bool = False) -> tuple[dict, list]:
    """A Zn²⁺ (atom 0) and one residue per (form, donor name) in *ligands*, each with every
    atom of its table; a water among the contacts if asked. Returns the spec and the
    contacts."""
    element, names, formal = [30], ["ZN"], [2]
    kinds, labels, firsts, counts, forms = ["ion"], ["A/ZN 1"], [0], [1], ["ZN"]
    contacts = []
    for k, (form, donor) in enumerate(ligands, 2):
        atoms = _names(form)
        firsts.append(len(element))
        counts.append(len(atoms))
        kinds.append("protein")
        labels.append(f"A/{form} {k}")
        forms.append(form)
        contacts.append((0, len(element) + atoms.index(donor)))
        names += atoms
        element += [SYMBOL[n[0]] for n in atoms]
        formal += [0] * len(atoms)
    if water:
        firsts.append(len(element))
        counts.append(3)
        kinds.append("water")
        labels.append("A/HOH 9")
        forms.append("HOH")
        contacts.append((0, len(element)))
        names += ["O", "H1", "H2"]
        element += [8, 1, 1]
        formal += [0, 0, 0]
    spec = {"atoms": {"element": element, "name": names, "formal": formal},
            "residues": {"kind": kinds, "label": labels, "first": firsts, "count": counts,
                         "name": forms},
            "bonds": []}  # fmt: skip
    return spec, contacts


MODEL_EVERY = {"metals": "model", "metal_model": "polarized", "model_every_metal": True}
CYS2HIS2 = (("CYM", "SG"), ("CYM", "SG"), ("HID", "NE2"), ("HIE", "ND1"))


def test_a_zinc_on_four_protein_donors_is_the_polarized_models(script) -> None:
    spec, contacts = _site(*CYS2HIS2)
    (site,) = script["_metal_sites"](spec, MODEL_EVERY, contacts)
    assert site["treatment"] == "model"
    spec, contacts = _site(("CYM", "SG"), ("HID", "NE2"), ("GLU", "OE2"), ("ASP", "OD1"))
    assert script["_metal_sites"](spec, MODEL_EVERY, contacts)[0]["treatment"] == "model"


@pytest.mark.parametrize(
    ("ligands", "water"),
    [
        # carbonic anhydrase: His3 and a water, which the papers do not cover
        ((("HID", "NE2"), ("HID", "NE2"), ("HIE", "ND1")), True),
        # a His bound through the N that carries its hydrogen: not the residue fitted
        ((("CYM", "SG"), ("CYM", "SG"), ("CYM", "SG"), ("HID", "ND1")), False),
        # three donors only
        ((("CYM", "SG"), ("CYM", "SG"), ("CYM", "SG")), False),
        # a neutral Cys (CYS) is not the cysteinate fitted
        ((("CYM", "SG"), ("CYM", "SG"), ("CYM", "SG"), ("CYS", "SG")), False),
    ],
)
def test_a_site_the_polarized_residues_do_not_cover_is_held(script, ligands, water) -> None:
    from chemsuite.macromolecule.simulate.worker_metals import POLARIZED_CHARGES

    if any(form not in POLARIZED_CHARGES for form, _ in ligands):  # CYS: build it as CYM, rename it
        spec, contacts = _site(*[("CYM", d) for _, d in ligands], water=water)
        spec["residues"]["name"][-1] = "CYS"
    else:
        spec, contacts = _site(*ligands, water=water)
    (site,) = script["_metal_sites"](spec, MODEL_EVERY, contacts)
    assert site["treatment"] == "restrain"


def test_a_carboxylate_bound_on_both_oxygens_is_held(script) -> None:
    spec, contacts = _site(("CYM", "SG"), ("CYM", "SG"), ("ASP", "OD1"))
    first = spec["residues"]["first"][-1]
    contacts.append((0, first + spec["atoms"]["name"][first:].index("OD2")))
    assert script["_metal_sites"](spec, MODEL_EVERY, contacts)[0]["treatment"] == "restrain"


def test_the_polarized_residues_set_charges_and_sizes(script) -> None:
    """Every atom of a bound residue takes its table's charge, the oxygen that binds takes the
    bound charge whichever its name, and the donors and the zinc take the papers' σ."""
    spec, contacts = _site(("CYM", "SG"), ("HID", "NE2"), ("HIE", "ND1"), ("GLU", "OE2"))
    sites = script["_metal_sites"](spec, MODEL_EVERY, contacts)
    charge, sigma = script["_polarized_residues"](spec, sites)
    names, rows = spec["atoms"]["name"], spec["residues"]
    glu = range(rows["first"][4], rows["first"][4] + rows["count"][4])
    by_name = {names[i]: charge[i] for i in glu}
    assert (by_name["OE2"], by_name["OE1"]) == (-1.0627, -0.6870)
    assert len(charge) == sum(rows["count"][1:])
    assert sum(charge.values()) == pytest.approx(-2.0, abs=1e-4)  # CYM and GLU
    donors = [j for _, j in contacts]
    assert [sigma[j] for j in donors] == [3.66359, 3.35, 3.35, 3.05992]
    assert sigma[0] == 2.59452
