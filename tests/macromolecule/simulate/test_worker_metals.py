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
