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
"""Choosing which side chains Vina may turn."""

from __future__ import annotations

import numpy as np

from chemsuite.macromolecule.dock import box as box_tools
from chemsuite.macromolecule.prepare import pipeline
from chemsuite.macromolecule.structure.select import select
from chemsuite.tools.macromolecule.dock import flexres
from tests.macromolecule.conftest import load


def _pocket():
    return pipeline.prepare(load("5gnk_pocket.cif.gz"), pipeline.Options(loop_max=1)).structure


def test_only_a_turnable_side_chain_counts() -> None:
    s = _pocket()
    by_name: dict[str, int] = {}
    for r in range(s.n_residues):
        by_name.setdefault(str(s.res_name[r]).strip(), r)
    assert flexres.can_turn(s, by_name["MET"])
    assert flexres.can_turn(s, by_name["CYS"])
    for rigid in ("GLY", "ALA", "PRO"):
        if rigid in by_name:
            assert not flexres.can_turn(s, by_name[rigid])
    ligand = next(r for r in range(s.n_residues) if str(s.res_name[r]).strip() == "80U")
    assert not flexres.can_turn(s, ligand)


def test_labels_and_typed_text_say_the_same_thing() -> None:
    s = _pocket()
    chosen = [r for r in range(s.n_residues) if str(s.res_seq[r]) in {"790", "797"}]
    labels = flexres.labels_of(s, chosen)
    assert labels == [s.residue_label(r) for r in chosen]
    found, missing = flexres.resolve(s, flexres.parse(", ".join(labels)))
    assert found == chosen and missing == []


def test_a_residue_this_protein_has_not_got_is_reported() -> None:
    s = _pocket()
    found, missing = flexres.resolve(s, ["A/MET 790", "Z/SER 1"])
    assert len(found) == 1 and missing == ["Z/SER 1"]


def test_the_selection_becomes_the_side_chains_it_touches() -> None:
    s = _pocket()
    wanted = [r for r in range(s.n_residues) if str(s.res_seq[r]) in {"790", "793", "797"}]
    mask = np.zeros(s.n_atoms, bool)
    for r in wanted:
        span = s.atoms_of(r)
        mask[span] = True
    assert flexres.from_mask(s, mask) == wanted


def test_a_selection_of_rigid_residues_gives_nothing() -> None:
    s = _pocket()
    gly = [r for r in range(s.n_residues) if str(s.res_name[r]).strip() in ("GLY", "PRO")]
    assert gly
    mask = np.zeros(s.n_atoms, bool)
    for r in gly:
        mask[s.atoms_of(r)] = True
    assert flexres.from_mask(s, mask) == []


def test_the_side_chains_near_the_box_come_nearest_first() -> None:
    s = _pocket()
    ligand = next(r for r in range(s.n_residues) if str(s.res_name[r]).strip() == "80U")
    box = box_tools.from_residue(s, ligand)
    near = flexres.near_box(s, box)
    assert near, "the EGFR pocket should have side chains reaching into its own box"
    assert all(flexres.can_turn(s, r) for r in near)
    # nearest the box's centre first, measured over the side-chain atoms that are inside it
    centre = np.asarray(box.centre, float)
    half = np.asarray(box.size, float) / 2.0 + flexres.NEAR
    xyz = s.xyz(0)
    inside = select(s, "sidechain") & np.all(np.abs(xyz - centre) <= half, axis=1)
    away = [
        float(np.min(np.linalg.norm(xyz[inside & (s.residue_of == r)] - centre, axis=1)))
        for r in near
    ]
    assert away == sorted(away)
    # the gatekeepers the pocket is known for are among them
    assert {"790", "793", "797"} & {str(s.res_seq[r]) for r in near}


def test_a_box_nowhere_near_the_protein_has_no_side_chains_in_it() -> None:
    s = _pocket()
    far = box_tools.Box((500.0, 500.0, 500.0), (10.0, 10.0, 10.0))
    assert flexres.near_box(s, far) == []
