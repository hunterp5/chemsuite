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
"""A kinase domain's conformation (Modi & Dunbrack 2019) on PKA and on a DFG-out VEGFR2
(docs/FAMILY_PLAN.md, F3)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from chemsuite.macromolecule.families import conformation, search
from chemsuite.macromolecule.structure.sequence import chain_sequences


def state(structure, label: str) -> conformation.Conformation:
    hit = next(h for h in search.search(structure) if h.label == label)
    chain = next(c for c in chain_sequences(structure) if c.chain == hit.chain)
    found = conformation.anchors(hit.domains[0], chain.residue_at)
    active = np.isin(structure.altloc, ("", "A"))
    return conformation.classify(structure, found, structure.xyz(0), active)


def test_pka_is_dfg_in_blaminus_with_ac_in(kinase) -> None:
    pka = state(kinase, "E")
    assert pka.label == "DFGin · BLAminus · αC-in" and pka.active and not pka.note
    assert pka.distance < conformation.NOISE
    assert pka.ac_distance < conformation.AC_IN


def test_anchors_are_pkas_numbered_residues(kinase) -> None:
    hit = next(h for h in search.search(kinase) if h.label == "E")
    chain = next(c for c in chain_sequences(kinase) if c.chain == hit.chain)
    found = conformation.anchors(hit.domains[0], chain.residue_at)
    names = {k: f"{kinase.res_name[r]}{kinase.res_seq[r]}" for k, r in found.items()}
    assert names == {"x": "THR183", "asp": "ASP184", "phe": "PHE185", "lys": "LYS72",
                     "glu": "GLU91", "glu4": "LEU95"}  # fmt: skip


def test_a_type_ii_complex_is_dfg_out_bbaminus(dfg_out) -> None:
    vegfr2 = state(dfg_out, "A")
    assert vegfr2.spatial == "DFGout" and vegfr2.cluster == "BBAminus"
    assert not vegfr2.active


def test_the_centroids_are_table_s2s() -> None:
    assert conformation.CENTROIDS["BLAminus"] == ("DFGin", (-129, 179, 61, 81, -97, 20, -71))
    assert conformation.CENTROIDS["BBAminus"] == ("DFGout", (-138, -176, -144, 104, -82, -9, -70))
    assert conformation.CENTROIDS["BABtrans"] == ("DFGinter", (-80, 128, -117, 24, -85, 133, -179))
    groups = [group for group, _ in conformation.CENTROIDS.values()]
    assert groups.count("DFGin") == 6 and len(groups) == 8


def test_the_dihedral_distance_and_noise() -> None:
    centroid = np.array(conformation.CENTROIDS["BLAminus"][1], float)
    assert conformation.distance(centroid, centroid) == pytest.approx(0.0)
    # 2(1 − cos 180°) = 4 on one angle of seven
    turned = centroid.copy()
    turned[6] += 180
    assert conformation.distance(turned, centroid) == pytest.approx(4 / 7)
    assert conformation.nearest(centroid + 10, "DFGin")[0] == "BLAminus"
    assert conformation.nearest(centroid + 40, "DFGin")[0] == "noise"  # 2(1 − cos 40°) > 0.3
    cluster, near = conformation.nearest(centroid, "DFGup")  # no such group: no cluster
    assert cluster == "" and np.isnan(near)


def test_a_missing_phe_leaves_the_dfg_parts_blank(kinase) -> None:
    hit = next(h for h in search.search(kinase) if h.label == "E")
    chain = next(c for c in chain_sequences(kinase) if c.chain == hit.chain)
    found = conformation.anchors(hit.domains[0], chain.residue_at)
    found.pop("phe")
    blank = conformation.classify(kinase, found, kinase.xyz(0))
    assert (blank.spatial, blank.cluster, blank.ac) == ("", "", "αC-in")
    assert "not modeled" in blank.note and blank.label == "αC-in"


def test_a_dlg_kinase_has_no_phe_cz(kinase) -> None:
    hit = next(h for h in search.search(kinase) if h.label == "E")
    chain = next(c for c in chain_sequences(kinase) if c.chain == hit.chain)
    found = conformation.anchors(hit.domains[0], chain.residue_at)
    names = kinase.res_name.copy()
    names[found["phe"]] = "LEU"
    atoms = kinase.name.copy()
    span = kinase.atoms_of(found["phe"])
    atoms[span] = np.where(atoms[span] == "CZ", "CD", atoms[span])  # a Leu has no Cζ
    leu = replace(kinase, res_name=names, name=atoms)
    dlg = conformation.classify(leu, found, kinase.xyz(0))
    assert dlg.spatial == "" and dlg.note == "DFG has Leu, no Cζ" and dlg.ac == "αC-in"
