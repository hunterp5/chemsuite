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
"""Interactions in known pockets, against what the papers and PLIP report."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.ligands import interactions as it
from chemsuite.apps.viewer.structure import io
from chemsuite.apps.viewer.structure.model import AMINO, WATER, Structure
from chemsuite.apps.viewer.structure.select import select
from chemsuite.chem.molview.elements import vdw_radii


def _ligand(s: Structure, name: str) -> int:
    return int(np.flatnonzero(s.res_name == name)[0])


def _found(s: Structure, name: str) -> it.Interactions:
    return it.find(s, it.ligand_query(s, _ligand(s, name)))


def _pairs(s: Structure, found: it.Interactions, kind: int) -> dict[tuple[str, str], float]:
    """{(query atom name, "RES123 NAME"): distance} for one kind."""
    out = {}
    for k in np.flatnonzero(found.kind == kind).tolist():
        a, b = int(found.a[k]), int(found.b[k])
        r = int(s.residue_of[b])
        partner = f"{s.res_name[r]}{s.res_seq[r]}{s.icode[r]} {s.name[b]}"
        out[(str(s.name[a]), partner)] = float(found.distance[k])
    return out


def test_ppack_in_thrombin(thrombin) -> None:
    found = _found(thrombin, "0G6")
    hbonds = _pairs(thrombin, found, it.HBOND)
    for pair in [("N", "GLY216 O"), ("O", "GLY216 N"),  # the antiparallel strand
                 ("O2", "GLY193 N"), ("O2", "SER195 N")]:  # the oxyanion hole  # fmt: skip
        assert pair in hbonds
    # the S1 pocket: the arginine on ASP189 is a hydrogen bond, drawn as one, with no ionic
    # line beside it, and nothing is left to call a salt bridge
    assert hbonds[("NH2", "ASP189 OD2")] == pytest.approx(2.68, abs=0.01)
    assert not _pairs(thrombin, found, it.SALT_BRIDGE)
    assert all(it.HBOND_MIN <= d <= it.HBOND_MAX for d in hbonds.values())


def test_atp_in_protein_kinase_a(kinase) -> None:
    found = _found(kinase, "ATP")
    hbonds = _pairs(kinase, found, it.HBOND)
    assert hbonds[("N6", "GLU121 O")] == pytest.approx(3.01, abs=0.01)  # the hinge
    assert ("N1", "VAL123 N") in hbonds
    # both catalytic lysines hold the phosphates: LYS72 within the hydrogen-bond window is
    # drawn as bonds, LYS168 at 2.44 Å is nearer than HBOND_MIN and stays an ionic contact
    assert {"LYS72 NZ"} <= {b for _a, b in hbonds}
    salt = _pairs(kinase, found, it.SALT_BRIDGE)
    assert {b for _a, b in salt} == {"LYS168 NZ"}
    assert all(d < it.HBOND_MIN for d in salt.values())
    metals = _pairs(kinase, found, it.METAL)
    assert len(metals) == 4 and {b for _a, b in metals} == {"MN351 MN", "MN352 MN"}
    assert all(d < 2.3 for d in metals.values())
    # no hydrogen bond to a water: those are water bridges, each ending at the protein
    assert not any(b.startswith("HOH") for _a, b in hbonds)
    bridges = found.kind == it.WATER_BRIDGE
    waters = kinase.res_name[kinase.residue_of[found.b[bridges]]] == "HOH"
    ends = kinase.res_name[kinase.residue_of[found.b[bridges][~waters]]]
    assert waters.any() and "HOH" not in ends.tolist()


def test_a_water_bridge_makes_an_angle_a_water_can(kinase) -> None:
    """Each bridging water has a query atom and a partner whose hydrogen bonds to it point at
    it and meet there at PLIP's 71–140°: a water in reach of both but in line with them, or
    off a lone pair, bridges nothing."""
    query = it.ligand_query(kinase, _ligand(kinase, "ATP"))
    found = it.find(kinase, query)
    xyz = kinase.xyz(0).astype(np.float64)
    neighbors = it.heavy_neighbors(kinase)
    bridges = np.flatnonzero(found.kind == it.WATER_BRIDGE)
    assert len(bridges)
    water = kinase.res_kind[kinase.residue_of] == WATER
    legs: dict[int, tuple[set[int], set[int]]] = {}
    for k in bridges.tolist():
        a, b = int(found.a[k]), int(found.b[k])
        w, other = (b, a) if water[b] else (a, b)
        assert it._points_at(xyz, neighbors, other, w)  # 1ATP has no hydrogens
        legs.setdefault(w, (set(), set()))[0 if query[other] else 1].add(other)
    for w, (mine, theirs) in legs.items():
        assert mine and theirs
        assert any(it.WATER_OMEGA_MIN < it._angle(xyz[i], xyz[w], xyz[j]) < it.WATER_OMEGA_MAX
                   for i in mine for j in theirs)  # fmt: skip


def test_a_covalent_inhibitor_in_egfr(egfr) -> None:
    found = _found(egfr, "80U")
    hbonds = _pairs(egfr, found, it.HBOND)
    assert hbonds[("N1", "MET793 N")] == pytest.approx(3.22, abs=0.01)  # the hinge
    assert hbonds[("NAB", "GLN791 O")] == pytest.approx(3.48, abs=0.01)
    halogen = _pairs(egfr, found, it.HALOGEN)
    assert halogen == {("CLA", "LEU788 O"): pytest.approx(3.21, abs=0.01)}
    # the warhead's own cysteine is bonded, not an interaction
    assert not any(b.startswith("CYS797") for _a, b in hbonds)


def test_a_hydrophobic_pocket(lysozyme) -> None:
    found = _found(lysozyme, "JZ4")
    contacts = _pairs(lysozyme, found, it.HYDROPHOBIC)
    residues = {b.split()[0] for _a, b in contacts}
    assert {"ALA99", "LEU118", "PHE153", "VAL103", "LEU84"} <= residues
    assert len(residues) == len(contacts)  # one line per residue
    assert all(d <= it.HYDROPHOBIC_MAX for d in contacts.values())
    assert found.counts().get(it.SALT_BRIDGE, 0) == 0


def test_lines_start_at_the_query(kinase) -> None:
    query = it.ligand_query(kinase, _ligand(kinase, "ATP"))
    found = it.find(kinase, query)
    # 1ATP carries no hydrogens, so every line starts at the query's own atom
    assert not (kinase.element == 1).any()
    assert np.allclose(found.start, kinase.xyz(0)[found.a], atol=1e-4)
    direct = found.kind != it.WATER_BRIDGE
    assert query[found.a[direct]].all() and not query[found.b[direct]].any()
    assert np.allclose(np.linalg.norm(found.end - found.start, axis=1), found.distance)


def test_a_peptide_can_be_the_query(kinase) -> None:
    peptide = kinase.atom_chain == 1
    found = it.find(kinase, peptide)
    assert found.counts()[it.HBOND] >= 3  # PKI's arginines on the kinase's acids, as bonds
    assert not peptide[found.b[found.kind != it.WATER_BRIDGE]].any()


def test_nothing_to_find() -> None:
    s = io.parse(_PDB.replace("CL ", "C  ").replace("CL1", "C7 "), "pdb")
    assert len(it.find(s, np.zeros(s.n_atoms, bool))) == 0


_PDB = """\
HETATM    1  C1  CLB A 900       0.000   1.400   0.000  1.00 10.00           C
HETATM    2  C2  CLB A 900       1.212   0.700   0.000  1.00 10.00           C
HETATM    3  C3  CLB A 900       1.212  -0.700   0.000  1.00 10.00           C
HETATM    4  C4  CLB A 900       0.000  -1.400   0.000  1.00 10.00           C
HETATM    5  C5  CLB A 900      -1.212  -0.700   0.000  1.00 10.00           C
HETATM    6  C6  CLB A 900      -1.212   0.700   0.000  1.00 10.00           C
HETATM    7 CL1  CLB A 900       0.000   3.150   0.000  1.00 10.00          CL
ATOM      8  N   GLY B   1      -1.000   7.300   0.000  1.00 10.00           N
ATOM      9  CA  GLY B   1      -1.000   8.750   0.000  1.00 10.00           C
ATOM     10  C   GLY B   1       0.000   7.400   0.000  1.00 10.00           C
ATOM     11  O   GLY B   1       0.000   6.180   0.000  1.00 10.00           O
END
"""


def test_a_halogen_bond_needs_the_c_x_line_to_point_at_the_acceptor() -> None:
    s = io.parse(_PDB, "pdb")
    found = _found(s, "CLB")
    assert _pairs(s, found, it.HALOGEN) == {("CL1", "GLY1 O"): pytest.approx(3.03, abs=0.01)}
    bent = s.with_coords(s.coords + np.where(s.name == "O", 1, 0)[None, :, None]
                         * np.array([2.5, -0.8, 0.0], np.float32))  # fmt: skip
    assert it.HALOGEN not in _found(bent, "CLB").counts()


_STACK = """\
HETATM    1  C1  BNZ A 900       0.000   1.400   3.700  1.00 10.00           C
HETATM    2  C2  BNZ A 900       1.212   0.700   3.700  1.00 10.00           C
HETATM    3  C3  BNZ A 900       1.212  -0.700   3.700  1.00 10.00           C
HETATM    4  C4  BNZ A 900       0.000  -1.400   3.700  1.00 10.00           C
HETATM    5  C5  BNZ A 900      -1.212  -0.700   3.700  1.00 10.00           C
HETATM    6  C6  BNZ A 900      -1.212   0.700   3.700  1.00 10.00           C
ATOM      7  CB  PHE B   1       0.000   2.900   0.000  1.00 10.00           C
ATOM      8  CG  PHE B   1       0.000   1.400   0.000  1.00 10.00           C
ATOM      9  CD1 PHE B   1       1.212   0.700   0.000  1.00 10.00           C
ATOM     10  CD2 PHE B   1      -1.212   0.700   0.000  1.00 10.00           C
ATOM     11  CE1 PHE B   1       1.212  -0.700   0.000  1.00 10.00           C
ATOM     12  CE2 PHE B   1      -1.212  -0.700   0.000  1.00 10.00           C
ATOM     13  CZ  PHE B   1       0.000  -1.400   0.000  1.00 10.00           C
END
"""


def test_a_stacked_ring_has_no_hydrophobic_contact_besides() -> None:
    s = io.parse(_STACK, "pdb")
    counts = _found(s, "BNZ").counts()
    assert counts.get(it.PI_STACK) == 1 and it.HYDROPHOBIC not in counts
    # slid off the ring's axis, the rings no longer stack and their carbons touch
    slid = s.with_coords(s.coords + np.where(s.res_name[s.residue_of] == "BNZ", 1, 0)[None, :, None]
                         * np.array([3.0, 0.0, -0.2], np.float32))  # fmt: skip
    counts = _found(slid, "BNZ").counts()
    assert it.PI_STACK not in counts and counts.get(it.HYDROPHOBIC) == 1


def test_describe(kinase) -> None:
    found = _found(kinase, "ATP")
    k = int(np.flatnonzero(found.kind == it.METAL)[0])
    text = it.describe(kinase, found, k)
    assert text.startswith("Metal  E/ATP 355/O")
    assert text.endswith(f" Å  strength {found.strength[k]:.2f}")


def test_a_hydrogen_bonds_energy_is_kabsch_and_sanders(kinase) -> None:
    """An ideal amide bond is about -3 kcal/mol, as Kabsch & Sander say of a good one."""
    o, c = np.array([0.0, 0, 0]), np.array([-1.23, 0, 0])  # C=O, the H and N along x from O
    h, n = np.array([1.9, 0, 0]), np.array([2.9, 0, 0])
    ideal = it.hbond_energy(o, c, h, n)
    assert ideal == pytest.approx(-2.9, abs=0.1)
    further = it.hbond_energy(o, c, np.array([2.2, 0, 0]), np.array([3.2, 0, 0]))
    assert -0.5 > further > ideal  # weaker, but still a bond the dictionary counts
    bent = it.hbond_energy(o, c, np.array([0.0, 1.9, 0]), np.array([0.0, 2.9, 0]))
    assert bent > ideal  # the same distance, the hydrogen off the C=O axis
    # only hydrogen bonds carry one, and only where the hydrogen is placed
    found = _found(kinase, "ATP")  # no hydrogens: the heavy atoms decide
    assert np.isnan(found.energy).all()
    assert np.isnan(found.energy[found.kind != it.HBOND]).all()


def test_a_hydrogen_bonds_energy_is_said_where_it_is_known(kinase) -> None:
    found = _found(kinase, "ATP")
    k = int(np.flatnonzero(found.kind == it.HBOND)[0])
    assert "kcal/mol" not in it.describe(kinase, found, k)
    told = it.Interactions(found.kind, found.a, found.b, found.start, found.end,
                           found.distance, found.strength,
                           np.full(len(found), -1.63, np.float32))  # fmt: skip
    assert it.describe(kinase, told, k).endswith("  -1.6 kcal/mol")


def test_strength_runs_from_the_typical_distance_to_the_cut_off() -> None:
    for kind in it.TYPICAL:
        if kind == it.CLASH:
            continue  # judged on its overlap, the other way about: its own test below
        typical, cutoff = it.TYPICAL[kind], it.CUTOFF[kind]
        assert it.strength(kind, typical - 0.3) == it.strength(kind, typical) == 1.0
        assert it.strength(kind, cutoff) == 0.0
        assert it.strength(kind, (typical + cutoff) / 2) == pytest.approx(0.5)
    # the angle a kind is judged on scales it, from 1 straight on to 0 at its cut-off
    assert it.strength(it.HBOND, 2.8, angle=180.0) == 1.0
    assert it.strength(it.HBOND, 2.8, angle=it.HBOND_DHA_MIN) == 0.0
    assert it.strength(it.HALOGEN, 3.0, angle=160.0) == pytest.approx(0.5)


def test_every_interaction_found_has_a_strength(kinase, thrombin) -> None:
    for s, name in ((kinase, "ATP"), (thrombin, "0G6")):
        found = _found(s, name)
        assert len(found.strength) == len(found)
        assert (found.strength >= 0).all() and (found.strength <= 1).all()
        assert (found.strength > 0.5).any()
    # the S1 contact at 2.68 Å, drawn as a hydrogen bond, is inside its typical distance
    found = _found(thrombin, "0G6")
    s1 = next(k for k in range(len(found))
              if found.kind[k] == it.HBOND and abs(found.distance[k] - 2.68) < 0.01)  # fmt: skip
    assert found.strength[s1] == 1.0


def test_a_stack_is_judged_by_its_arrangements_distance() -> None:
    s = io.parse(_STACK, "pdb")  # face to face, 3.7 Å apart
    found = _found(s, "BNZ")
    assert found.strength[found.kind == it.PI_STACK].tolist() == [1.0]
    raised = s.with_coords(s.coords + np.where(s.res_name[s.residue_of] == "BNZ", 1, 0)
                           [None, :, None] * np.array([0.0, 0.0, 1.0], np.float32))  # fmt: skip
    found = _found(raised, "BNZ")  # 4.7 Å: (5.5 - 4.7) / (5.5 - 3.8) of the way
    assert found.strength[found.kind == it.PI_STACK][0] == pytest.approx(0.8 / 1.7, abs=1e-3)


def test_a_display_shows_and_saves_its_interactions(kinase) -> None:
    from chemsuite.apps.viewer.look.display import Display, compose

    shown = Display("1ATP", "1ATP", kinase, hidden_kinds=frozenset(), show_strength=False)
    assert len(compose([shown]).lines) == 0
    shown.show_interactions(it.ligand_query(kinase, _ligand(kinase, "ATP")))
    scene = compose([shown])
    found = scene.interactions[0]
    assert len(found) > 20 and shown.interactions() is found  # cached
    assert set(np.unique(scene.lines.owner)) == set(found.a.tolist())
    hbond = np.array(it.COLORS[it.HBOND], np.float32)
    assert np.isclose(scene.lines_look[:, :3], hbond).all(axis=1).any()
    # strength collars join the lines, owned by the same query atoms, and are saved
    dashes = len(scene.lines)
    shown.show_strength = True
    worn = compose([shown])
    assert len(worn.lines) > dashes and len(worn.lines_look) == len(worn.lines)
    assert set(np.unique(worn.lines.owner)) == set(found.a.tolist())
    again = Display("1ATP", "1ATP", kinase)
    again.set_state(shown.state())
    assert again.show_strength
    again = Display("1ATP", "1ATP", kinase)
    again.set_state(shown.state())
    assert np.array_equal(again.query, shown.query)
    shown.show_interactions(None)
    assert len(compose([shown]).lines) == 0


def test_kinds_of_interaction_can_be_hidden_and_stay_hidden(kinase) -> None:
    from chemsuite.apps.viewer.look.display import Display, compose

    shown = Display("1ATP", "1ATP", kinase)
    shown.show_interactions(it.ligand_query(kinase, _ligand(kinase, "ATP")))
    assert shown.hidden_kinds == {it.SALT_BRIDGE, it.HYDROPHOBIC, it.METAL}  # at first
    shown.hidden_kinds = frozenset()
    every = compose([shown]).interactions[0]
    assert {it.HBOND, it.WATER_BRIDGE} <= set(every.kind.tolist())
    shown.hidden_kinds = frozenset({it.WATER_BRIDGE, it.HYDROPHOBIC})
    scene = compose([shown])
    left = scene.interactions[0]
    assert not np.isin(left.kind, [it.WATER_BRIDGE, it.HYDROPHOBIC]).any()
    assert len(left) == int((~np.isin(every.kind, [it.WATER_BRIDGE, it.HYDROPHOBIC])).sum())
    assert set(np.unique(scene.lines.owner)) == set(left.a.tolist())
    again = Display("1ATP", "1ATP", kinase)
    again.set_state(shown.state())  # saved with the session
    assert again.hidden_kinds == shown.hidden_kinds
    edited = Display("1ATP", "1ATP", kinase)
    edited.carry(shown)  # an edit (Prepare) keeps them hidden
    assert edited.hidden_kinds == shown.hidden_kinds
    again.set_state({**shown.state(), "hidden_interactions": [99, "x"]})  # nonsense: ignored
    assert again.hidden_kinds == frozenset()


def test_a_hydrogen_bond_uses_the_hydrogen_where_the_structure_has_one(nmr) -> None:
    """Ubiquitin's NMR models carry their hydrogens, so the real D–H···A geometry is used and
    the line is drawn from the hydrogen, not from the heavy atom behind it."""
    backbone = (nmr.atom_chain == 0) & np.isin(nmr.name, ["N", "O"])
    found = it.find(nmr, backbone)
    hbonds = np.flatnonzero(found.kind == it.HBOND)
    assert len(hbonds) >= 5
    drawn = found.start[hbonds]
    donors = nmr.xyz(0)[found.a[hbonds]]
    from_hydrogen = ~np.isclose(np.linalg.norm(drawn - donors, axis=1), 0.0, atol=1e-4)
    assert from_hydrogen.any(), "a bond the query donates starts at its hydrogen"
    # where it does, the hydrogen is on the donor and within reach of the acceptor
    for k in np.flatnonzero(from_hydrogen).tolist():
        line = found.start[hbonds][k]
        donor = nmr.xyz(0)[found.a[hbonds][k]]
        acceptor = nmr.xyz(0)[found.b[hbonds][k]]
        assert np.linalg.norm(line - donor) < 1.2  # an X–H bond length
        assert np.linalg.norm(line - acceptor) <= it.HBOND_H_MAX + 1e-4
        angle = it._angle(donor, line, acceptor)
        assert angle >= it.HBOND_DHA_MIN
    # the distance stays the donor–acceptor one, whatever the line is drawn between
    assert all(it.HBOND_MIN <= d <= it.HBOND_MAX for d in found.distance[hbonds])


def test_a_protonated_residue_donates_only_where_it_has_a_hydrogen(nmr) -> None:
    """A His (or any residue) carrying hydrogens is not a donor on a nitrogen that has none:
    its tautomer decides, instead of the heavy-atom guess accepting both."""
    hydrogens = it.Hydrogens(nmr, nmr.active())
    nitrogen = np.flatnonzero((nmr.element == 7) & (nmr.atom_chain == 0))
    bare = [i for i in nitrogen.tolist() if not hydrogens.on(i)]
    assert bare, "ubiquitin has a polar nitrogen with no hydrogen on it"
    assert all(hydrogens.protonated(i) for i in bare)  # their residues do carry hydrogens
    found = it.find(nmr, np.isin(np.arange(nmr.n_atoms), bare))
    donated = [
        int(found.a[k])
        for k in np.flatnonzero(found.kind == it.HBOND).tolist()
        if int(found.a[k]) in set(bare)
    ]
    for i in donated:  # each one is the acceptor's partner, never the donor
        assert not hydrogens.on(i)


def test_a_hydroxyl_whose_hydrogen_points_elsewhere_still_donates(nmr) -> None:
    """A hydroxyl's hydrogen spins about its C–O bond and was placed, not seen: Thr 7's points
    away from Lys 11's carbonyl, yet the heavy atoms say the bond is there, and it is kept,
    drawn from the oxygen."""
    hydrogens = it.Hydrogens(nmr, nmr.active())
    og1 = next(i for i in range(nmr.n_atoms) if nmr.atom_label(i) == "A/THR 7/OG1")
    o = next(i for i in range(nmr.n_atoms) if nmr.atom_label(i) == "A/LYS 11/O")
    assert hydrogens.on(og1) and it._donor_hydrogen(nmr.xyz(0), hydrogens, og1, o) is None
    found = it.find(nmr, np.arange(nmr.n_atoms) == og1)
    k = next(k for k in np.flatnonzero(found.kind == it.HBOND).tolist() if found.b[k] == o)
    assert np.allclose(found.start[k], nmr.xyz(0)[og1])
    # a backbone N–H is not free to turn: with no hydrogen pointing, it does not donate
    neighbors = it.heavy_neighbors(nmr)
    n = next(i for i in range(nmr.n_atoms) if nmr.atom_label(i) == "A/LYS 11/N")
    assert not it._free_rotor(nmr, neighbors, hydrogens, n)
    assert it._free_rotor(nmr, neighbors, hydrogens, og1)


# -- within the protein ---------------------------------------------------------------------------


def _residue(s: Structure, chain: str, number: int) -> np.ndarray:
    return select(s, f"chain {chain} and resi {number}")


def _ends(s: Structure, found: it.Interactions) -> list[tuple[int, int]]:
    return list(zip(s.residue_of[found.a].tolist(), s.residue_of[found.b].tolist(), strict=True))


def test_a_protein_s_own_interactions_are_each_given_once(kinase) -> None:
    found = it.find_in_protein(kinase, np.ones(kinase.n_atoms, bool))
    assert {it.HBOND, it.HYDROPHOBIC, it.WATER_BRIDGE} <= set(found.kind.tolist())
    assert not {it.METAL, it.HALOGEN} & set(found.kind.tolist())
    keys = found.keys(kinase.n_atoms)
    assert len(np.unique(keys)) == len(keys)
    assert all(a != b for a, b in _ends(kinase, found))
    kinds = kinase.res_kind[kinase.residue_of]
    assert np.isin(kinds[found.a], (AMINO, WATER)).all()
    assert np.isin(kinds[found.b], (AMINO, WATER)).all()
    # one hydrophobic line for two residues, and none for two bonded to each other
    pairs = [tuple(sorted(p)) for p in _ends(kinase, found.subset(found.kind == it.HYDROPHOBIC))]
    assert len(set(pairs)) == len(pairs)
    of = kinase.residue_of[kinase.bonds]
    assert not {tuple(sorted(p)) for p in of.tolist()} & set(pairs)


def test_the_lysine_and_glutamate_of_an_active_kinase(kinase) -> None:
    """LYS72 holds GLU91 of the αC helix: found from either, and with both in the query, where
    :func:`find` sees nothing between them."""
    lysine, glutamate = _residue(kinase, "E", 72), _residue(kinase, "E", 91)

    def between(found: it.Interactions) -> list[int]:
        ends = {int(kinase.residue_of[m][0]) for m in (lysine, glutamate)}
        return [k for k, pair in enumerate(_ends(kinase, found)) if set(pair) == ends]

    counts = {len(between(it.find_in_protein(kinase, q)))
              for q in (lysine, glutamate, lysine | glutamate)}  # fmt: skip
    assert len(counts) == 1 and counts.pop() >= 1
    assert not between(it.find(kinase, lysine | glutamate))


def test_one_residue_has_the_protein_partners_that_find_gives_it(kinase) -> None:
    query = _residue(kinase, "E", 72)
    own, every = it.find_in_protein(kinase, query), it.find(kinase, query)
    amino = kinase.res_kind[kinase.residue_of] == AMINO
    linked = np.array([abs(a - b) == 1 for a, b in _ends(kinase, every)])
    expected = every.subset(
        amino[every.b] & np.isin(every.kind, (it.HBOND, it.SALT_BRIDGE, it.HYDROPHOBIC))
        & ~(linked & (every.kind == it.HYDROPHOBIC))
    )  # fmt: skip
    own = own.subset(np.isin(own.kind, (it.HBOND, it.SALT_BRIDGE, it.HYDROPHOBIC)))
    n = kinase.n_atoms
    assert len(own) and set(own.keys(n).tolist()) == set(expected.keys(n).tolist())


def test_only_backbone_to_backbone_hydrogen_bonds_count_as_the_backbone_s(kinase) -> None:
    found = it.find_in_protein(kinase, np.ones(kinase.n_atoms, bool))
    backbone = it.between_backbones(kinase, found)
    assert 0 < backbone.sum() < (found.kind == it.HBOND).sum()
    assert (found.kind[backbone] == it.HBOND).all()
    names = set(kinase.name[found.a[backbone]]) | set(kinase.name[found.b[backbone]])
    assert names <= {"N", "O", "OXT"}


def test_nothing_but_protein_has_interactions_within_it(kinase) -> None:
    assert not len(it.find_in_protein(kinase, it.ligand_query(kinase, _ligand(kinase, "ATP"))))


# -- clashes --------------------------------------------------------------------------------------


def _pushed(s: Structure, residue: int, by: float) -> tuple[Structure, np.ndarray]:
    """The structure with one residue moved *by* Å along x, and that residue's atoms."""
    query = it.ligand_query(s, residue)
    xyz = s.xyz(0).copy()
    xyz[query] += np.array([by, 0.0, 0.0], np.float32)
    return s.with_coords(xyz), query


def test_a_refined_pocket_holds_no_clash(kinase, egfr, thrombin) -> None:
    for s, name in ((kinase, "ATP"), (egfr, "80U"), (thrombin, "0G6")):
        found = _found(s, name)
        assert len(found) and it.CLASH not in found.kind.tolist()


def test_a_pose_pushed_into_the_protein_clashes(kinase) -> None:
    moved, query = _pushed(kinase, _ligand(kinase, "ATP"), 1.2)
    found = it.find(moved, query)
    clashes = found.subset(found.kind == it.CLASH)
    assert len(clashes) >= 3
    xyz = moved.xyz(0)
    for k in range(len(clashes)):
        a, b = int(clashes.a[k]), int(clashes.b[k])
        assert query[a] and not query[b]  # the query's own overlaps are not clashes
        radii = vdw_radii(moved.element[[a, b]])
        deep = float(radii.sum() - np.linalg.norm(xyz[a] - xyz[b]))
        assert deep >= it.CLASH_OVERLAP
        assert it.overlap(moved, clashes, k) == pytest.approx(deep, abs=1e-4)
        assert clashes.strength[k] == pytest.approx(it.strength(it.CLASH, deep), abs=1e-6)
    # one line per pair of residues: the worst of them
    residues = [tuple(moved.residue_of[[int(clashes.a[k]), int(clashes.b[k])]].tolist())
                for k in range(len(clashes))]  # fmt: skip
    assert len(set(residues)) == len(residues)
    assert "overlap" in it.describe(moved, clashes, 0) and "strength" not in it.describe(
        moved, clashes, 0
    )


def test_the_deeper_the_overlap_the_stronger_the_clash() -> None:
    assert it.strength(it.CLASH, it.CLASH_OVERLAP) == 0.0
    assert it.strength(it.CLASH, it.CLASH_FULL) == 1.0
    assert it.strength(it.CLASH, 2.0) == 1.0
    middle = (it.CLASH_OVERLAP + it.CLASH_FULL) / 2
    assert it.strength(it.CLASH, middle) == pytest.approx(0.5)


def test_what_is_never_a_clash(kinase) -> None:
    """A pair already drawn as a bond, a pair at a metal, and atoms close in the bond graph."""
    moved, query = _pushed(kinase, _ligand(kinase, "ATP"), 1.2)
    found = it.find(moved, query)
    clashes = found.subset(found.kind == it.CLASH)
    bonds = {(int(found.a[k]), int(found.b[k])) for k in range(len(found))
             if int(found.kind[k]) in (it.HBOND, it.SALT_BRIDGE, it.HALOGEN, it.METAL)}  # fmt: skip
    metal = np.isin(moved.element, list(it.METALS))
    for k in range(len(clashes)):
        a, b = int(clashes.a[k]), int(clashes.b[k])
        assert (a, b) not in bonds and not (metal[a] or metal[b])
        assert moved.residue_of[a] != moved.residue_of[b]
    close = it._within_bonds(moved, np.flatnonzero(query), it.CLASH_BONDS)
    assert all(int(clashes.b[k]) not in close[int(clashes.a[k])] for k in range(len(clashes)))


def test_a_polar_pair_is_allowed_to_come_closer(kinase) -> None:
    """A donor and an acceptor come nearer than their shells, so they are allowed
    :data:`CLASH_POLAR_ALLOWANCE` more overlap before it counts."""
    moved, query = _pushed(kinase, _ligand(kinase, "ATP"), 1.2)
    found = it.find(moved, query)
    clashes = found.subset(found.kind == it.CLASH)
    polar = np.isin(moved.element, (7, 8, 16))
    xyz = moved.xyz(0)
    for k in range(len(clashes)):
        a, b = int(clashes.a[k]), int(clashes.b[k])
        if polar[a] and polar[b]:
            radii = vdw_radii(moved.element[[a, b]])
            deep = float(radii.sum() - np.linalg.norm(xyz[a] - xyz[b]))
            assert deep >= it.CLASH_OVERLAP + it.CLASH_POLAR_ALLOWANCE


def test_hydrogens_clash_where_the_structure_places_them(nmr) -> None:
    found = it.find_in_protein(nmr, np.ones(nmr.n_atoms, bool))
    clashes = found.subset(found.kind == it.CLASH)
    assert len(clashes)
    assert (nmr.element[clashes.a] == 1).any() or (nmr.element[clashes.b] == 1).any()
