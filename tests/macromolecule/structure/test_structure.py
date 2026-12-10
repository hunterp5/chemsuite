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
"""Structures: reading, classifying, bonding, secondary structure, sequences and storage."""

from __future__ import annotations

from dataclasses import fields

import gemmi
import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from chemsuite.macromolecule.prepare import pipeline, repair
from chemsuite.macromolecule.structure import io, secondary, store
from chemsuite.macromolecule.structure.model import (
    ADDITIVE,
    AMINO,
    HELIX,
    ION,
    LIGAND,
    STRAND,
    WATER,
    Structure,
    empty,
)
from chemsuite.macromolecule.structure.sequence import chain_sequences, one_letter

from ..conftest import DATA, load


def residue(s: Structure, label: str) -> int:
    return next(r for r in range(s.n_residues) if s.residue_label(r) == label)


# reading


@pytest.mark.parametrize(
    "name",
    [
        "1crn.pdb.gz",
        "1crn.cif.gz",
        "3htb.cif.gz",
        "1atp.cif.gz",
        "1ppb.cif.gz",
        "5gnk_pocket.cif.gz",
    ],
)
def test_atoms_residues_and_chains_match_gemmi(name: str) -> None:
    s = load(name)
    model = gemmi.read_structure(str(DATA / name))[0]
    assert s.n_atoms == model.count_atom_sites()
    assert s.n_residues == sum(len(chain) for chain in model)
    assert list(s.chain_name) == [chain.name for chain in model]
    first = model[0][0][0]
    assert s.name[0] == first.name
    assert np.allclose(s.coords[0, 0], first.pos.tolist(), atol=1e-4)


def test_pdb_and_mmcif_give_the_same_structure() -> None:
    pdb, cif = load("1crn.pdb.gz"), load("1crn.cif.gz")
    assert np.array_equal(pdb.name, cif.name)
    assert np.allclose(pdb.coords, cif.coords)
    assert np.array_equal(pdb.bonds, cif.bonds)
    assert np.array_equal(pdb.ss, cif.ss)
    assert np.array_equal(pdb.seqres, cif.seqres)


def test_long_chain_names_stay_apart() -> None:
    st = gemmi.read_structure(str(DATA / "1crn.cif.gz"))
    copy = st[0][0].clone()
    st[0][0].name, copy.name = "AA-10", "AA-11"  # an assembly's tenth and eleventh copies
    st[0].add_chain(copy)
    st.setup_entities()
    s = io.from_gemmi(st)
    assert list(s.chain_name) == ["AA-10", "AA-11"]
    assert store.unpack(s.to_bytes()).chain_name.tolist() == ["AA-10", "AA-11"]


def test_segments_tell_chains_apart(tmp_path) -> None:
    from .test_select import segmented

    s = segmented(tmp_path / "md.pdb")
    assert list(s.chain_name) == ["", ""] and list(s.chain_segment) == ["PROA", "PROB"]
    assert s.n_residues == 92 and s.n_models == 2
    assert np.allclose(s.coords[1] - s.coords[0], [1, 0, 0])  # every model in the same order
    assert s.residue_label(46) == "PROB/THR 1"
    disulfides = [(s.residue_label(int(s.residue_of[a])), s.residue_label(int(s.residue_of[b])))
                  for a, b in s.bonds if s.name[a] == s.name[b] == "SG"]  # fmt: skip
    assert len(disulfides) == 6
    assert all(a.split("/")[0] == b.split("/")[0] for a, b in disulfides)  # each in its segment
    back = io.parse(io.to_text(s, io.PDB), io.PDB)
    assert list(back.chain_segment) == ["PROA", "PROB"] and back.n_residues == 92
    _, renamed = io.to_text_many([(s, None), (load("1crn.pdb.gz"), None)], io.PDB)
    assert renamed == {}  # the blank chains differ by segment; crambin's A is free


def test_structures_stored_before_segments_open(kinase: Structure) -> None:
    import io as bytes_io

    with np.load(bytes_io.BytesIO(kinase.to_bytes())) as npz:
        arrays = {key: npz[key] for key in npz.files if key != "chain_segment"}
    old = bytes_io.BytesIO()
    np.savez(old, **arrays)
    back = store.unpack(old.getvalue())
    assert list(back.chain_segment) == ["", ""] and list(back.chain_name) == ["E", "I"]


def test_metadata_is_read(lysozyme: Structure) -> None:
    assert lysozyme.meta["id"] == "3HTB"
    assert lysozyme.meta["method"] == "X-RAY DIFFRACTION"
    assert lysozyme.meta["resolution"] == "1.81"
    assert "T4 lysozyme" in lysozyme.meta["title"]
    # the unit cell, so a density map's can be checked against it
    assert lysozyme.meta["cell"] == "59.95 59.95 96.61 90 90 120"
    assert lysozyme.meta["spacegroup"] == "P 32 2 1"


def test_a_structure_without_a_crystal_keeps_no_cell(nmr: Structure) -> None:
    assert "cell" not in nmr.meta and "spacegroup" not in nmr.meta


def test_nmr_models_share_one_set_of_atoms(nmr: Structure) -> None:
    assert nmr.n_models == 2
    assert nmr.coords.shape == (2, nmr.n_atoms, 3)
    assert not np.allclose(nmr.coords[0], nmr.coords[1])
    assert (nmr.element == 1).sum() > 500  # NMR models have their hydrogens


def test_insertion_codes_are_kept(thrombin: Structure) -> None:
    codes = {thrombin.residue_label(r) for r in np.flatnonzero(thrombin.icode != "")}
    assert len(codes) == 49
    assert "L/THR 1H" in codes


def test_a_file_without_atoms_is_refused(tmp_path) -> None:
    path = tmp_path / "empty.pdb"
    path.write_text("HEADER    NOTHING\nEND\n")
    with pytest.raises(io.ProteinFileError):
        io.read(path)


def test_a_file_that_is_not_a_structure_is_refused(tmp_path) -> None:
    path = tmp_path / "junk.cif"
    path.write_text("data_x\nloop_\n_a.b\n'unterminated\n")
    with pytest.raises(io.ProteinFileError):
        io.read(path)


# kinds


def test_residues_are_sorted_into_kinds(lysozyme: Structure, kinase: Structure) -> None:
    kinds = dict(zip(*np.unique(lysozyme.res_kind, return_counts=True), strict=True))
    assert kinds == {AMINO: 163, LIGAND: 1, WATER: 220, ADDITIVE: 3}
    assert lysozyme.res_name[lysozyme.res_kind == LIGAND].tolist() == ["JZ4"]
    assert kinase.res_name[kinase.res_kind == ION].tolist() == ["MN", "MN"]
    assert kinase.res_name[kinase.res_kind == LIGAND].tolist() == ["ATP"]
    # phosphorylated residues stay in the protein
    assert kinase.res_kind[residue(kinase, "E/TPO 197")] == AMINO


# alternate locations


def test_all_alternate_locations_are_kept_and_one_is_shown(lysozyme: Structure) -> None:
    assert (lysozyme.altloc != "").sum() == 128
    shown = lysozyme.active()
    # one location per atom name in each residue
    for r in lysozyme.default_altlocs:
        span = lysozyme.atoms_of(r)
        names = lysozyme.name[span][shown[span]]
        assert len(names) == len(set(names.tolist()))
    r = next(iter(lysozyme.default_altlocs))
    other = "B" if lysozyme.default_altlocs[r] == "A" else "A"
    switched = lysozyme.active({r: other})
    span = lysozyme.atoms_of(r)
    assert set(lysozyme.altloc[span][switched[span]]) <= {"", other}


def _shown(s: Structure, active: np.ndarray, number: int) -> list[str]:
    """The names of the residues numbered *number* with any atom shown."""
    residues = np.flatnonzero(s.res_seq == number)
    return [str(s.res_name[r]) for r in residues if active[s.atoms_of(int(r))].any()]


def test_two_residues_at_one_place_show_one_at_a_time() -> None:
    """1EJG models PRO and SER at 22 and LEU and ILE at 25 (microheterogeneity): one letter
    for the place shows one residue, as ChimeraX does, never one of each overlapping."""
    s = load("1ejg_microhet.cif.gz")
    pro, ser = (int(r) for r in np.flatnonzero(s.res_seq == 22))
    assert s.altloc_group[ser] == pro and s.altloc_members(ser).tolist() == [pro, ser]
    assert s.default_altlocs[pro] == s.default_altlocs[ser] == "A"
    shown = s.active()
    assert _shown(s, shown, 22) == ["PRO"] and _shown(s, shown, 25) == ["LEU"]
    for picked in (pro, ser):  # a pick on either residue holds for the place
        switched = s.active({picked: "B"})
        assert _shown(s, switched, 22) == ["SER"]  # PRO's single-location atoms go too
        assert _shown(s, switched, 25) == ["LEU"]
    one = repair.one_location(s, {ser: "C"})
    assert one.n_residues == 10 and one.res_name[one.res_seq == 22].tolist() == ["SER"]
    assert pipeline.default_altlocs(s, pipeline.FIRST)[ser] == "A"


# bonds


@pytest.mark.parametrize(
    "name",
    [
        "1crn.cif.gz",
        "3htb.cif.gz",
        "1atp.cif.gz",
        "1ppb.cif.gz",
        "1d3z_2models.cif.gz",
        "5gnk_pocket.cif.gz",
    ],  # fmt: skip
)
def test_every_atom_but_waters_and_ions_is_bonded_with_sensible_lengths(name: str) -> None:
    s = load(name)
    degree = np.bincount(s.bonds.ravel(), minlength=s.n_atoms)
    alone = (degree == 0) & ~np.isin(s.atom_kind, (WATER, ION))
    assert not alone.any(), [s.atom_label(i) for i in np.flatnonzero(alone)]
    length = np.linalg.norm(s.coords[0][s.bonds[:, 0]] - s.coords[0][s.bonds[:, 1]], axis=1)
    assert length.min() > 0.9 and length.max() < 2.1
    assert (s.bonds[:, 0] < s.bonds[:, 1]).all()
    assert degree.max() <= 4 + (s.element == 15).any() + (s.element == 16).any() * 2


def test_bonds_are_never_between_alternate_locations(lysozyme: Structure) -> None:
    a, b = lysozyme.altloc[lysozyme.bonds[:, 0]], lysozyme.altloc[lysozyme.bonds[:, 1]]
    assert not ((a != "") & (b != "") & (a != b)).any()


def test_disulfides_and_covalent_ligands_are_bonded(crambin: Structure, thrombin) -> None:
    labels = {(crambin.atom_label(a), crambin.atom_label(b)) for a, b in crambin.bonds}
    assert ("A/CYS 3/SG", "A/CYS 40/SG") in labels
    assert ("A/CYS 16/SG", "A/CYS 26/SG") in labels
    ppack = residue(thrombin, "H/0G6 1")
    span = thrombin.atoms_of(ppack)
    inside = (thrombin.bonds >= span.start) & (thrombin.bonds < span.stop)
    out = thrombin.bonds[inside.any(axis=1) & ~inside.all(axis=1)]
    links = {tuple(sorted(thrombin.atom_label(i) for i in pair)) for pair in out}
    assert links == {("H/0G6 1/C3", "H/HIS 57/NE2"), ("H/0G6 1/C2", "H/SER 195/OG")}


def test_a_covalent_warhead_is_bonded_to_its_cysteine(egfr: Structure) -> None:
    ligand = residue(egfr, "A/80U 1001")
    span = egfr.atoms_of(ligand)
    inside = (egfr.bonds >= span.start) & (egfr.bonds < span.stop)
    out = egfr.bonds[inside.any(axis=1) & ~inside.all(axis=1)]
    assert {tuple(sorted(egfr.atom_label(i) for i in pair)) for pair in out} == {
        ("A/80U 1001/CAO", "A/CYS 797/SG")
    }


def test_peptide_bonds_join_neighbours_only(crambin: Structure) -> None:
    peptide = [(a, b) for a, b in crambin.bonds
               if crambin.name[a] == "C" and crambin.name[b] == "N"]  # fmt: skip
    assert len(peptide) == crambin.n_residues - 1
    assert all(crambin.residue_of[b] == crambin.residue_of[a] + 1 for a, b in peptide)


def test_template_bonds_have_orders(crambin: Structure) -> None:
    phe = residue(crambin, "A/PHE 13")
    span = crambin.atoms_of(phe)
    inside = ((crambin.bonds >= span.start) & (crambin.bonds < span.stop)).all(axis=1)
    orders = sorted(crambin.order[inside].tolist())
    assert orders.count(4) == 6  # the aromatic ring
    assert orders.count(2) == 1  # C=O


# secondary structure


def test_secondary_structure_comes_from_the_file(crambin: Structure) -> None:
    assert (crambin.ss == HELIX).sum() == 21
    assert (crambin.ss == STRAND).sum() == 8


@pytest.mark.parametrize(("name", "agreement"), [("1crn.cif.gz", 0.9), ("1atp.cif.gz", 0.9),
                                                  ("1ppb.cif.gz", 0.75)])  # fmt: skip
def test_assigned_secondary_structure_agrees_with_the_file(name: str, agreement: float) -> None:
    s = load(name)
    amino = s.res_kind == AMINO
    assigned = secondary.assign(s)
    assert (assigned[amino] == s.ss[amino]).mean() >= agreement
    assert (assigned[~amino] == 0).all()


def test_a_pdb_file_without_records_gets_its_secondary_structure_assigned(tmp_path) -> None:
    text = io.to_text(load("1atp.cif.gz"), io.PDB)
    lines = [line for line in text.splitlines() if not line.startswith(("HELIX", "SHEET"))]
    s = io.parse("\n".join(lines) + "\n", io.PDB)
    assert (s.ss == HELIX).sum() > 100 and (s.ss == STRAND).sum() > 30


# sequences


def test_sequences_follow_seqres_with_gaps_for_missing_residues(kinase: Structure) -> None:
    chains = chain_sequences(kinase)
    assert [kinase.chain_name[c.chain] for c in chains] == ["E", "I"]
    enzyme = chains[0]
    assert len(enzyme.names) == 350
    assert enzyme.letters.startswith("GNAAAAKKGSEQESVKEFLAKAKEDFLKKWE")
    assert (~enzyme.modelled).sum() == 350 - 336  # the unmodelled N-terminus
    modelled = enzyme.residue_at[enzyme.modelled]
    assert (np.diff(modelled) > 0).all()
    assert kinase.res_name[modelled[0]] == enzyme.names[enzyme.modelled][0]


def test_modified_residues_have_their_parents_letter() -> None:
    assert [one_letter(n) for n in ("SEP", "TPO", "MSE", "HIS", "JZ4")] == list("STMHX")


# storage


def test_a_stored_structure_comes_back_exactly(kinase: Structure) -> None:
    back = store.unpack(kinase.to_bytes())
    _assert_same(back, kinase)


def test_stored_payload_is_not_a_pickle_and_bad_bytes_are_refused() -> None:
    with pytest.raises(store.StoreError):
        store.unpack(b"not a structure")
    with pytest.raises(store.StoreError):
        store.unpack(b"\x80\x04K\x01.")  # a pickled 1


def test_older_formats_are_read_and_newer_ones_refused(kinase: Structure, monkeypatch) -> None:
    """A newer chemsuite still opens documents from an older one."""
    old = kinase.to_bytes()
    monkeypatch.setattr(store, "FORMAT", store.FORMAT + 1)
    _assert_same(store.unpack(old), kinase)
    newer = kinase.to_bytes()
    monkeypatch.undo()
    with pytest.raises(store.StoreError, match="newer"):
        store.unpack(newer)


def test_an_empty_structure_round_trips() -> None:
    back = store.unpack(empty().to_bytes())
    assert back.n_atoms == 0 and back.n_residues == 0


@settings(max_examples=25, deadline=None)
@given(st.lists(st.booleans(), min_size=1, max_size=40), st.integers(0, 2**31))
def test_any_subset_round_trips_with_its_uids(pattern: list[bool], seed: int) -> None:
    s = load("3htb.cif.gz")
    keep = np.resize(np.array(pattern), s.n_atoms)
    keep[np.random.default_rng(seed).integers(0, s.n_atoms)] = True
    part = s.subset(keep)
    assert np.array_equal(part.uid, s.uid[keep])
    assert part.n_residues == len(np.unique(s.residue_of[keep]))
    _assert_same(store.unpack(part.to_bytes()), part)


def test_a_subset_keeps_the_bonds_between_kept_atoms(crambin: Structure) -> None:
    keep = crambin.res_kind == AMINO
    keep = keep[crambin.residue_of] & (crambin.residue_of < 10)
    part = crambin.subset(keep)
    old = {tuple(crambin.uid[p]) for p in crambin.bonds if keep[p].all()}
    assert {tuple(part.uid[p]) for p in part.bonds} == old


def test_written_files_read_back_the_same(kinase: Structure, tmp_path) -> None:
    for suffix in (".cif", ".pdb"):
        path = tmp_path / f"out{suffix}"
        io.write(kinase, path)
        back = io.read(path)
        assert np.array_equal(back.name, kinase.name)
        assert np.allclose(back.coords, kinase.coords, atol=1e-3)
        assert np.array_equal(back.res_kind, kinase.res_kind)
        assert np.array_equal(back.bonds, kinase.bonds)


def test_an_interrupted_save_leaves_the_old_file(kinase: Structure, tmp_path, monkeypatch) -> None:
    path = tmp_path / "out.cif"
    path.write_text("the old file")

    def broken(_source, _target):
        raise OSError("disk full")

    monkeypatch.setattr(io.os, "replace", broken)
    with pytest.raises(OSError):
        io.write(kinase, path)
    assert path.read_text() == "the old file" and list(tmp_path.iterdir()) == [path]


def test_several_proteins_make_one_file(kinase: Structure, lysozyme: Structure) -> None:
    protein = kinase.res_kind[kinase.residue_of] == AMINO
    for fmt in (io.PDB, io.MMCIF):
        text, renamed = io.to_text_many([(kinase, None), (lysozyme, None), (kinase, protein)], fmt)
        assert renamed == {(2, "E"): "B", (2, "I"): "C"}  # A is lysozyme's
        back = io.parse(text, fmt)
        assert back.n_atoms == kinase.n_atoms + lysozyme.n_atoms + int(protein.sum())
        assert list(back.chain_name) == ["E", "I", "A", "B", "C"]
        assert text.count("data_") == (fmt == io.MMCIF)  # one file, not three pasted together
    alone, renamed = io.to_text_many([(kinase, None)], io.MMCIF)
    assert alone == io.to_text(kinase, io.MMCIF) and not renamed


def _assert_same(a: Structure, b: Structure) -> None:
    for f in fields(Structure):
        mine, theirs = a.__dict__[f.name], b.__dict__[f.name]
        if isinstance(theirs, np.ndarray):
            assert mine.dtype == theirs.dtype, f.name
            assert np.array_equal(mine, theirs), f.name
        else:
            assert mine == theirs, f.name


def test_an_em_entry_names_its_map() -> None:
    """The EMDB map an EM model was built into, from its related entries (for Fetch Map…)."""
    import gemmi

    from chemsuite.macromolecule.structure import io as protein_io

    block = gemmi.cif.read_string(
        "data_X\nloop_\n_pdbx_database_related.db_name\n_pdbx_database_related.db_id\n"
        "_pdbx_database_related.content_type\nPDB 1ABC unspecified\n"
        "EMDB EMD-1111 'other EM volume'\nEMDB emd-2222 'associated EM volume'\n"
    )[0]
    assert protein_io._emdb(block) == "EMD-2222"
    assert protein_io._emdb(gemmi.cif.read_string("data_X\n_a.b 1\n")[0]) == ""
