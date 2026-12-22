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
"""Annotate search on the protein fixtures (docs/FAMILY_PLAN.md, F1)."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.families import data, generic, search
from chemsuite.macromolecule.families.model import RESIDUE, SEGMENT, ChainHit, DomainHit, RegionDef
from chemsuite.macromolecule.structure import sequence


def chain(hits: list[ChainHit], label: str) -> ChainHit:
    return next(h for h in hits if h.label == label)


def residues(structure, domain: DomainHit, key: str) -> list[str]:
    region = next(r for r in domain.regions if r.key == key)
    return [f"{structure.res_name[i]}{structure.res_seq[i]}" for i in region.residues]


def note(domain: DomainHit, key: str) -> str:
    return next(r.note for r in domain.regions if r.key == key)


def test_pka_is_a_kinase_with_its_landmarks(kinase) -> None:
    (domain,) = chain(search.search(kinase), "E").domains
    assert domain.family == "kinase"
    assert domain.evalue < 1e-50
    assert domain.identity == pytest.approx(1.0)
    assert residues(kinase, domain, "gly_loop") == ["GLY50", "THR51", "GLY52", "SER53",
                                                    "PHE54", "GLY55"]  # fmt: skip
    assert residues(kinase, domain, "b3_lys") == ["LYS72"]
    assert residues(kinase, domain, "ac_glu") == ["GLU91"]
    assert residues(kinase, domain, "gatekeeper") == ["MET120"]
    assert residues(kinase, domain, "hinge") == ["GLU121", "TYR122", "VAL123"]
    assert residues(kinase, domain, "dfg") == ["ASP184", "PHE185", "GLY186"]
    assert residues(kinase, domain, "ape") == ["ALA206", "PRO207", "GLU208"]
    assert len(residues(kinase, domain, "activation_loop")) == 22  # T187–E208, after DFG
    # PKA has YRD, not HRD: the motif informs, it never rejects
    assert note(domain, "catalytic_loop") == "YRDLKPEN for HRDxxxxN"
    assert note(domain, "dfg") == ""
    assert domain.flags == ()


def test_numbering_is_pkas_literature_numbering(kinase) -> None:
    hit = chain(search.search(kinase), "E")
    (domain,) = hit.domains
    numbered = [(hit.letters[k], int(n)) for k, n in enumerate(domain.numbering) if n >= 0]
    assert ("K", 72) in numbered and ("E", 91) in numbered and ("M", 120) in numbered


def test_the_inhibitor_peptide_is_not_a_kinase(kinase) -> None:
    assert chain(search.search(kinase), "I").domains == ()


@pytest.mark.parametrize("name", ["thrombin", "lysozyme", "crambin"])
def test_other_proteins_are_not_kinases(name, request) -> None:
    structure = request.getfixturevalue(name)
    assert all(not hit.domains for hit in search.search(structure, which=["kinase"]))


@pytest.mark.parametrize("name", ["lysozyme", "crambin"])
def test_proteins_of_no_family_have_none(name, request) -> None:
    structure = request.getfixturevalue(name)
    assert all(not hit.domains for hit in search.search(structure))


def test_a_cut_pocket_flags_what_is_not_modeled(egfr) -> None:
    (hit,) = search.search(egfr)
    (domain,) = hit.domains
    assert residues(egfr, domain, "b3_lys") == ["LYS745"]
    assert residues(egfr, domain, "ac_glu") == ["GLU762"]
    assert residues(egfr, domain, "gatekeeper") == ["MET790"]
    assert residues(egfr, domain, "dfg") == ["ASP855", "PHE856", "GLY857"]
    assert note(egfr_domain := domain, "activation_loop").startswith("not modeled: ")
    # EGFR's APE is ALE, and none of it is modeled in the cut pocket
    assert note(egfr_domain, "ape") == "ALE for APE; not modeled: 3"


def test_a_chain_with_two_domains_has_both_found() -> None:
    family = data.load("kinase")
    domain = family.reference[40:300]
    found = search.scan(domain + "GSGSGSGSGS" * 4 + domain, family)
    assert len(found) == 2
    starts = sorted(hit.first for _, hit in found)
    assert starts[0] < 40 and starts[1] > len(domain)
    for numbering, _ in found:
        assert 72 in numbering and 184 in numbering


def test_a_random_sequence_has_no_hit() -> None:
    rng = np.random.default_rng(0)
    letters = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=400))
    assert search.scan(letters, data.load("kinase")) == []


def test_search_stops_when_cancelled(kinase) -> None:
    assert search.search(kinase, cancel=lambda: True) == []


def test_search_runs_only_the_families_asked_for(kinase) -> None:
    hits = search.search(kinase, which=["no-such-family"])
    assert all(not hit.domains for hit in hits)


# -- class A GPCRs (F4) --------------------------------------------------------------------------
def test_a_gpcr_has_its_helices_and_microswitches(gpcr) -> None:
    (domain,) = chain(search.search(gpcr), "A").domains
    assert domain.family == "gpcr_a" and domain.evalue < 1e-30 and domain.flags == ()
    assert residues(gpcr, domain, "d250") == ["ASP79"]
    assert residues(gpcr, domain, "dry") == ["ASP130", "ARG131", "TYR132"]
    assert residues(gpcr, domain, "cwxp") == ["CYS285", "TRP286", "LEU287", "PRO288"]
    assert residues(gpcr, domain, "npxxy") == ["ASN322", "PRO323", "LEU324", "ILE325", "TYR326"]
    assert residues(gpcr, domain, "pif") == ["ILE121", "PRO211", "PHE282"]
    labels = {r.key: r.labels for r in domain.regions}
    assert labels["dry"] == ("3.49", "3.50", "3.51")
    assert set(labels["pif"]) == {"3.40", "5.50", "6.44"}
    assert labels["tm6"][-1] == "6.61" and not any(labels["ecl2"])


def test_a_fused_protein_is_in_no_region(gpcr) -> None:
    (domain,) = chain(search.search(gpcr), "A").domains
    colored = [i for r in domain.regions for i in r.residues]
    assert gpcr.res_seq[colored].max() < 1000  # T4 lysozyme is numbered 1002-1161
    assert note(domain, "icl3") == "a fused protein left out: 160"
    assert residues(gpcr, domain, "tm5")[-1].endswith("230")


def test_a_chain_numbered_through_has_nothing_fused(kinase, gpcr) -> None:
    for structure, count in ((kinase, 0), (gpcr, 160)):
        first = sequence.chain_sequences(structure)[0]
        assert search.fused_in(structure, first.residue_at).sum() == count


def test_helices_that_would_meet_share_what_lies_between() -> None:
    family = data.load("gpcr_a")
    x50 = [family.generic[name][0] for name in ("6", "7")]
    numbering = np.full(60, -1, np.int64)
    numbering[[10, 30]] = x50  # nineteen residues between, where their reaches want 33
    spans = generic.segments(numbering, family)
    assert spans["6"][2] + 1 == spans["7"][1]
    assert 10 < spans["6"][2] < 30
    cut = generic.segments(numbering, family, cuts=[14])
    assert cut["6"][2] == 13 and cut["7"][1] >= 14


# -- GPCR classes B and C (F7) ---------------------------------------------------------------------
def test_a_secretin_receptor_has_its_motifs_in_class_b_numbers(glp1r) -> None:
    (domain,) = chain(search.search(glp1r), "A").domains  # and is no class A receptor
    assert domain.family == "gpcr_b1" and domain.evalue < 1e-30 and domain.flags == ()
    assert residues(glp1r, domain, "hety") == ["HIS180", "GLU247", "THR353", "TYR402"]
    labels = {r.key: r.labels for r in domain.regions}
    assert labels["hety"] == ("2.50", "3.50", "6.42", "7.57")
    assert labels["pxxg"] == ("6.47", "6.48", "6.49", "6.50")
    assert note(domain, "pxxg") == "ALLA for PxxG"  # stabilized: P358A, G361A
    assert set(labels["h8"]) >= {"8.49", "8.50"}


def test_a_class_c_receptor_has_its_pocket_and_no_lysozyme(mglu5) -> None:
    (domain,) = chain(search.search(mglu5), "A").domains
    assert domain.family == "gpcr_c"
    pocket = next(r for r in domain.regions if r.key == "allosteric")
    assert len(pocket.residues) == 23 and "6.50" in pocket.labels
    # the file keeps UniProt's numbers, which are the reference's
    assert [int(n) for n in mglu5.res_seq[list(pocket.residues)]] == list(pocket.numbers)
    assert note(domain, "icl2").startswith("a fused protein left out: 161")
    colored = [i for r in domain.regions for i in r.residues]
    assert mglu5.res_seq[colored].max() < 1000


def test_a_frizzled_receptor_has_its_switch(fzd4) -> None:
    (domain,) = chain(search.search(fzd4), "A").domains  # and is no adhesion receptor
    assert domain.family == "gpcr_f" and domain.evalue < 1e-30
    assert residues(fzd4, domain, "switch") == ["LYS436", "TRP494"]
    assert next(r for r in domain.regions if r.key == "switch").labels == ("6.32", "7.55")
    assert note(domain, "switch") == "KW for RW"


def test_smoothened_has_its_ligand_pocket() -> None:
    family = data.load("gpcr_f")
    ((numbering, _),) = search.scan(family.reference, family)
    pocket = next(r for r in family.regions if r.key == "ligand")
    assert len(pocket.members) == 15
    assert all(numbering[n - 1] == n for n in pocket.members)
    labels = generic.labels(numbering, family)
    assert [labels[n - 1] for n in (473, 518)] == ["6.54", "7.38"]  # D473 and E518


def test_an_adhesion_receptor_is_told_from_a_secretin_one() -> None:
    classes = [data.load(key) for key in ("gpcr_a", "gpcr_b1", "gpcr_b2", "gpcr_c", "gpcr_f")]
    for family in classes:
        found = [(f, *one) for f in classes for one in search.scan(family.reference, f)]
        assert [f.key for f, _, _ in search.apart(found)] == [family.key]
    adhesion = classes[2]
    ((numbering, _),) = search.scan(adhesion.reference, adhesion)
    labels = generic.labels(numbering, adhesion)
    assert adhesion.reference[labels.index("6.53")] == "W"


# -- class C's Venus flytrap (F9) -----------------------------------------------------------------
def test_a_flytraps_pocket_is_where_glutamate_lies(flytrap) -> None:
    (domain,) = chain(search.search(flytrap), "A").domains
    assert domain.family == "vft" and domain.evalue < 1e-100
    pocket = next(r for r in domain.regions if r.key == "pocket")
    # the file keeps UniProt's numbers, which are the reference's
    assert [int(n) for n in flytrap.res_seq[list(pocket.residues)]] == list(pocket.numbers)
    assert {152, 173, 174, 175, 223, 305, 396} <= set(pocket.numbers)  # UniProt's own


def test_a_whole_class_c_receptor_has_a_flytrap_and_its_helices() -> None:
    letters = data.load("gpcr_c").reference  # full-length mGlu5
    found = [(f, *one) for f in data.families() for one in search.scan(letters, f)]
    kept = search.apart(found)
    assert sorted(f.key for f, _, _ in kept) == ["gpcr_c", "vft"]
    spans = {f.key: (hit.first, hit.last) for f, _, hit in kept}
    assert spans["vft"][1] < spans["gpcr_c"][0]


# -- Ras-like small GTPases (F10) ---------------------------------------------------------------
def test_kras_g12c_names_its_mutation_and_its_drugs_pocket(kras_g12c) -> None:
    (domain,) = chain(search.search(kras_g12c), "A").domains
    assert domain.family == "ras" and domain.evalue < 1e-50
    regions = {r.key: r for r in domain.regions}
    assert regions["g12"].note == "C for G"
    assert not regions["g13"].note and not regions["q61"].note
    assert [regions[k].found_motif for k in ("dxxg", "nkxd")] == ["DTAG", "NKSD"]  # C118S
    s = kras_g12c
    drug = [r for r in range(s.n_residues) if s.res_name[r] == "MOV"]
    at = s.xyz(0)[np.isin(s.residue_of, drug)]
    for r in regions["switch2_pocket"].residues:
        near = np.linalg.norm(s.xyz(0)[s.residue_of == r][:, None] - at[None], axis=2).min()
        assert near <= 5.0


def test_a_hotspots_letter_is_checked_only_near_the_reference() -> None:
    hotspot = RegionDef("g12", "Residue 12", RESIDUE, 12, 12, (0, 0, 0), "G", near=0.8)
    numbers, at = np.array([11, 12, 13]), np.arange(3)
    notes = [search._region(hotspot, numbers, "ASG", at, at, identity=i).note for i in (0.9, 0.5)]
    assert notes == ["S for G", ""]


def test_the_small_gtpases_ship_with_their_own_cutoff_and_hotspots() -> None:
    family = data.load("ras")
    assert family.threshold == 1e-15
    assert [r.near for r in family.regions if r.key in ("g12", "g13", "q61")] == [0.8] * 3


# -- several families in one chain ---------------------------------------------------------------
def _hit(first: int, last: int, evalue: float) -> search.Hit:
    return search.Hit(data.load("kinase").profiles[0], 0.0, evalue, first, last)


def test_the_better_of_two_families_over_one_stretch_is_kept() -> None:
    kinase, gpcr = data.load("kinase"), data.load("gpcr_a")
    none = np.zeros(0, np.int64)
    worse, better = (kinase, none, _hit(0, 100, 1e-6)), (gpcr, none, _hit(20, 120, 1e-9))
    beside = (kinase, none, _hit(115, 300, 1e-20))
    kept = search.apart([worse, better, beside])
    assert better in kept and beside in kept and worse not in kept


def test_a_chain_with_domains_of_two_families_has_both() -> None:
    kinase, gpcr = data.load("kinase"), data.load("gpcr_a")
    letters = gpcr.reference + kinase.reference
    found = [(f, *one) for f in (kinase, gpcr) for one in search.scan(letters, f)]
    assert {f.key for f, _, _ in search.apart(found)} == {"kinase", "gpcr_a"}


# -- nuclear receptors and proteases (F5, F6) ------------------------------------------------------
def test_thrombin_is_a_trypsin_like_protease_in_chymotrypsin_numbering(thrombin) -> None:
    (domain,) = chain(search.search(thrombin), "H").domains
    assert domain.family == "trypsin"
    assert residues(thrombin, domain, "triad") == ["HIS57", "ASP102", "SER195"]
    assert residues(thrombin, domain, "oxyanion") == ["GLY193"]
    assert residues(thrombin, domain, "s1_floor") == ["ASP189"]
    # thrombin's file is in chymotrypsin numbering itself, so the sites keep their numbers
    s1 = next(r for r in domain.regions if r.key == "s1")
    assert [int(n) for n in thrombin.res_seq[list(s1.residues)]] == list(s1.numbers)
    assert s1.numbers == (189, 190, 191, 192, 214, 215, 216, 226, 228)  # none filled in between
    assert note(domain, "triad") == ""


def test_a_nuclear_receptor_has_both_its_domains() -> None:
    families = [data.load("nr_lbd"), data.load("nr_dbd")]
    letters = families[0].reference  # full-length ERα
    found = search.apart([(f, *one) for f in families for one in search.scan(letters, f)])
    spans = {family.key: (hit.first, hit.last) for family, _, hit in found}
    assert set(spans) == {"nr_dbd", "nr_lbd"}
    assert spans["nr_dbd"][1] < spans["nr_lbd"][0]
    for family, numbering, _ in found:  # ERα's own numbers, on itself
        at = np.flatnonzero(numbering >= 0)
        assert (numbering[at] == at + 1).mean() > 0.97  # a loop's end may slip by one
        for region in family.regions:
            if region.kind != SEGMENT:
                assert all(numbering[n - 1] == n for n in region.numbers), region.key
    lbd = next(numbering for family, numbering, _ in found if family.key == "nr_lbd")
    assert {353, 394, 524, 540, 542, 545} <= set(lbd.tolist())  # the pocket and H12


@pytest.mark.parametrize("key", ["papain", "pepsin", "trypsin"])
def test_a_protease_is_numbered_as_the_literature_numbers_it(key) -> None:
    family = data.load(key)
    anchors = {"papain": {19: "Q", 25: "C", 159: "H", 175: "N"},
               "pepsin": {32: "D", 75: "Y", 215: "D"},
               "trypsin": {16: "I", 57: "H", 102: "D", 189: "S", 195: "S"}}[key]  # fmt: skip
    for number, letter in anchors.items():
        assert family.reference[number - family.offset] == letter
    ((numbering, _),) = search.scan("GS" * 30 + family.reference, family)  # a longer chain
    for number in anchors:
        assert numbering[60 + number - family.offset] == number or number == 16
