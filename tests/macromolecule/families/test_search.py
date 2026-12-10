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
"""Family Regions search on the protein fixtures (docs/FAMILY_PLAN.md, F1)."""

from __future__ import annotations

import pytest

from chemsuite.macromolecule.families import data, search
from chemsuite.macromolecule.families.model import ChainHit, DomainHit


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
    import numpy as np

    rng = np.random.default_rng(0)
    letters = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), size=400))
    assert search.scan(letters, data.load("kinase")) == []


def test_search_stops_when_cancelled(kinase) -> None:
    assert search.search(kinase, cancel=lambda: True) == []


def test_search_runs_only_the_families_asked_for(kinase) -> None:
    hits = search.search(kinase, which=["no-such-family"])
    assert all(not hit.domains for hit in hits)
