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
"""The family regions a document keeps: made from a search, saved, and still on their residues
after an edit."""

from __future__ import annotations

import json
from dataclasses import replace
from functools import cache

import numpy as np

from chemsuite.macromolecule.families import data, search
from chemsuite.macromolecule.structure import edit as edits
from chemsuite.macromolecule.workspace.regions import (
    FamilyRegions,
    Record,
    ident,
    records_from,
    residues_of,
    stale,
)

from .test_session import structure

FAMILIES = {f.key: f for f in data.families()}


@cache
def pka() -> tuple:
    s = structure("1atp.cif.gz")
    return s, tuple(records_from(s, "1ATP", search.search(s), FAMILIES))


def region(record: Record, key: str):
    return next(r for r in record.domains[0].regions if r.key == key)


def labels(s, residues) -> list[str]:
    return [f"{s.res_name[r]}{s.res_seq[r]}" for r in residues]


def test_a_search_gives_one_record_per_chain_with_a_domain() -> None:
    s, records = pka()
    (record,) = records  # chain I, the inhibitor peptide, has none
    assert (record.protein, record.chain, record.family) == ("1ATP", "E", "kinase")
    assert (record.title, record.numbering, record.version) == ("Protein kinase", "PKA", "1")
    assert labels(s, residues_of(s, region(record, "b3_lys"))) == ["LYS72"]
    assert labels(s, residues_of(s, region(record, "dfg"))) == ["ASP184", "PHE185", "GLY186"]
    assert region(record, "catalytic_loop").note == "YRDLKPEN for HRDxxxxN"


def test_a_domain_keeps_the_ca_of_each_residue_its_conformation_is_read_from() -> None:
    s, (record,) = pka()
    anchors = record.domains[0].anchors
    index = s.indices(np.array(list(anchors.values()), np.int64))
    assert dict(zip(anchors, labels(s, s.residue_of[index]), strict=True)) == {
        "x": "THR183", "asp": "ASP184", "phe": "PHE185", "lys": "LYS72", "glu": "GLU91",
        "glu4": "LEU95"}  # fmt: skip
    assert set(s.name[index]) == {"CA"}


def test_a_record_saved_before_conformations_still_opens() -> None:
    _, (record,) = pka()
    saved = record.to_json()
    for domain in saved["domains"]:
        del domain["anchors"]
    (opened,) = [Record.from_json(saved)]
    assert opened.domains[0].anchors == {}


def test_regions_stay_on_their_residues_after_an_edit_elsewhere() -> None:
    s, (record,) = pka()
    waters = s.res_name[s.residue_of] == "HOH"
    edited = edits.delete(s, waters)
    assert edited.n_atoms < s.n_atoms
    assert labels(edited, residues_of(edited, region(record, "gatekeeper"))) == ["MET120"]
    assert not stale(record, edited)


def test_a_chain_with_other_letters_or_gone_is_stale() -> None:
    s, (record,) = pka()
    assert not stale(record, s)
    assert stale(replace(record, letters=record.letters[:-1] + "W"), s)
    assert stale(replace(record, chain="Q"), s)


def test_records_and_their_paint_come_back_from_the_saved_document() -> None:
    _, records = pka()
    kept = FamilyRegions()
    kept.put("1ATP", records)
    kept.painted[ident("1ATP", "E", 0, "dfg")] = {101: 0xFF6E00, 102: 0x123456}
    saved = json.loads(json.dumps(kept.to_json({"1ATP"})))
    again = FamilyRegions()
    again.load(saved)
    assert list(again) == list(kept)
    assert again.painted == kept.painted
    assert kept.to_json({"OTHER"}) == []  # a protein that is gone is left out on saving


def test_damaged_records_are_left_out() -> None:
    _, (record,) = pka()
    good = record.to_json()
    bad_color = json.loads(json.dumps(good))
    bad_color["domains"][0]["regions"][0]["rgb"] = [300, 0, 0]
    kept = FamilyRegions()
    kept.load([good, bad_color, {"protein": "X"}, "nonsense", {**good, "chain": "Z"}])
    assert [r.chain for r in kept] == ["E", "Z"]


def test_put_replaces_a_proteins_records_and_says_so() -> None:
    _, records = pka()
    kept = FamilyRegions()
    heard = []
    kept.changed.connect(heard.append)
    kept.put("1ATP", records)
    kept.put("1ATP", [])
    assert not kept and heard == ["1ATP", "1ATP"]
    assert not kept.remove("1ATP")


def test_anchor_atoms_are_the_ca() -> None:
    s, (record,) = pka()
    index = s.indices(np.array(region(record, "hinge").uids))
    assert s.name[index].tolist() == ["CA", "CA", "CA"]


def test_the_workspace_saves_its_regions_and_reopens_with_them() -> None:
    from chemsuite.core.assets import AssetStore
    from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

    from .test_session import _add

    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store, deferred=False)
    before = workspace.revision
    workspace.family_regions.put("1ATP", pka()[1])
    assert workspace.revision > before
    saved = workspace.capture()
    assert saved["family_regions"][0]["chain"] == "E"
    again = MacromoleculeWorkspace(store, saved, deferred=False)
    assert list(again.family_regions) == list(workspace.family_regions)
    assert again.revision == 0


def test_a_session_file_renames_the_protein_of_its_records() -> None:
    from chemsuite.macromolecule.workspace.file import remap

    saved = {"family_regions": [r.to_json() for r in pka()[1]]}
    out = remap(saved, {"1ATP": "1ATP-2"})
    assert out["family_regions"][0]["protein"] == "1ATP-2"


def test_taking_a_session_file_replaces_or_adds_records() -> None:
    from chemsuite.core.assets import AssetStore
    from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

    from .test_session import _add

    store = AssetStore()
    _add(store)
    _add(store, "OTHER")
    first = MacromoleculeWorkspace(store, deferred=False)
    first.family_regions.put("1ATP", pka()[1])
    saved = first.capture()
    other = [replace(r, protein="OTHER") for r in pka()[1]]

    added = MacromoleculeWorkspace(store, deferred=False)
    added.family_regions.put("OTHER", other)
    added.take(saved, replace=False)
    assert sorted(r.protein for r in added.family_regions) == ["1ATP", "OTHER"]

    stood_in = MacromoleculeWorkspace(store, deferred=False)
    stood_in.family_regions.put("OTHER", other)
    stood_in.take(saved, replace=True)
    assert [r.protein for r in stood_in.family_regions] == ["1ATP"]


@cache
def adrb2() -> tuple:
    s = structure("2rh1.cif.gz")
    return s, tuple(records_from(s, "2RH1", search.search(s), FAMILIES))


def test_a_receptors_generic_labels_and_reference_are_saved() -> None:
    _, (record,) = adrb2()
    assert (record.title, record.numbering) == ("GPCR class A", "Ballesteros–Weinstein")
    assert record.reference == "human β2AR"
    assert region(record, "dry").labels == ("3.49", "3.50", "3.51")
    assert record.domains[0].anchors == {}  # no kinase conformation
    assert Record.from_json(json.loads(json.dumps(record.to_json()))) == record


def test_two_families_in_one_chain_are_two_records() -> None:
    (kinase,), (receptor,) = pka()[1], adrb2()[1]
    second = replace(receptor, protein="1ATP", chain="E", domains=tuple(
        replace(d, first=400, last=500) for d in receptor.domains))  # fmt: skip
    kept = FamilyRegions()
    kept.put("1ATP", [second, kinase])
    assert kept.in_chain("1ATP", "E") == (kinase, second)  # in the chain's order
    again = FamilyRegions()
    again.load(json.loads(json.dumps(kept.to_json({"1ATP"}))))
    assert again.in_chain("1ATP", "E") == (kinase, second)
    assert again.remove("1ATP") and not again
