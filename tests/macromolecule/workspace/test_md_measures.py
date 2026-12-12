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

"""The measures a document keeps for its proteins' MD runs: kept, saved and read back."""

from __future__ import annotations

import pytest

from chemsuite.macromolecule.workspace.md_measures import (
    AVERAGE,
    CONTACTS,
    DISTANCE,
    OVERVIEW,
    RMSD,
    AtomSet,
    MdMeasures,
    Measure,
)
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

DIST = Measure("", "1CRN", DISTANCE, "Salt bridge", (AtomSet("resi 10"), AtomSet(uids=(4, 5))),
               {"cutoff": 4.0})  # fmt: skip


def test_measures_are_kept_in_order_with_keys_of_their_own() -> None:
    kept = MdMeasures()
    heard = []
    kept.changed.connect(heard.append)
    first = kept.add(DIST)
    second = kept.add(Measure(first.key, "1CRN", OVERVIEW, "Overview"))
    assert first.key and second.key != first.key and heard == [first.key, second.key]
    assert [m.key for m in kept.of("1CRN")] == [first.key, second.key] and not kept.of("2X")
    renamed = Measure(first.key, "1CRN", DISTANCE, "Lys–Asp", first.atoms, first.params)
    assert kept.put(renamed) and not kept.put(renamed)
    assert kept.get(first.key).name == "Lys–Asp"
    assert kept.remove(first.key) and not kept.remove(first.key) and len(kept) == 1


def test_a_measure_reads_back_as_it_was_saved() -> None:
    kept = MdMeasures()
    made = kept.add(DIST)
    loop = (AtomSet("resi 50-60"), AtomSet("name CA"))
    rmsd = kept.add(Measure("", "2X", RMSD, "Loop", loop, {"reference": AVERAGE}))
    again = MdMeasures()
    again.load(kept.to_json({"1CRN", "2X"}))
    assert list(again) == [made, rmsd]
    assert again.get(made.key).get("cutoff") == 4.0 and again.get(made.key).get("side") == "below"
    assert [m["key"] for m in kept.to_json({"1CRN"})] == [made.key]  # a protein gone: left out


def test_a_contacts_measure_keeps_its_kinds() -> None:
    sides = (AtomSet("ligand"), AtomSet("polymer"))
    made = Measure("m1", "1CRN", CONTACTS, "c", sides, {"kinds": "hbond,water", "color": True})
    again = Measure.from_json(made.to_json())
    assert again == made and again.get("per") == "residue"
    assert Measure("", "1CRN", CONTACTS, "c", sides).get("kinds") == "all"


@pytest.mark.parametrize(
    "saved",
    [
        None,
        {"key": "m1", "protein": "1CRN", "kind": "nope"},
        {"key": "m1", "protein": "1CRN", "kind": DISTANCE, "atoms": [{"text": "resi 1"}]},
        {"key": "m1", "protein": "1CRN", "kind": DISTANCE, "atoms": [{"text": ""}, {"uids": []}]},
        {"key": "m1", "protein": "1CRN", "kind": DISTANCE,
         "atoms": [{"text": "a"}, {"uids": [1.5]}]},
        {"key": "m1", "protein": "1CRN", "kind": RMSD, "atoms": [{"text": "a"}, {"text": "b"}],
         "params": {"reference": "yesterday"}},
        {"key": "m1", "protein": "1CRN", "kind": DISTANCE, "atoms": [{"text": "a"}, {"text": "b"}],
         "params": {"cutoff": -1}},
        {"key": "m1", "protein": "1CRN", "kind": CONTACTS, "atoms": [{"text": "a"}, {"text": "b"}],
         "params": {"kinds": "hbond,glue"}},
        {"key": "m1", "protein": "1CRN", "kind": CONTACTS, "atoms": [{"text": "a"}, {"text": "b"}],
         "params": {"kinds": ""}},
        {"key": "m1", "protein": "1CRN", "kind": "rg", "atoms": [{"text": "a"}],
         "params": {"weight": "heavy"}},
        {"key": "m1", "protein": "1CRN", "kind": "sasa", "atoms": [{"text": "a"}],
         "params": {"context": "vacuum"}},
        {"key": "m1", "protein": "1CRN", "kind": "ligand_torsions", "atoms": [{"text": "a"}]},
    ],
)  # fmt: skip
def test_a_damaged_measure_is_left_out(saved) -> None:
    kept = MdMeasures()
    kept.load([saved, DIST.to_json() | {"key": "m9"}])
    assert [m.key for m in kept] == ["m9"]


def test_t3s_measures_read_back() -> None:
    one = (AtomSet("polymer"),)
    for made in (
        Measure("m1", "1CRN", "rg", "r", one, {"weight": "none"}),
        Measure("m2", "1CRN", "sasa", "s", one, {"context": "alone", "color": True}),
        Measure("m3", "1CRN", "secondary", "ss", one, {"color": True}),
        Measure("m4", "1CRN", "torsions", "t", one),
        Measure("m5", "1CRN", "ligand_torsions", "lt", (), {"ligand": "A/ATP 1"}),
    ):
        assert Measure.from_json(made.to_json()) == made
    assert Measure("m2", "1CRN", "sasa", "s", one).get("context") == "complex"


def test_t4s_measures_read_back_and_a_pca_takes_one_to_ten_components() -> None:
    two = (AtomSet("name CA"), AtomSet("name CA"))
    for made in (
        Measure("m1", "1CRN", "pca", "p", two, {"components": 5, "weight": "mass", "color": True}),
        Measure("m2", "1CRN", "dccm", "d", two),
    ):
        assert Measure.from_json(made.to_json()) == made
    assert Measure("m1", "1CRN", "pca", "p", two).get("components") == 3
    for bad in (0, 11, 2.0, True, "3"):
        saved = Measure("m1", "1CRN", "pca", "p", two, {"components": bad}).to_json()
        with pytest.raises(ValueError, match="components"):
            Measure.from_json(saved)


def test_settings_a_kind_does_not_take_are_dropped() -> None:
    saved = DIST.to_json() | {"key": "m1", "params": {"cutoff": 3, "reference": AVERAGE}}
    assert Measure.from_json(saved).params == {"cutoff": 3.0}


def test_the_workspace_saves_and_reads_back_its_measures() -> None:
    class _Store:
        assets: dict = {}

    workspace = MacromoleculeWorkspace(_Store(), None)
    made = workspace.md_measures.add(DIST)
    assert workspace.revision > 0
    assert workspace.capture() is None  # its protein is not in the document
    _Store.assets = {"1CRN": None}
    saved = workspace.capture()
    assert saved["md_measures"] == [made.to_json()]
    again = MacromoleculeWorkspace(_Store(), saved)
    assert list(again.md_measures) == [made] and again.revision == 0


def test_a_set_read_on_every_frame_reads_back_and_only_where_it_may_be() -> None:
    from chemsuite.macromolecule.workspace.md_measures import COUNT, NEAREST, RESIDUES

    near = AtomSet("water and within 3.5 of ligand", dynamic=True)
    assert near.to_json() == {"text": "water and within 3.5 of ligand", "dynamic": True}
    assert AtomSet("name CA").to_json() == {"text": "name CA"}  # as older documents saved
    assert AtomSet.from_json({"text": "name CA"}).dynamic is False
    assert AtomSet.from_json({"uids": [1, 2], "dynamic": True}).dynamic is False  # by atom
    count = Measure("c1", "1CRN", COUNT, "Waters", (near,), {"count": RESIDUES})
    assert Measure.from_json(count.to_json()) == count
    closest = Measure("d1", "1CRN", DISTANCE, "d", (AtomSet("resi 1"), near), {"between": NEAREST})
    assert Measure.from_json(closest.to_json()) == closest
    assert Measure.from_json({**DIST.to_json(), "key": "d0"}).get("between") == "centroid"
    with pytest.raises(ValueError, match="every frame"):
        Measure.from_json({**count.to_json(), "atoms": [{"text": "water"}]})
    with pytest.raises(ValueError, match="not read on every frame"):
        Measure.from_json({"key": "r", "protein": "1CRN", "kind": RMSD, "atoms": [
            near.to_json(), {"text": "name CA"}]})  # fmt: skip
    with pytest.raises(ValueError):
        Measure.from_json({**count.to_json(), "params": {"count": "molecules"}})
