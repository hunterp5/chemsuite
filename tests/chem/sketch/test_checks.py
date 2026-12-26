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

"""Check Structure: each finding on a drawing made for it, its repair, and good drawings."""

from __future__ import annotations

import math
from dataclasses import replace

import pytest

from chemsuite.chem.sketch import checks, convert, edits, layout, library, reaction, stereo, valence
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.model import Order, Plus, Sketch, Stereo


def find(sketch: Sketch) -> list[checks.Finding]:
    return checks.find(sketch, valence.check(sketch), stereo.wedge_problems(sketch))


def texts(sketch: Sketch) -> list[str]:
    return [finding.text for finding in find(sketch)]


def clean(sketch: Sketch) -> Sketch:
    history = History(sketch)
    assert layout.clean(history.change("Clean")) == ""
    return history.sketch


def fixed(sketch: Sketch, finding: checks.Finding) -> Sketch:
    assert finding.fix is not None
    history = History(sketch)
    change = history.change("Fix")
    assert finding.fix(change) == ""
    history.commit(change)
    return history.sketch


def shifted(sketch: Sketch, aid: int, dx: float, dy: float) -> Sketch:
    atom = sketch.atoms[aid]
    sketch.atoms[aid] = atom.moved(atom.x + dx, atom.y + dy)
    return sketch


FINE = [
    "CC(=O)Oc1ccccc1C(=O)O", "C[C@H](N)C(=O)O", "C/C=C/C", "C1CC1", "CC#CC", "C=C=C", "CO.Cl.Cl",
    "[Na+].[Cl-]", "N->[Pt](Cl)(Cl)<-N", "C1C2CC3CC1CC(C2)C3",
]  # fmt: skip


@pytest.mark.parametrize("smiles", FINE + [entry.smiles for entry in library.TABLE])
def test_good_drawings_have_no_findings_but_open_stereo(smiles):
    found = texts(clean(convert.from_text(smiles)))
    assert [t for t in found if "configuration" not in t] == []
    if smiles in FINE:
        assert found == []


#: from the FDA set: Clean itself has to stretch bonds or cross atoms in these
@pytest.mark.parametrize("smiles", [
    "COC1=C[C@@H]2[C@@H]3Cc4ccc(OC)c(O)c4[C@]2(CCN3C)CC1=O",
    "C[N+]1(C)[C@@H]2C[C@@H](OC(=O)[C@H](CO)c3ccccc3)C[C@H]1[C@@H]1O[C@@H]12",
    "C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO",
])  # fmt: skip
def test_what_no_drawing_can_avoid_is_not_reported(smiles):
    found = " ".join(texts(clean(convert.from_text(smiles))))
    assert not any(word in found for word in ("unusually", "lies on", "almost", "overlap"))


def test_a_bad_valence_and_a_wedge_without_meaning():
    bad = convert.from_text("CC(C)(C)C")
    bid = min(bad.bonds)
    bad.bonds[bid] = replace(bad.bonds[bid], order=Order.DOUBLE)
    assert texts(bad)[0].startswith("C1: Too many bonds")
    idle = convert.from_text("CCO")
    bid = min(idle.bonds)
    idle.bonds[bid] = replace(idle.bonds[bid], stereo=Stereo.WEDGE)
    (only,) = find(idle)
    assert "defines nothing" in only.text and only.fix is None


def test_undefined_stereo_is_said_and_unknown_stereo_is_not():
    center = clean(convert.from_text("CC(N)C(=O)O"))
    (finding,) = find(center)
    assert finding.text == "C1: This stereocenter has no configuration." and finding.fix is None
    bid = center.bond_between(*finding.atoms, center.neighbors(finding.atoms[0])[0])
    bond = center.bonds[bid]
    if bond.begin != finding.atoms[0]:
        bond = bond.flipped()
    center.bonds[bid] = replace(bond, stereo=Stereo.EITHER)  # wavy: said to be unknown
    assert find(center) == []

    double = clean(convert.from_text("C/C=C/C"))
    first, second = sorted(double.atoms)[1:3]
    end = double.atoms[sorted(double.atoms)[0]]  # drawn straight, it is neither
    a, b = double.atoms[first], double.atoms[second]
    double.atoms[sorted(double.atoms)[0]] = end.moved(2 * a.x - b.x, 2 * a.y - b.y)
    assert "C1=C2: This double bond is neither E nor Z." in texts(double)


def test_overlapping_atoms_are_cleaned_apart():
    sketch = clean(convert.from_text("CCCCO"))
    first, last = min(sketch.atoms), max(sketch.atoms)
    at = sketch.atoms[last]
    sketch.atoms[first] = sketch.atoms[first].moved(at.x + 0.05, at.y)
    finding = next(f for f in find(sketch) if "overlap" in f.text)
    assert finding.text == "C0 and O4 overlap." and set(finding.atoms) == {first, last}
    after = fixed(sketch, finding)
    assert convert.to_smiles(after) == "CCCCO" and find(after) == []


def test_two_molecules_on_top_of_each_other_have_no_repair():
    sketch = clean(convert.from_text("CCO"))
    target = sketch.atoms[min(sketch.atoms)]
    edits.atom_on_canvas(History(sketch).change("Add"), (target.x + 0.1, target.y), "N")
    (finding,) = find(sketch)
    assert finding.text == "C0 and N3 of two molecules overlap." and finding.fix is None


def test_odd_lengths_and_angles_are_cleaned():
    long = clean(convert.from_text("CCCCCO"))
    shifted(long, max(long.atoms), 1.0, 0.0)
    finding = next(f for f in find(long) if "long or short" in f.text)
    assert finding.text.startswith("The bond C4–O5")
    assert find(fixed(long, finding)) == []

    narrow = clean(convert.from_text("CC(C)O"))
    ids = sorted(narrow.atoms)
    here, near = narrow.atoms[ids[1]], narrow.atoms[ids[0]]
    turn = math.radians(15)
    dx, dy = near.x - here.x, near.y - here.y
    narrow.atoms[ids[2]] = narrow.atoms[ids[2]].moved(
        here.x + dx * math.cos(turn) - dy * math.sin(turn),
        here.y + dx * math.sin(turn) + dy * math.cos(turn),
    )
    finding = next(f for f in find(narrow) if "on top" in f.text)
    assert finding.atoms == (ids[1],) and find(fixed(narrow, finding)) == []


def test_a_carbon_in_a_straight_line_and_an_atom_on_a_bond():
    straight = clean(convert.from_text("CCO"))
    for i, aid in enumerate(sorted(straight.atoms)):
        straight.atoms[aid] = straight.atoms[aid].moved(float(i), 0.0)
    (finding,) = find(straight)
    assert finding.text.startswith("C1: This carbon cannot be seen")
    assert find(fixed(straight, finding)) == []

    crossed = clean(convert.from_text("CCCCO"))
    ids = sorted(crossed.atoms)
    a, b = crossed.atoms[ids[0]], crossed.atoms[ids[1]]
    crossed.atoms[ids[4]] = crossed.atoms[ids[4]].moved((a.x + b.x) / 2, (a.y + b.y) / 2)
    finding = next(f for f in find(crossed) if "lies on" in f.text)
    assert finding.text == "O4 lies on the bond C0–C1." and find(fixed(crossed, finding)) == []


def test_a_stray_carbon_is_erased_and_methane_with_a_label_is_not():
    sketch = clean(convert.from_text("CCO"))
    edits.atom_on_canvas(History(sketch).change("Add"), (8.0, 0.0), "C")
    (finding,) = find(sketch)
    assert finding.verb == "Erase"
    assert convert.to_smiles(fixed(sketch, finding)) == "CCO"
    assert find(convert.from_text("[13CH4]")) == []


def test_the_same_molecule_twice():
    sketch = clean(convert.from_text("c1ccccc1CCN.c1ccccc1CCN"))
    assert texts(sketch) == ["The same molecule is drawn 2 times."]
    assert texts(clean(convert.from_text("NCCN.CC(=O)O.CC(=O)O"))) == []  # a diacetate


def test_charges_and_radicals():
    assert texts(convert.from_text("CC[NH3+]")) == ["The charges do not balance: +1 in all."]
    assert texts(convert.from_text("CC(=O)[O-]")) == ["The charges do not balance: −1 in all."]
    assert any("1 unpaired electron." in t for t in texts(convert.from_text("C[CH2]")))


def test_map_numbers_out_of_place():
    alone = clean(convert.from_text("[CH3:1][OH:2]"))
    (finding,) = find(alone)
    after = fixed(alone, finding)
    assert reaction.mapped_atoms(after) == {} and convert.to_smiles(after) == "CO"

    sketch = reaction.from_text("[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=O")
    (finding,) = find(sketch)
    assert finding.text == "Map number on one side of the reaction only."
    assert sorted(reaction.mapped_atoms(fixed(sketch, finding))) == [1, 2]


def test_reactions_that_cannot_be_read():
    plus = convert.from_text("CCO")
    plus.pluses[plus.new_id()] = Plus(3.0, 0.0)
    assert texts(plus) == ["The drawing has no reaction arrow."]
    assert texts(reaction.from_text("CCO>>")) == ["The reaction has no products."]
    assert find(reaction.from_text("CCO.CC(=O)O>[H+]>CCOC(C)=O")) == []
    assert find(Sketch()) == []
