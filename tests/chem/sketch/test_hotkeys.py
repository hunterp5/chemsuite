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

"""What each hotkey adds, by the kind of atom or bond it is pressed over."""

from __future__ import annotations

import math

import pytest
from rdkit import Chem

from chemsuite.chem.sketch import convert, hotkeys
from chemsuite.chem.sketch.abbrev import set_label
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.model import Atom, Order, Sketch, Stereo

#: a chain end, a CH2, an aromatic CH and a heteroatom: SMILES, and the atom's index
PLACES = {"end": ("CCC", 0), "middle": ("CCCCC", 2), "ring": ("c1ccccc1", 0), "OH": ("CCO", 2),
          "vinyl": ("C=CC", 0), "alkyne": ("C#CC", 0)}  # fmt: skip


def press(sketch: Sketch, keys: str, atom: int) -> tuple[Sketch, int]:
    history = History(sketch)
    for key in keys:
        change = history.change(key)
        atom = hotkeys.ATOM_KEYS[key].action(change, atom)
        history.commit(change)
    return history.sketch, atom


def typed(place: str, keys: str) -> str:
    smiles, index = PLACES[place]
    sketch = convert.from_text(smiles)
    return convert.to_smiles(press(sketch, keys, sorted(sketch.atoms)[index])[0])


@pytest.mark.parametrize(
    ("key", "end", "middle", "ring", "hetero"),
    [
        ("1", "CCCC", "CCC(C)CC", "Cc1ccccc1", "CCOC"),
        ("0", "CCCC", "CCC(C)CC", "Cc1ccccc1", "CCOC"),
        ("4", "CCCC", "CCC(C)CC", "CCc1ccccc1", "CCOC"),
        ("5", "CCCC", "CCC(C)CC", "CCc1ccccc1", "CCOC"),
        ("2", "CCC(C)=O", "CCC(=O)CC", "CC(=O)c1ccccc1", "CCOC(C)=O"),
        ("k", "CCS(C)(=O)=O", "CCS(=O)(=O)CC", "CS(=O)(=O)c1ccccc1", "CCOS(C)(=O)=O"),
        ("8", "C=CCC", "C=C(CC)CC", "C=Cc1ccccc1", "CCOC=C"),
        ("z", "C#CCC", "C#CC(CC)CC", "C#Cc1ccccc1", "CCOC#C"),
        ("9", "CCC(C)C", "CCC(C)(C)CC", "CC(C)c1ccccc1", "CCOC(C)C"),
        ("K", "CCC(C)(C)C", "CCC(CC)C(C)(C)C", "CC(C)(C)c1ccccc1", "CCOC(C)(C)C"),
        ("3", "CCc1ccccc1", "CCC(CC)c1ccccc1", "c1ccc(-c2ccccc2)cc1", "CCOc1ccccc1"),
        ("6", "CCC1CCCCC1", "CCC1(CC)CCCCC1", "C1CCCCC1c1ccccc1", "CCOC1CCCCC1"),
        ("7", "CCC1CCCC1", "CCC1(CC)CCCC1", "C1CCCC1c1ccccc1", "CCOC1CCCC1"),
        ("u", "CCC1CCC1", "CCC1(CC)CCC1", "C1CCC1c1ccccc1", "CCOC1CCC1"),
        ("v", "CCC1CC1", "CCC1(CC)CC1", "C1CC1c1ccccc1", "CCOC1CC1"),
        ("F", "CCC(F)(F)F", "CCC(CC)C(F)(F)F", "FC(F)(F)c1ccccc1", "CCC(F)(F)F"),
        ("N", "CC[N+](=O)[O-]", "CCC(CC)[N+](=O)[O-]", "O=[N+]([O-])c1ccccc1", None),
        ("Z", "CCN=[N+]=[N-]", None, "[N-]=[N+]=Nc1ccccc1", None),
        ("M", "CC[Mg]Br", None, "Br[Mg]c1ccccc1", None),
    ],
)
def test_what_a_key_adds(key, end, middle, ring, hetero):
    wanted = {"end": end, "middle": middle, "ring": ring, "OH": hetero}
    for place, smiles in wanted.items():
        if smiles is not None:
            assert typed(place, key) == Chem.CanonSmiles(smiles), place


@pytest.mark.parametrize("key", hotkeys.ELEMENTS, ids=lambda k: k.title)
def test_an_element_key_changes_only_the_atom(key):
    for letter in key.keys:
        sketch = convert.from_text("CC")
        before, atom = len(sketch.atoms), min(sketch.atoms)
        sketch, after = press(sketch, letter, atom)
        assert after == atom and len(sketch.atoms) == before


@pytest.mark.parametrize("key", [k for t in (hotkeys.LABELS, hotkeys.GROUPS) for k in t],
                         ids=lambda k: k.title)  # fmt: skip
@pytest.mark.parametrize("place", ["end", "middle", "ring", "vinyl", "alkyne"])
def test_every_group_is_valid_and_lies_on_nothing(key, place):
    smiles, index = PLACES[place]
    sketch = convert.from_text(smiles)
    sketch, end = press(sketch, key.keys[0], sorted(sketch.atoms)[index])
    convert.to_rdkit(sketch)  # raises on a wrong valence
    hidden = sketch.hidden_atoms()
    seen = [a.pos for i, a in sketch.atoms.items() if i not in hidden]
    assert all(math.dist(p, q) > 0.3 for i, p in enumerate(seen) for q in seen[i + 1 :])
    assert end in sketch.atoms and end not in hidden


def test_typing_on_at_the_end_of_what_was_added():
    assert typed("end", "2n13") == Chem.CanonSmiles("CCC(=O)Nc1ccccc1")
    assert typed("ring", "3") != typed("ring", "33")  # the second ring is across the first
    assert typed("ring", "33") == Chem.CanonSmiles("c1ccc(cc1)-c1ccc(cc1)-c1ccccc1")


def test_zero_five_times_on_a_bond_closes_a_six_ring_and_one_never_does():
    sketch = convert.from_text("CC")
    assert convert.to_smiles(press(sketch.copy(), "00000", max(sketch.atoms))[0]) == "C1CCCCC1"
    assert convert.to_smiles(press(sketch, "11111", max(sketch.atoms))[0]) == "CCCCCCC"


@pytest.mark.parametrize("key", "129k83F6")
def test_a_group_never_bonds_to_an_atom_that_is_in_the_way(key):
    """Aspirin typed as acetyl, O, ring, acid: the acid's carbon fell on the acetyl's methyl."""
    sketch = convert.from_text("CCC")
    atom = min(sketch.atoms)
    clear = convert.to_smiles(press(sketch.copy(), key, atom)[0])
    grown = press(sketch.copy(), "1", atom)
    end = grown[0].atoms[grown[1]]
    sketch.atoms[sketch.new_id()] = Atom(end.x, end.y, symbol="F")
    for angle in range(0, 360, 60):  # and all round it
        x, y = end.x + math.cos(math.radians(angle)), end.y + math.sin(math.radians(angle))
        if all(math.dist((x, y), a.pos) > 0.4 for a in sketch.atoms.values()):
            sketch.atoms[sketch.new_id()] = Atom(x, y, symbol="F")
    result = convert.to_smiles(press(sketch, key, atom)[0]).split(".")
    assert clear in result and result.count("F") == len(result) - 1


def bond_typed(smiles: str, key: str, index: int = 0) -> Sketch:
    history = History(convert.from_text(smiles))
    bond = sorted(history.sketch.bonds)[index]
    change = history.change(key)
    assert hotkeys.BOND_KEYS[key].action(change, bond) == bond
    history.commit(change)
    return history.sketch


@pytest.mark.parametrize(
    ("smiles", "key", "result"),
    [
        ("CC", "2", "C=C"), ("CC", "3", "C#C"), ("C=C", "1", "CC"),
        ("CC", "a", "c1ccccc1"), ("c1ccccc1", "a", "c1ccc2ccccc2c1"),
        ("CC", "z", "C1=CCC=C1"), ("c1ccccc1", "z", "C1=Cc2ccccc2C1"),
        ("CC", "v", "C1CC1"), ("CC", "4", "C1CCC1"), ("CC", "5", "C1CCCC1"),
        ("CC", "6", "C1CCCCC1"), ("CC", "7", "C1CCCCCC1"), ("CC", "8", "C1CCCCCCC1"),
        ("CC", "9", "C1CCCCC1"), ("CC", "0", "C1CCCCC1"),
    ],
)  # fmt: skip
def test_bond_keys(smiles, key, result):
    for index in range(2 if smiles == "c1ccccc1" else 1):  # either Kekulé bond
        assert convert.to_smiles(bond_typed(smiles, key, index)) == Chem.CanonSmiles(result)


def test_the_two_chairs_mirror_each_other_with_unit_bonds():
    chairs = [bond_typed("CC", key) for key in "90"]
    for chair in chairs:
        for bond in chair.bonds.values():
            ends = chair.atoms[bond.begin].pos, chair.atoms[bond.end].pos
            assert math.dist(*ends) == pytest.approx(1, abs=1e-6)
    shapes = [sorted((round(a.x, 3), round(a.y, 3)) for a in c.atoms.values()) for c in chairs]
    assert shapes[0] != shapes[1]


def test_a_wedge_starts_at_the_branched_atom_and_turns_when_pressed_again():
    for smiles in ("CC(N)O", "OC(N)C"):
        history = History(convert.from_text(smiles))
        sketch = history.sketch
        center = next(a for a in sketch.atoms if sketch.degree(a) == 3)
        for bid in sorted(sketch.bonds):
            for begins in (True, False):
                change = history.change("w")
                hotkeys.BOND_KEYS["w"].action(change, bid)
                history.commit(change)
                bond = sketch.bonds[bid]
                assert bond.stereo is Stereo.WEDGE and bond.order is Order.SINGLE
                assert (bond.begin == center) is begins


def test_no_key_means_two_things_and_none_is_both_done_and_missing():
    atom = [k for t in (hotkeys.ELEMENTS, hotkeys.LABELS, hotkeys.GROUPS, hotkeys.MARKS)
            for key in t for k in key.keys]  # fmt: skip
    bond = [k for key in hotkeys.BONDS for k in key.keys]
    for keys, missing in ((atom, hotkeys.NOT_HERE_ATOM), (bond, hotkeys.NOT_HERE_BOND)):
        assert len(keys) == len(set(keys)) and not set(keys) & set(missing)


def test_arrow_steps():
    sketch = convert.from_text("CCC")
    left, middle, right = sorted(sketch.atoms, key=lambda a: sketch.atoms[a].x)
    first = hotkeys.step(sketch, "atom", left, 1, 0)
    assert first == ("bond", sketch.bond_between(left, middle))
    assert hotkeys.step(sketch, *first, 1, 0) == ("atom", middle)
    assert hotkeys.neighbour(sketch, "atom", middle, 1, 0) == ("atom", right)
    assert hotkeys.step(sketch, "atom", left, -1, 0) is None
    pair = convert.from_text("CC.O")
    water = next(a for a, atom in pair.atoms.items() if atom.symbol == "O")
    other = min(a for a in pair.atoms if a != water)
    dx = pair.atoms[water].x - pair.atoms[other].x
    dy = pair.atoms[water].y - pair.atoms[other].y
    length = math.hypot(dx, dy)
    assert hotkeys.next_fragment(pair, other, dx / length, dy / length) == water
    assert hotkeys.starting_atom(pair) == water


def test_a_label_on_a_multiple_bond_goes_on_a_new_bond():
    assert typed("vinyl", "P") == Chem.CanonSmiles("C/C=C/c1ccccc1")
    assert typed("alkyne", "F") == Chem.CanonSmiles("CC#CC(F)(F)F")


def test_a_typed_label_is_refused_on_a_multiple_bond():
    history = History(convert.from_text("C=C"))
    change = history.change("Label")
    assert "single bond" in set_label(change, min(history.sketch.atoms), "Ph")
    history.discard(change)
    assert convert.to_smiles(history.sketch) == "C=C"
