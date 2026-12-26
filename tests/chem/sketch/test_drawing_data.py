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
"""A whole drawing as bytes: everything comes back, and nothing damaged gets in."""

from __future__ import annotations

import json
from dataclasses import fields, replace
from enum import Enum

import pytest

from chemsuite.chem.sketch import annotations, attachments, convert, drawing_data, reaction
from chemsuite.chem.sketch.annotations import Text
from chemsuite.chem.sketch.edits import Change
from chemsuite.chem.sketch.mechanisms import CurvedArrow, LonePair
from chemsuite.chem.sketch.model import (
    ATOM_LIST,
    Arrow,
    ArrowKind,
    Atom,
    Bond,
    Group,
    Look,
    Order,
    Plus,
    SGroup,
    Sketch,
    Stereo,
)
from chemsuite.chem.sketch.shapes import Kind, Shape
from chemsuite.core.mols import mol_from_text
from chemsuite.core.reactions import reaction_from_text


def everything() -> Sketch:
    """A drawing in which every field of every class differs from its default somewhere."""
    sketch = Sketch(next_id=40)
    sketch.atoms = {
        1: Atom(0.1, -0.2, "N", 1, 15, 1, enhanced="and1", attach=1, mapping=3, color="#d00000"),
        2: Atom(1 / 3, 1e-17, ATOM_LIST, atom_list=("C", "N"), list_not=True),
        3: Atom(2.0, 0.0, "R#", rgroup=4),
        4: Atom(3.0, 0.0),
        5: Atom(4.0, 0.0),
    }
    sketch.bonds = {
        11: Bond(1, 2, look=Look.BOLD, color="#008000"),
        10: Bond(2, 3, Order.ANY, topology=1),
        12: Bond(3, 4, stereo=Stereo.HASH),
        13: Bond(4, 5),
    }
    sketch.groups = {20: Group("Me", frozenset({5}), 5, expanded=True)}
    sketch.arrows = {21: Arrow(5.0, 0.0, 7.5, 0.25, ArrowKind.EQUILIBRIUM)}
    sketch.pluses = {22: Plus(8.0, 1.0)}
    sketch.sgroups = {
        23: SGroup("MUL", frozenset({3, 4}), frozenset({12}), frozenset({3}),
                   (("LABEL", "n"), ("CONNECT", "HT")), "µ", 24),
        24: SGroup("SRU", frozenset({3, 4, 5})),
    }  # fmt: skip
    sketch.annotations = {
        30: Text(1.5, -2.0, (("H", ""), ("2", "d"), ("O\nµ", "bi")), 12.0, "center", "#0040d0"),
        31: LonePair(sketch.atoms[1].x, sketch.atoms[1].y, 1, 0.5, "#d00000"),
        32: CurvedArrow(1, 2, 3, 4, pair=31, end=(2, 3), via=((0.3, 0.2), (0.6, 0.1)), half=True),
        33: CurvedArrow(1, 2, 3, 4, start=(2,), color="#d00000"),
        34: Shape(1.0, 2.0, 3.0, 1.5, Kind.ELLIPSE, 0.25, True, "#d00000"),
    }
    attachments.settle(Change(sketch, ""))
    return sketch


def test_every_field_of_the_model_comes_back():
    sketch = everything()
    for name, kind in drawing_data.STORES.items():
        items = list(vars(sketch)[name].values())
        assert items and all(type(i) is kind for i in items)
        for field in fields(kind):  # one added later must be set above, and so be kept
            assert any(vars(i)[field.name] != field.default for i in items), (name, field.name)
    for name, kind in annotations.KINDS.items():
        items = [n for n in sketch.annotations.values() if type(n) is kind]
        for field in fields(kind):
            assert any(vars(i)[field.name] != field.default for i in items), (name, field.name)
    # a store added to the drawing later must be written too
    assert {f.name for f in fields(Sketch)} == {*drawing_data.STORES, "next_id", "annotations"}
    back = drawing_data.read(drawing_data.write(sketch))
    assert back == sketch
    assert [list(s) for s in (back.atoms, back.bonds)] == [[1, 2, 3, 4, 5], [11, 10, 12, 13]]
    assert not any(isinstance(v, Enum) for v in json.loads(drawing_data.write(sketch)).values())


def _with(change) -> bytes:
    found = json.loads(drawing_data.write(everything()))
    change(found)
    return json.dumps(found).encode()


BAD = {
    "another version": lambda d: d.update(version=2),
    "no ids": lambda d: d.pop("next_id"),
    "an id used twice": lambda d: d["pluses"][0].__setitem__(0, 21),
    "an id past the last": lambda d: d.update(next_id=5),
    "a bond to nothing": lambda d: d["bonds"][0][1].update(end=99),
    "a bond to itself": lambda d: d["bonds"][0][1].update(end=1),
    "a bond twice": lambda d: d["bonds"].append([30, {"begin": 2, "end": 1}]),
    "an unknown element": lambda d: d["atoms"][0][1].update(symbol="Zz"),
    "a color": lambda d: d["atoms"][0][1].update(color="red"),
    "text for a number": lambda d: d["atoms"][0][1].update(x="1"),
    "a truth for a number": lambda d: d["atoms"][0][1].update(charge=True),
    "not a number": lambda d: d["atoms"][0][1].update(x=float("nan")),
    "too far away": lambda d: d["atoms"][0][1].update(x=1e300),
    "an unknown field": lambda d: d["atoms"][0][1].update(size=3),
    "a missing field": lambda d: d["atoms"][0][1].pop("x"),
    "an unknown style": lambda d: d["bonds"][0][1].update(look="zigzag"),
    "a group of nothing": lambda d: d["groups"][0][1].update(atoms=[]),
    "an unknown annotation": lambda d: d["annotations"][0].__setitem__(1, "poem"),
    "an unknown face": lambda d: d["annotations"][0][2].update(runs=[["x", "q"]]),
    "a pair on no atom": lambda d: d["annotations"][1][2].update(atom=999),
    "an arrow of odd points": lambda d: d["annotations"][2][2].update(via=[[0.5, 0.5]]),
    "an arrow from no pair": lambda d: d["annotations"][2][2].update(pair=30),
    "a shape of no width": lambda d: d["annotations"][4][2].update(width=0),
    "brackets with dashes": lambda d: d["annotations"][4][2].update(kind="curly"),
    "a shape of no kind": lambda d: d["annotations"][4][2].update(kind="star"),
    "text of no size": lambda d: d["annotations"][0][2].update(size=0),
    "text that says nothing": lambda d: d["annotations"][0][2].update(runs=[[" ", ""]]),
    "a store of numbers": lambda d: d.update(atoms=3),
}


@pytest.mark.parametrize("name", BAD)
def test_a_damaged_drawing_is_refused(name):
    assert drawing_data.read(_with(lambda d: None)) == everything()
    with pytest.raises(drawing_data.DrawingError):
        drawing_data.read(_with(BAD[name]))


@pytest.mark.parametrize("data", [b"", b"1", b"{}", b"\xff", b"[" * 100_000])
def test_what_is_not_a_drawing_is_refused(data):
    with pytest.raises(drawing_data.DrawingError):
        drawing_data.read(data)


def _colored(smiles: str) -> Sketch:
    sketch = convert.from_text(smiles)
    first = min(sketch.atoms)
    sketch.atoms[first] = replace(sketch.atoms[first], color="#d00000")
    return sketch


def test_a_structure_keeps_its_drawing_only_when_a_molecule_cannot_hold_it():
    assert drawing_data.beside_structure(convert.from_text("CCO")) == b""
    sketch = _colored("C[C@H](N)C(=O)O")
    kept = drawing_data.beside_structure(sketch)
    assert drawing_data.of_structure(kept, mol_from_text("C[C@H](N)C(=O)O")) == sketch


def test_the_cells_structure_wins_over_the_drawing():
    kept = drawing_data.beside_structure(_colored("C[C@H](N)C(=O)O"))
    for other in ("C[C@@H](N)C(=O)O", "CC(N)C(=O)O", "CCO"):
        assert drawing_data.of_structure(kept, mol_from_text(other)) is None
    assert drawing_data.of_structure(kept[:-9], mol_from_text("C[C@H](N)C(=O)O")) is None
    assert drawing_data.of_structure(b"", mol_from_text("CCO")) is None


def test_a_reaction_keeps_its_layout_and_arrow():
    sketch = reaction.from_text("CCO.CC(=O)O>[H+]>CC(=O)OCC")
    ((rid, arrow),) = sketch.arrows.items()
    sketch.arrows[rid] = replace(arrow, kind=ArrowKind.EQUILIBRIUM, x1=arrow.x1 + 0.5)
    kept = drawing_data.beside_reaction(sketch)
    same = reaction_from_text(reaction.to_rxn_block(sketch))
    assert drawing_data.of_reaction(kept, same) == sketch
    assert drawing_data.of_reaction(kept, reaction_from_text("CCO>>CC=O")) is None
    assert drawing_data.beside_reaction(Sketch()) == b""
