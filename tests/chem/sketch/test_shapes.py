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
"""Brackets, lines and shapes: drawing only, and to ChemDraw and back."""

from __future__ import annotations

import math
from dataclasses import replace

import pytest
from rdkit import Chem

from chemsuite.chem.sketch import chemdraw, convert, edits, outline, reaction, style
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.shapes import BRACKETS, FRAME_GAP, Kind, Shape, round_box

ALL = list(Kind)


def shape(kind: Kind, **fields) -> Shape:
    made = Shape.between((1.0, 2.0), (4.0, 2.0 if kind is Kind.LINE else 4.0), kind)
    return replace(made, **fields)


def drawn(text: str, *notes: Shape) -> History:
    history = History(convert.from_text(text))
    change = history.change("Draw")
    for note in notes:
        change.add_annotation(note)
    history.commit(change)
    return history


def notes(sketch) -> list:
    return list(sketch.annotations.values())


@pytest.mark.parametrize("kind", ALL)
def test_a_shape_fills_its_box(kind):
    x0, y0, x1, y1 = shape(kind).box()
    assert (x0, x1) == pytest.approx((1, 4), abs=0.01)
    assert (y0, y1) == pytest.approx((2, 2) if kind is Kind.LINE else (2, 4), abs=0.01)


@pytest.mark.parametrize("kind", ALL)
@pytest.mark.parametrize("size", [(0.06, 0.06), (0.2, 3.0), (5.0, 0.1)])
def test_a_small_shape_stays_in_its_box(kind, size):
    w, h = size
    made = Shape(0, 0, w, 0.0 if kind is Kind.LINE else h, kind)
    for line in made.outlines():
        assert len(line.points) % 3 == 1
        for x, y in outline.sampled(line.points):
            assert abs(x) <= w / 2 + 1e-6 and abs(y) <= h / 2 + 1e-6


@pytest.mark.parametrize("kind", BRACKETS)
def test_brackets_are_a_mirrored_pair(kind):
    left, right = shape(kind).outlines()
    assert [(5 - x, y) for x, y in left.points] == [pytest.approx(p) for p in right.points]
    # open towards each other: the ends reach in from the middle of a square or round one
    ends = {round(left.points[0][0], 6), round(left.points[-1][0], 6)}
    assert len(ends) == 1 and ends.pop() > 1.0


@pytest.mark.parametrize("kind", ALL)
def test_turning_and_mirroring(kind):
    made = shape(kind)
    quarter = made.mapped(lambda p: (-p[1], p[0]))
    x0, y0, x1, y1 = made.box()
    assert quarter.box() == pytest.approx((-y1, x0, -y0, x1), abs=0.01)
    mirrored = made.mapped(lambda p: (-p[0], p[1]))
    assert mirrored.box() == pytest.approx((-x1, y0, -x0, y1), abs=0.01)
    assert mirrored.holds() and quarter.holds()


@pytest.mark.parametrize("kind", ALL)
def test_a_handle_leaves_the_opposite_one_where_it_is(kind):
    made = shape(kind, color="#d00000", angle=0.0 if kind is Kind.LINE else 0.4)
    spots = made.handles()
    half = len(spots) // 2
    for k in range(len(spots)):
        pulled = made.pulled(k, outline.mix(made.handles()[k], (9.0, 9.0), 0.1))
        now = pulled.handles()
        assert math.dist(now[(k + half) % len(now)], spots[(k + half) % len(spots)]) < 1e-9
        assert pulled.color == made.color and pulled.kind is kind and pulled.holds()


def test_a_frame_goes_round_all_of_it():
    box = (0.0, 0.0, 4.0, 2.0)
    for kind in ALL[1:]:
        x0, y0, x1, y1 = round_box(box, kind).box()
        assert x0 <= -FRAME_GAP + 1e-6 and y0 <= -FRAME_GAP + 1e-6
        assert x1 >= 4 + FRAME_GAP - 1e-6 and y1 >= 2 + FRAME_GAP - 1e-6
    oval = round_box(box, Kind.ELLIPSE)
    assert ((2 / (oval.width / 2)) ** 2 + (1 / (oval.height / 2)) ** 2) < 1  # clear of the corner


def test_they_change_no_chemistry():
    plain = convert.from_text("CC(=O)O")
    sketch = drawn("CC(=O)O", *(shape(kind) for kind in ALL)).sketch
    assert convert.to_molblock(sketch) == convert.to_molblock(plain)
    assert not sketch.is_reaction
    assert style.lost(sketch) == ["brackets, lines and shapes"]


def test_moving_turning_and_erasing_with_undo():
    history = drawn("CC", shape(Kind.CURLY))
    ((nid, first),) = history.sketch.annotations.items()
    for act in (
        lambda ch: edits.move_objects(ch, [nid], 1.0, -1.0),
        lambda ch: edits.erase(ch, objects=[nid]),
    ):
        change = history.change("x")
        act(change)
        history.commit(change)
    assert not notes(history.sketch)
    history.undo()
    assert notes(history.sketch) == [first.moved(1.0, -1.0)]
    history.undo()
    assert notes(history.sketch) == [first]


def test_a_frame_moves_with_its_molecule_when_a_reaction_is_lined_up():
    history = History(reaction.from_text("CCBr.O>>CCO"))
    sketch = history.sketch
    first = sketch.fragment(min(sketch.atoms))
    change = history.change("x")
    change.add_annotation(round_box(edits.subset(sketch, first).bounds(), Kind.RECTANGLE))
    history.commit(change)
    change = history.change("x")
    reaction.line_up(change)
    history.commit(change)
    x0, y0, x1, y1 = notes(sketch)[0].box()
    for atom in first:
        x, y = sketch.atoms[atom].pos
        assert x0 < x < x1 and y0 < y < y1


# -- ChemDraw --------------------------------------------------------------------------------------


@pytest.mark.parametrize("form", ["cdxml", "cdx"])
@pytest.mark.parametrize("dashed", [False, True])
@pytest.mark.parametrize("kind", ALL)
def test_chemdraw_and_back(kind, dashed, form):
    dashed = dashed and kind not in BRACKETS
    made = shape(kind, dashed=dashed, color="#0040d0")
    sketch = drawn("CC(=O)O", made).sketch
    written = chemdraw.write(sketch)
    ids = [e.get("id") for e in written.root.find("page").iter() if e.get("id") is not None]
    assert len(ids) == len(set(ids)) and all(ids)
    found = chemdraw.read(written.cdx() if form == "cdx" else written.cdxml().encode())
    assert not written.lost and not found.lost
    (back,) = notes(found.sketch)
    assert (back.kind, back.dashed, back.color) == (kind, dashed, "#0040d0")
    ox, oy = sketch.atoms[1].pos
    nx, ny = found.sketch.atoms[1].pos
    assert back.box() == pytest.approx(made.moved(nx - ox, ny - oy).box(), abs=0.02)
    (mol,) = Chem.MolsFromCDXML(written.cdxml())
    assert Chem.MolToSmiles(mol) == "CC(=O)O"


def test_a_turned_frame_and_ellipse_keep_their_angle():
    for kind in (Kind.RECTANGLE, Kind.ROUNDED, Kind.ELLIPSE, Kind.LINE):
        written = chemdraw.write(drawn("CC", shape(kind, angle=0.5)).sketch)
        (back,) = notes(chemdraw.read(written.cdxml().encode()).sketch)
        assert math.remainder(back.angle - 0.5, math.pi) == pytest.approx(0, abs=0.01)


def page(*objects: str):
    text = (
        '<CDXML BondLength="14.4"><page><fragment><n id="1" p="0 0" Element="8"/>'
        '<n id="2" p="14.4 0"/><b id="3" B="1" E="2"/></fragment>'
    )
    return chemdraw.read((text + "".join(objects) + "</page></CDXML>").encode())


def bracket(nid: int, box: str, kind: str = "Square") -> str:
    return f'<graphic id="{nid}" GraphicType="Bracket" BracketType="{kind}" BoundingBox="{box}"/>'


def test_nested_brackets_pair_from_the_inside():
    found = page(
        bracket(10, "0 40 0 0"), bracket(11, "90 0 90 40"),
        bracket(12, "20 40 20 0"), bracket(13, "60 0 60 40"),
    )  # fmt: skip
    widths = sorted(round(n.width * 14.4) for n in notes(found.sketch))
    assert widths == [40, 90] and not found.lost


def test_what_cannot_be_kept_is_named():
    cases = {
        "single brackets": bracket(10, "0 40 0 0"),
        "turned brackets": bracket(10, "0 40 40 40"),
        "bold and wavy lines": '<arrow id="9" LineType="Bold" Head3D="50 0 0" Tail3D="0 0 0"/>',
        "fills, shadows and bold lines of shapes": '<graphic id="9" GraphicType="Rectangle" '
        'RectangleType="Filled" BoundingBox="50 50 10 10"/>',
        "arcs and orbitals": '<graphic id="9" GraphicType="Orbital" BoundingBox="0 0 9 9"/>',
        "lines and shapes": '<graphic id="9" GraphicType="Oval" BoundingBox="0 0 9 9"/>',
    }
    for lost, text in cases.items():
        assert page(text).lost == [lost], lost
