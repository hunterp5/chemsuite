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
"""Curved arrows and lone pairs: they follow their atoms, change no chemistry, and go to ChemDraw
and back."""

from __future__ import annotations

import math
from dataclasses import replace

import pytest
from rdkit import Chem

from chemsuite.chem.sketch import (
    attachments,
    chemdraw,
    convert,
    edits,
    files,
    layout,
    outline,
    reaction,
    style,
    valence,
)
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.mechanisms import (
    ATOM_GAP,
    HEAD,
    PAIR_AT,
    CurvedArrow,
    LonePair,
    free_side,
)
from chemsuite.chem.sketch.model import Order


@pytest.fixture
def history() -> History:
    """Acetone and hydroxide: a pair on the oxide, an arrow from it to the carbonyl carbon, and
    one from the double bond to its oxygen."""
    history = History(convert.from_text("CC(C)=O.[OH-]"))
    sketch = history.sketch
    carbon, oxygen, base = _named(sketch)
    change = history.change("Draw")
    pair = attachments.add_pair(change, base, 1)
    change.add_annotation(CurvedArrow(0, 0, 0, 0, pair=pair, end=(carbon,)))
    change.add_annotation(CurvedArrow(0, 0, 0, 0, start=(carbon, oxygen), end=(oxygen,)))
    history.commit(change)
    return history


def _named(sketch):
    (double,) = [b for b in sketch.bonds.values() if b.order is Order.DOUBLE]
    ends = sorted((double.begin, double.end), key=lambda a: sketch.atoms[a].symbol)
    base = next(a for a, atom in sketch.atoms.items() if atom.charge == -1)
    return (*ends, base)


def do(history, act):
    change = history.change("x")
    act(change)
    history.commit(change)


def notes(sketch):
    return list(sketch.annotations.values())


def test_everything_attached_is_where_its_atoms_are(history):
    sketch = history.sketch
    carbon, oxygen, base = _named(sketch)
    pair, attack, push = notes(sketch)
    assert math.dist(pair.center, sketch.atoms[base].pos) == pytest.approx(PAIR_AT)
    assert (attack.x0, attack.y0) == pair.center
    assert (attack.x1, attack.y1) == sketch.atoms[carbon].pos
    assert math.dist(attack.shaft()[-1], sketch.atoms[carbon].pos) == pytest.approx(ATOM_GAP)
    a, b = sketch.atoms[carbon].pos, sketch.atoms[oxygen].pos
    assert (push.x0, push.y0) == pytest.approx(outline.mix(a, b, 0.5))


def test_arrows_follow_atoms_that_move_and_undo_brings_them_back(history):
    sketch = history.sketch
    carbon, _oxygen, base = _named(sketch)
    before = sketch.copy()
    pair, attack, push = notes(sketch)
    do(history, lambda ch: edits.move(ch, [base], 1.0, 2.0))
    moved, followed, still = notes(sketch)
    assert moved.center == pytest.approx((pair.center[0] + 1, pair.center[1] + 2))
    assert (followed.x0, followed.y0) == moved.center and followed.via == attack.via
    assert still == push
    history.undo()
    assert sketch.annotations == before.annotations
    do(history, lambda ch: edits.erase(ch, atoms=[base]))
    assert notes(sketch) == [push]
    history.undo()
    do(history, lambda ch: edits.erase(ch, atoms=[carbon]))
    assert notes(sketch) == [pair]
    history.undo()
    double = next(b for b, bond in sketch.bonds.items() if bond.order is Order.DOUBLE)
    do(history, lambda ch: ch.remove_bond(double))
    assert notes(sketch) == [pair, attack]


def test_a_merged_atom_keeps_what_was_attached(history):
    sketch = history.sketch
    carbon, _oxygen, base = _named(sketch)
    do(history, lambda ch: ch.merge_atom(carbon, base))
    pair, attack, push = notes(sketch)
    assert attack.end == (base,) and push.start[0] == base and pair.atom == base
    assert attachments.together(sketch)


def test_turning_and_mirroring_molecules_takes_them_along(history):
    sketch = history.sketch
    _carbon, _oxygen, base = _named(sketch)
    pair, attack, _push = notes(sketch)
    do(history, lambda ch: edits.rotate(ch, sketch.atoms, (0.0, 0.0), math.pi / 2))
    turned, arrow, _ = notes(sketch)
    assert math.remainder(turned.angle - pair.angle - math.pi / 2, 2 * math.pi) == pytest.approx(0)
    assert sum(arrow.via, ()) == pytest.approx(sum(attack.via, ()))
    history.undo()
    do(history, lambda ch: edits.flip(ch, sketch.atoms, True))
    mirrored, arrow, _ = notes(sketch)
    assert math.cos(mirrored.angle) == pytest.approx(-math.cos(pair.angle), abs=1e-9)
    assert arrow.bulge == pytest.approx(-attack.bulge)  # curved the same way beside the molecule
    x, y = sketch.atoms[base].pos
    assert (mirrored.x, mirrored.y) == (x, y)


def test_dragging_turns_a_pair_and_bends_an_arrow_held_at_both_ends(history):
    sketch = history.sketch
    pair_id, _attack, push_id = sketch.annotations
    pair, _, push = notes(sketch)
    below = (pair.x - pair.center[0], pair.y - 1 - pair.center[1])
    do(history, lambda ch: edits.move_objects(ch, [pair_id], *below))
    assert notes(sketch)[0].angle == pytest.approx(-math.pi / 2)
    do(history, lambda ch: edits.move_objects(ch, [push_id], 0.0, 0.0))
    assert notes(sketch)[2] == push
    middle = push.handles()[1]
    do(history, lambda ch: edits.move_objects(ch, [push_id], 0.6, 0.7))
    bent = notes(sketch)[2]
    assert (bent.x0, bent.y1, bent.end) == (push.x0, push.y1, push.end)
    assert bent.bulge == pytest.approx(bent._within((middle[0] + 0.6, middle[1] + 0.7))[1])


def test_moving_all_of_it_changes_no_shape(history):
    sketch = history.sketch
    old = notes(sketch)

    def shift(ch):
        edits.move(ch, sketch.atoms, 3.0, -1.0, merge=False)
        edits.move_objects(ch, list(sketch.annotations), 3.0, -1.0)

    do(history, shift)
    for before, after in zip(old, notes(sketch), strict=True):
        assert after.box() == pytest.approx(before.moved(3.0, -1.0).box())


def test_a_copy_keeps_its_attachments_or_lets_go(history):
    sketch = history.sketch
    carbon, oxygen, base = _named(sketch)
    whole = History()
    do(whole, lambda ch: (edits.insert(ch, sketch), edits.insert(ch, sketch)))
    assert len(notes(whole.sketch)) == 6 and attachments.together(whole.sketch)
    assert len({n.atom for n in notes(whole.sketch) if isinstance(n, LonePair)}) == 2
    assert attachments.carried(sketch, [base]) == {min(sketch.annotations)}
    part = edits.subset(sketch, sketch.fragment(carbon), sketch.annotations)
    attack, push = notes(part)
    assert (attack.pair, attack.end, push.end) == (0, (carbon,), (oxygen,))


def test_they_change_no_chemistry_and_make_no_reaction(history):
    sketch = history.sketch
    plain = edits.subset(sketch, sketch.atoms)
    assert not plain.annotations and not sketch.is_reaction
    assert convert.to_molblock(sketch) == convert.to_molblock(plain)
    assert valence.check(sketch) == valence.check(plain)
    assert style.lost(sketch) == ["curved arrows and lone pairs"]
    assert set(files.file_types(sketch)) == set(files.file_types(plain))


def test_clean_keeps_them_attached_and_pairs_clear_of_bonds(history):
    sketch = history.sketch
    _carbon, _oxygen, base = _named(sketch)
    pair_id = min(sketch.annotations)

    def crowd(ch):
        new = ch.add_atom(replace(sketch.atoms[base], symbol="C", charge=0))
        x, y = sketch.annotations[pair_id].center
        ch.move_atom(new, x, y)
        ch.add_bond(base, new)
        layout.clean(ch, None)
        attachments.make_room(ch, {base: 0})

    do(history, crowd)
    pair = sketch.annotations[pair_id]
    here = sketch.atoms[base].pos
    for other in sketch.neighbors(base):
        x, y = sketch.atoms[other].pos
        angle = math.atan2(y - here[1], x - here[0])
        assert abs(math.remainder(pair.angle - angle, 2 * math.pi)) > math.radians(60)
    assert attachments.together(sketch)


def test_line_up_moves_them_with_their_molecules():
    history = History(reaction.from_text("CCBr.[OH-]>>CCO"))
    sketch = history.sketch
    base = next(a for a, atom in sketch.atoms.items() if atom.charge)
    do(history, lambda ch: attachments.add_pair(ch, base, 1))
    do(history, reaction.line_up)
    ((pair),) = notes(sketch)
    assert (pair.x, pair.y) == sketch.atoms[base].pos and reaction.conditions(sketch) == ([], [])


@pytest.mark.parametrize(
    ("taken", "best"),
    [([], 90), ([0.0], 180), ([90.0], -90), ([0.0, 180.0], 90), ([0.0, 90.0, 180.0], -90)],
)
def test_a_new_pair_goes_where_there_is_room(taken, best):
    assert math.degrees(free_side([math.radians(t) for t in taken])) == pytest.approx(best)


def test_four_pairs_do_not_overlap():
    history = History(convert.from_text("[Cl-]"))
    (chloride,) = history.sketch.atoms
    for _ in range(4):
        do(history, lambda ch: attachments.add_pair(ch, chloride))
    angles = sorted(math.degrees(n.angle) % 360 for n in notes(history.sketch))
    assert angles == pytest.approx([0, 90, 180, 270])


# -- the curve itself ------------------------------------------------------------------------------


def test_a_shaft_is_cut_where_it_should_be():
    path = outline.straight([(0, 0), (1, 0), (1, 2)])
    left = outline.cut(path, 0.25, 0.5)
    assert left[0] == pytest.approx((0.25, 0)) and left[-1] == pytest.approx((1, 1.5))
    assert outline.cut(path, 10) == path


def test_an_arc_is_a_circle_to_a_thousandth():
    path = outline.arc((1, 1), (3, 1), (1, 3), 0.3, 5.0)
    far = [math.dist(p, (1, 1)) for p in outline.sampled(path)]
    assert min(far) == pytest.approx(2, abs=1e-3) and max(far) == pytest.approx(2, abs=1e-3)
    assert path[-1] == pytest.approx((1 + 2 * math.cos(5.3), 1 + 2 * math.sin(5.3)))


def test_bending_puts_the_middle_where_it_is_asked():
    arrow = CurvedArrow(0, 0, 2, 0)
    assert arrow.bent((1.0, -0.8)).handles()[1][1] == pytest.approx(-0.8)
    flat = arrow.bent((1.0, 0.0))
    assert flat.bent((1.0, 0.5)).handles()[1] == pytest.approx((1.0, 0.5))
    assert arrow.flipped().bulge == pytest.approx(-arrow.bulge)


@pytest.mark.parametrize("length", [0.3, 0.5, 1.0, 1.5, 2.2, 4.0])
def test_a_new_arrow_can_be_seen_however_close_its_ends_are(length):
    arrow = CurvedArrow(0, 0, length, 0, start=(1, 2), end=(2,)).shaped()
    height = arrow.handles()[1][1]
    assert 0.5 <= height <= 1.5
    spots = outline.sampled(arrow.shaft())
    assert sum(map(math.dist, spots, spots[1:])) > 0.8


def test_a_fishhook_has_its_barb_outside_the_curve():
    for arrow in (CurvedArrow(0, 0, 2, 0, half=True), CurvedArrow(0, 0, 2, 0, half=True).flipped()):
        _shaft, head = arrow.outlines()
        tip, neck = head.points[0], arrow.outlines()[0].points[-1]
        barb = head.points[3]
        side = (tip[0] - neck[0]) * (barb[1] - neck[1]) - (tip[1] - neck[1]) * (barb[0] - neck[0])
        assert side * arrow.bulge > 0
        assert math.dist(tip, barb) == pytest.approx(HEAD, abs=0.03)


# -- ChemDraw --------------------------------------------------------------------------------------


@pytest.mark.parametrize("form", ["cdxml", "cdx"])
def test_chemdraw_and_back(history, form):
    sketch = history.sketch
    nid = max(sketch.annotations)
    do(history, lambda ch: ch.set_annotation(nid, replace(sketch.annotations[nid], half=True,
                                                          color="#d00000")))  # fmt: skip
    written = chemdraw.write(sketch)
    data = written.cdx() if form == "cdx" else written.cdxml().encode()
    found = chemdraw.read(data)
    assert not written.lost and not found.lost
    (ox, oy), (nx, ny) = sketch.atoms[1].pos, found.sketch.atoms[1].pos

    def beside(p, x, y):
        return p[0] - x, p[1] - y

    olds = notes(sketch)
    news = sorted(notes(found.sketch), key=lambda n: (not isinstance(n, LonePair), n.color))
    turned = math.remainder(news[0].angle - olds[0].angle, 2 * math.pi)
    assert turned == pytest.approx(0, abs=0.02)
    assert found.sketch.atoms[news[0].atom].charge == -1
    for old, new in zip(olds[1:], news[1:], strict=True):
        assert (new.half, new.color) == (old.half, old.color)
        assert not (new.start or new.end or new.pair)  # where it was, attached to nothing
        for p, q in zip(old.shaft(), new.shaft(), strict=True):
            assert beside(p, ox, oy) == pytest.approx(beside(q, nx, ny), abs=0.01)
    mols = Chem.MolsFromCDXML(written.cdxml())
    assert sorted(Chem.MolToSmiles(m) for m in mols) == ["CC(C)=O", "[OH-]"]


def page(*objects: str):
    return chemdraw.read(
        ('<CDXML BondLength="14.4"><page><fragment><n id="1" p="0 0" Element="8"/>'
         '<n id="2" p="14.4 0"/><b id="3" B="1" E="2"/></fragment>' + "".join(objects)
         + "</page></CDXML>").encode()
    )  # fmt: skip


def test_an_arc_from_chemdraw_bulges_the_way_it_was_drawn():
    """An arc as ChemDraw 20 writes it: 120 degrees counterclockwise round its center, below it."""
    arc = (
        '<arrow id="93" FillType="None" ArrowheadHead="HalfRight" ArrowheadType="Solid" '
        'AngularSize="120" Head3D="26.52 20.19 0" Tail3D="18.93 16.89 0" Center3D="23.68 16.35 0" '
        'MajorAxisEnd3D="28.46 16.35 0" MinorAxisEnd3D="23.68 21.13 0"/>'
    )
    found = page(arc)
    (arrow,) = notes(found.sketch)
    assert not found.lost and arrow.half
    origin = found.sketch.atoms[1].pos
    tip = ((arrow.x1 - origin[0]) * 14.4, (arrow.y1 - origin[1]) * 14.4)
    assert tip == pytest.approx((26.52, -20.19), abs=0.1)
    _x0, low, _x1, _y1 = outline.box([outline.Outline(arrow.path())])
    assert (low - origin[1]) * 14.4 == pytest.approx(-21.13, abs=0.1)  # its lowest point
    assert arrow.bulge < 0  # to the right of the way it goes: the side of its barb, HalfRight


def test_a_curve_with_more_nodes_keeps_them_all():
    points = "0 20 0 20 4 40 10 40 16 40 22 40 28 30 30 20 30 20"
    found = page(f'<curve id="9" CurveType="8" ArrowheadHead="Full" CurvePoints="{points}"/>')
    (arrow,) = notes(found.sketch)
    assert len(arrow.via) == 5 and not found.lost
    x, y = found.sketch.atoms[1].pos
    assert ((arrow.x1 - x) * 14.4, (arrow.y1 - y) * 14.4) == pytest.approx((30, -20))


def test_what_curves_cannot_keep_is_named():
    line = "0 20 0 20 4 40 10 40 16 40 16 40"
    plain = page(f'<curve id="9" CurvePoints="{line}"/>')
    assert plain.lost == ["curves without an arrowhead"] and not plain.sketch.annotations
    dashed = page(f'<curve id="9" CurveType="10" CurvePoints="{line}"/>')
    assert dashed.lost == ["the style of some curved arrows"] and dashed.sketch.annotations


def test_lone_pairs_find_their_atom():
    symbol = (
        '<graphic id="9" GraphicType="Symbol" SymbolType="LonePair" BoundingBox="{}">{}</graphic>'
    )
    named = '<represent attribute="Radical" object="1"/>'
    for inside in (named, ""):
        (pair,) = notes(page(symbol.format("-1.9 -7.9 1.9 -7.9", inside)).sketch)
        assert pair.atom == 1 and math.degrees(pair.angle) == pytest.approx(90)
    far = page(symbol.format("90 90 94 90", ""))
    assert far.lost == ["lone pairs beside no atom"] and not far.sketch.annotations
