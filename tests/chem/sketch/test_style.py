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

"""Printed styles, bond looks and colors: what is drawn, what keeps them, and lining up."""

from __future__ import annotations

import math
from dataclasses import replace

import pytest

from chemsuite.chem.sketch import (
    chemdraw,
    convert,
    edits,
    files,
    hotkeys,
    render,
    style,
    templates,
    valence,
)
from chemsuite.chem.sketch.edits import Change, History
from chemsuite.chem.sketch.model import Look, Order, Sketch, Stereo
from chemsuite.chem.sketch.style import ACS, STYLES, Style

RED, BLUE = style.COLORS["Red"], style.COLORS["Blue"]


def styled(smiles: str = "CCCCO") -> Sketch:
    """A chain whose bonds are bold, dashed, hashed and plain, with a red atom and a blue bond."""
    sketch = convert.from_text(smiles)
    bonds = sorted(sketch.bonds)
    change = Change(sketch, "Style")
    for bid, look in zip(bonds, (Look.BOLD, Look.DASHED, Look.HASHED), strict=False):
        style.set_look(change, [bid], look)
    style.set_color(change, [max(sketch.atoms)], [bonds[0]], RED)
    style.set_color(change, [], [bonds[-1]], BLUE)
    return sketch


def looks(sketch: Sketch):
    """Colors and looks by position, whatever the ids are."""
    order = {aid: i for i, aid in enumerate(sorted(sketch.atoms))}
    atoms = sorted((order[a], atom.color) for a, atom in sketch.atoms.items() if atom.color)
    bonds = sorted(
        (*sorted((order[b.begin], order[b.end])), b.look.value, b.color)
        for b in sketch.bonds.values()
        if b.color or b.look is not Look.PLAIN
    )
    return atoms, bonds


def test_journal_styles_are_as_published():
    assert Style(14.4, 0.6, 2, 1.6, 2.5, 18, 10) == ACS
    rsc = STYLES["RSC"]
    assert rsc.bond == pytest.approx(0.43 * 72 / 2.54, abs=1e-3)
    assert rsc.line == pytest.approx(0.016 * 72 / 2.54, abs=1e-3)
    assert not any(s.problem() for s in STYLES.values())


def test_sizes_that_cannot_be_drawn_are_refused():
    assert "bold width" in replace(ACS, bold=0.5).problem()
    assert "bond length" in replace(ACS, bond=0).problem()
    assert "line width" in replace(ACS, line=float("nan")).problem()


# -- what is drawn ---------------------------------------------------------------------------------


def test_each_look_is_drawn():
    sketch = styled()
    scene = render.build(sketch, valence.check(sketch))
    first, second, third, last = (
        [line for line in scene.lines if line.bond == bid] for bid in sorted(sketch.bonds)
    )
    assert [line.bold for line in first] == [True]
    assert [line.dashed for line in second] == [True]
    widths = [math.dist(line.a, line.b) for line in third]
    assert len(widths) >= 3 and max(widths) == pytest.approx(min(widths))
    assert len(last) == 1 and not last[0].bold and not last[0].dashed
    assert scene.colors == {min(sketch.bonds): RED, max(sketch.bonds): BLUE}


def test_a_query_for_any_bond_does_not_look_like_a_dashed_one():
    sketch = convert.from_text("CC")
    edits.set_bond_query(Change(sketch, "Any"), min(sketch.bonds), Order.ANY)
    assert [t for _, t in render.build(sketch, valence.check(sketch)).tags] == ["Any"]


def test_bonds_stop_a_margin_short_of_the_letters():
    sketch = convert.from_text("CO")
    oxygen = next(a for a in sketch.atoms.values() if a.symbol == "O")
    box = (oxygen.x - 0.25, oxygen.y - 0.25, oxygen.x + 0.25, oxygen.y + 0.25)
    sizes = replace(render.Proportions.of(ACS), margin=0.1)
    (line,) = render.build(sketch, valence.check(sketch), sizes, lambda _label: [box]).lines
    end = min((line.a, line.b), key=lambda p: math.dist(p, oxygen.pos))
    off = max(abs(end[0] - oxygen.x), abs(end[1] - oxygen.y))
    assert off == pytest.approx(0.35)


def test_a_short_bond_between_two_labels_does_not_run_into_them():
    sketch = convert.from_text("NN")
    scene = render.build(
        sketch, valence.check(sketch), render.Proportions.of(ACS),
        lambda label: [(label.pos[0] - 0.6, label.pos[1] - 0.6, label.pos[0] + 0.6,
                        label.pos[1] + 0.6)],
    )  # fmt: skip
    (line,) = scene.lines
    assert math.dist(line.a, line.b) == pytest.approx(0.25)


# -- what a change to the bond does --------------------------------------------------------------


def test_only_bonds_that_can_be_drawn_so_change():
    sketch = convert.from_text("C=CC#CC")
    change = Change(sketch, "Bold")
    style.set_look(change, sketch.bonds, Look.DASHED)
    assert {b.order for b in sketch.bonds.values() if b.look is Look.DASHED} == {Order.SINGLE}
    style.set_look(change, sketch.bonds, Look.BOLD)
    assert {b.order for b in sketch.bonds.values() if b.look is Look.BOLD} == {
        Order.SINGLE, Order.DOUBLE,
    }  # fmt: skip


def test_a_wedge_and_a_look_replace_each_other_and_the_color_stays():
    sketch = convert.from_text("CC")
    bid = min(sketch.bonds)
    change = Change(sketch, "x")
    style.set_color(change, [], [bid], RED)
    style.set_look(change, [bid], Look.BOLD)
    edits.click_bond(change, bid, Order.SINGLE, Stereo.WEDGE)
    assert (sketch.bonds[bid].stereo, sketch.bonds[bid].look) == (Stereo.WEDGE, Look.PLAIN)
    style.set_look(change, [bid], Look.HASHED)  # the menu leaves a wedge alone; a key does not
    assert (sketch.bonds[bid].stereo, sketch.bonds[bid].look) == (Stereo.WEDGE, Look.PLAIN)
    hotkeys.BOND_KEYS["H"].action(change, bid)
    assert (sketch.bonds[bid].stereo, sketch.bonds[bid].look) == (Stereo.NONE, Look.HASHED)
    edits.click_bond(change, bid, Order.SINGLE)  # the single-bond tool: plain first, then double
    assert (sketch.bonds[bid].order, sketch.bonds[bid].look) == (Order.SINGLE, Look.PLAIN)
    edits.set_bond_order(change, bid, Order.DOUBLE)
    assert sketch.bonds[bid].color == RED


@pytest.mark.parametrize("look", Look)
def test_a_look_on_everything_leaves_the_stereochemistry(look):
    sketch = convert.from_text("C[C@@H](N)C(=O)N/C=C/c1ccccc1")
    before = convert.to_smiles(sketch)
    style.set_look(Change(sketch, "x"), sketch.bonds, look)
    assert convert.to_smiles(sketch) == before and "@" in before


def test_a_bond_that_becomes_double_is_no_longer_dashed():
    history = History(convert.from_text("C1CCCCC1"))
    change = history.change("x")
    style.set_look(change, history.sketch.bonds, Look.DASHED)
    templates.on_bond(change, templates.BENZENE, min(history.sketch.bonds))
    assert {b.look for b in history.sketch.bonds.values() if b.order is Order.DOUBLE} == {
        Look.PLAIN
    }


def test_a_wedge_that_replaces_a_style_from_chemdraw_is_said():
    sketch = convert.from_text("C[C@H](N)O")
    root = chemdraw.write(sketch).root
    center = next(a for a in sketch.atoms if sketch.degree(a) == 3)
    wedged = next(b for b in root.iter("b") if b.get("Display"))
    ends = [b for b in root.iter("b") if str(center) in (b.get("B"), b.get("E"))]
    for bond in ends:
        bond.set("Display", "Bold")
    node = next(n for n in root.iter("n") if n.get("id") == str(center))
    node.set("Geometry", "Tetrahedral")
    node.set("BondOrdering", " ".join([b.get("id") for b in ends] + ["0"]))
    assert wedged.get("Display") == "Bold"
    found = chemdraw.read(chemdraw.ET.tostring(root))
    assert any(b.stereo is not Stereo.NONE for b in found.sketch.bonds.values())
    assert any("now wedges" in phrase for phrase in found.lost)


def test_a_wedge_added_by_set_r_or_s_takes_the_place_of_a_look():
    from chemsuite.chem.sketch import stereo

    history = History(convert.from_text("CC(N)O"))
    change = history.change("x")
    style.set_look(change, history.sketch.bonds, Look.BOLD)
    center = next(a for a in history.sketch.atoms if history.sketch.degree(a) == 3)
    stereo.set_center(change, center, "R")
    wedged = [b for b in history.sketch.bonds.values() if b.stereo is not Stereo.NONE]
    assert wedged and all(b.look is Look.PLAIN for b in wedged)


# -- what keeps them -------------------------------------------------------------------------------


def test_pasting_undoing_and_picking_a_part_keep_them():
    sketch = styled()
    history = History()
    change = history.change("Paste")
    edits.insert(change, sketch)
    history.commit(change)
    assert looks(history.sketch) == looks(sketch)
    history.undo()
    history.redo()
    assert looks(history.sketch) == looks(sketch)
    assert looks(edits.subset(sketch, sketch.atoms)) == looks(sketch)


def test_fusing_a_ring_keeps_the_color_of_the_bonds_it_redraws():
    history = History(convert.from_text("c1ccccc1"))
    change = history.change("Fuse")
    style.set_color(change, history.sketch.atoms, history.sketch.bonds, BLUE)
    templates.on_bond(change, templates.BENZENE, min(history.sketch.bonds))
    history.commit(change)
    assert sum(b.color == BLUE for b in history.sketch.bonds.values()) == 6
    assert convert.to_smiles(history.sketch) == "c1ccc2ccccc2c1"


@pytest.mark.parametrize("suffix", [".cdx", ".cdxml"])
def test_chemdraw_files_keep_them(suffix):
    sketch = styled()
    data, lost = files.file_data(sketch, suffix)
    back = chemdraw.read(data)
    assert not lost and not back.lost
    atoms, bonds = looks(back.sketch)
    assert atoms == looks(sketch)[0]
    assert bonds == looks(sketch)[1]


def test_an_abbreviation_keeps_its_color_in_chemdraw():
    from chemsuite.chem.sketch import abbrev

    sketch = convert.from_text("CC")
    change = Change(sketch, "x")
    style.set_color(change, [max(sketch.atoms)], [], RED)
    abbrev.set_label(change, max(sketch.atoms), "OMe")
    back = chemdraw.read(chemdraw.write(sketch).cdx()).sketch
    (group,) = back.groups.values()
    assert back.atoms[group.attach].color == RED


def test_chemdraws_color_numbers_start_at_two_and_black_is_no_color():
    text = (
        '<CDXML BondLength="14.4"><colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/>'
        '<color r="1" g="0" b="0"/></colortable><page><fragment>'
        '<n id="1" p="0 0" color="4"/><n id="2" p="14.4 0" color="3"/><n id="3" p="28.8 0"/>'
        '<b id="4" B="1" E="2" color="4" Display="Bold"/><b id="5" B="2" E="3" color="99"/>'
        "</fragment></page></CDXML>"
    )
    sketch = chemdraw.read(text.encode()).sketch
    assert [a.color for _, a in sorted(sketch.atoms.items())] == ["#ff0000", "", ""]
    assert [(b.color, b.look) for _, b in sorted(sketch.bonds.items())] == [
        ("#ff0000", Look.BOLD), ("", Look.PLAIN),
    ]  # fmt: skip


@pytest.mark.parametrize("suffix", [".mol", ".sdf", ".smi"])
def test_files_that_cannot_hold_them_say_so(suffix):
    assert files.file_data(styled(), suffix)[1] == ["colors", "bold, dashed and hashed bonds"]
    assert files.file_data(convert.from_text("CC"), suffix)[1] == []


def test_the_clipboards_note_fits_the_molfile_and_damage_is_passed_over():
    sketch = styled("CCCC(=O)Nc1ccccc1")
    back = convert.from_text(convert.to_molblock(sketch))
    style.unpack(back, style.pack(sketch))
    assert looks(back) == looks(sketch)
    for bad in (b"1", b"{}", b'{"atoms": [[99, "#ff0000"]], "bonds": []}', b"\xff",
                b'{"atoms": [[0, "red"]], "bonds": [[0, 1, "", "zigzag"]]}'):  # fmt: skip
        plain = convert.from_text("CC")
        style.unpack(plain, bad)
        assert looks(plain) == ([], [])


# -- lining up -------------------------------------------------------------------------------------


def row() -> Sketch:
    """Three molecules of different sizes, far apart and at different heights."""
    history = History()
    for smiles, at in (("CCCC", (0, 0)), ("c1ccccc1", (5, 2)), ("CO", (14, -1))):
        change = history.change("Add")
        edits.insert(change, convert.placed(convert.from_text(smiles), at))
        history.commit(change)
    return history.sketch


@pytest.mark.parametrize("title", edits.ALIGN)
def test_align_moves_whole_molecules(title):
    sketch = row()
    axis, part = edits.ALIGN[title]
    before = {b: math.dist(sketch.atoms[x.begin].pos, sketch.atoms[x.end].pos)
              for b, x in sketch.bonds.items()}  # fmt: skip
    one_each = [min(atoms) for atoms, _, _ in edits.pieces(sketch, sketch.atoms)]
    edits.align(Change(sketch, "Align"), one_each, [], axis, part)
    boxes = [box for *_, box in edits.pieces(sketch, sketch.atoms)]
    lines = [box[axis] + (box[axis + 2] - box[axis]) * part for box in boxes]
    assert lines == pytest.approx([lines[0]] * 3)
    for bid, bond in sketch.bonds.items():
        ends = sketch.atoms[bond.begin].pos, sketch.atoms[bond.end].pos
        assert math.dist(*ends) == pytest.approx(before[bid])


def test_distribute_makes_the_gaps_equal_and_leaves_the_ends():
    sketch = row()
    before = sorted(box for *_, box in edits.pieces(sketch, sketch.atoms))
    edits.distribute(Change(sketch, "Distribute"), sketch.atoms, [], 0)
    a, b, c = sorted(box for *_, box in edits.pieces(sketch, sketch.atoms))
    assert b[0] - a[2] == pytest.approx(c[0] - b[2])
    assert a == pytest.approx(before[0]) and c == pytest.approx(before[2])
    assert b[1] == pytest.approx(before[1][1])  # and none moved up or down
