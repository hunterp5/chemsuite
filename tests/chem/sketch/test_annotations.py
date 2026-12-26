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
"""Text on a drawing: it is edited with the rest, changes no chemistry, and goes to ChemDraw."""

from __future__ import annotations

import math
from dataclasses import replace

import pytest
from rdkit import Chem

from chemsuite.chem.sketch import (
    annotations,
    checks,
    chemdraw,
    convert,
    edits,
    files,
    reaction,
    style,
    valence,
)
from chemsuite.chem.sketch.annotations import CENTER, EM, LINE, Text, as_formula, joined
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.model import Sketch

ESTER = "CCO.CC(=O)O>>CC(=O)OCC"


def words(text: str, x: float = 0.0, y: float = 0.0, **more) -> Text:
    return Text(x, y, ((text, ""),), **more)


def with_text(smiles: str, *notes: Text) -> History:
    history = History(reaction.from_text(smiles) if ">" in smiles else convert.from_text(smiles))
    change = history.change("Add Text")
    for note in notes:
        change.add_annotation(note)
    history.commit(change)
    return history


def do(history: History, act) -> None:
    change = history.change("x")
    act(change)
    history.commit(change)


# -- runs and size ---------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("text", "shown"),
    [
        ("H2SO4", "H_2SO_4"), ("2 H2O", "2 H_2O"), ("(NH4)2CO3, 0.5 M", "(NH_4)_2CO_3, 0.5 M"),
        ("Pd(PPh3)4 (5 mol%)", "Pd(PPh_3)_4 (5 mol%)"), ("80 °C, 12 h", "80 °C, 12 h"),
        ("C10H22", "C_10H_22"), ("[Ir(cod)Cl]2", "[Ir(cod)Cl]_2"),
    ],
)  # fmt: skip
def test_the_counts_in_formulas_go_below_the_line(text, shown):
    runs = as_formula([(text, "")])
    assert "".join(f"_{t}" if f == "d" else t for t, f in runs) == shown
    assert as_formula(runs) == runs  # doing it again changes nothing


def test_runs_of_one_face_are_joined():
    assert joined([("a", "ib"), ("b", "bi"), ("", "d"), ("c", "")]) == (("ab", "bi"), ("c", ""))


def test_the_box_is_as_wide_as_the_longest_line():
    one, two = words("H"), words("H\nHH", y=3.0, align=CENTER, size=20)
    assert one.box() == pytest.approx((0, -LINE * EM / 2, 0.722 * EM, LINE * EM / 2))
    assert two.box() == pytest.approx(
        (-1.444 * EM, 3 - 2 * LINE * EM, 1.444 * EM, 3 + 2 * LINE * EM)
    )


# -- edits -----------------------------------------------------------------------------------------


def test_text_is_moved_turned_mirrored_copied_and_erased_with_the_rest():
    history = with_text("CCO", words("1a", 2.0, 1.0, align=CENTER))
    sketch = history.sketch
    ((nid, note),) = sketch.annotations.items()
    before = sketch.copy()
    do(history, lambda ch: edits.move_objects(ch, [nid], 1.0, -2.0))
    assert (sketch.annotations[nid].x, sketch.annotations[nid].y) == (3.0, -1.0)
    do(history, lambda ch: edits.rotate(ch, sketch.atoms, (0.0, 0.0), math.pi / 2, [nid]))
    assert (sketch.annotations[nid].x, sketch.annotations[nid].y) == pytest.approx((1.0, 3.0))
    history.undo()
    history.undo()
    x0, _y0, x1, _y1 = edits.subset(sketch, sketch.atoms).bounds()
    do(history, lambda ch: edits.flip(ch, sketch.atoms, True, [nid]))
    assert sketch.annotations[nid].x == pytest.approx(x0 + x1 - 2.0)
    history.undo()
    do(history, lambda ch: edits.insert(ch, edits.subset(sketch, [], [nid])))
    assert list(sketch.annotations.values()) == [note, note]
    history.undo()
    do(history, lambda ch: edits.erase(ch, objects=[nid]))
    assert not sketch.annotations
    history.undo()
    assert sketch.atoms == before.atoms and sketch.annotations == before.annotations
    history.replace(Sketch())
    assert sketch.is_empty()
    history.undo()
    assert sketch.annotations


def test_a_left_edge_is_mirrored_with_the_whole_text():
    note = words("left", 1.0, 0.0)
    x0, _, x1, _ = note.box()
    turned = note.mapped(lambda p: (-p[0], p[1])).box()
    assert (turned[0], turned[2]) == pytest.approx((-x1, -x0))


def test_text_changes_no_chemistry():
    note = words("NaH, THF", 1.0, 1.0, color="#d00000")
    plain, noted = with_text("CCO").sketch, with_text("CCO", note).sketch
    assert convert.to_molblock(noted) == convert.to_molblock(plain)
    assert convert.to_smiles(noted) == convert.to_smiles(plain)
    noted, plain = with_text(ESTER, note).sketch, with_text(ESTER).sketch
    assert reaction.to_rxn_block(noted) == reaction.to_rxn_block(plain)
    assert checks.find(noted, valence.check(noted), {}) == checks.find(
        plain, valence.check(plain), {}
    )
    assert style.lost(noted) == ["text"] and files.file_data(noted, ".rxn")[1] == ["text"]


def test_text_alone_can_only_be_a_chemdraw_file():
    sketch = Sketch(next_id=2, annotations={1: words("Scheme 1")})
    assert not sketch.is_empty() and set(files.file_types(sketch)) == {".cdxml", ".cdx"}


# -- conditions ------------------------------------------------------------------------------------


def _arrow(sketch):
    return next(iter(sketch.arrows.values()))


def test_text_by_the_arrow_is_seated_over_and_under_it():
    history = with_text(ESTER)
    sketch = history.sketch
    y = _arrow(sketch).y0
    for text, off in (("H2SO4", 0.4), ("80 °C", 0.4), ("12 h", -0.4)):
        note = reaction.seat(sketch, words(text), (0.3, y + off))
        do(history, lambda ch, note=note: ch.add_annotation(note))
    first, second, under = sketch.annotations.values()
    assert {n.align for n in (first, second, under)} == {CENTER}
    assert y < first.box()[1] and first.box()[3] < second.box()[1] and under.box()[3] < y
    over, below = reaction.conditions(sketch)
    assert [sketch.annotations[n].plain for n in (*over, *below)] == ["H2SO4", "80 °C", "12 h"]
    away = words("elsewhere")
    assert reaction.seat(sketch, away, (0.3, y + 4)) == away


def test_clean_makes_the_arrow_fit_its_conditions_and_keeps_captions():
    long = "Pd(PPh3)4 (5 mol%), K2CO3 (2 equiv), dioxane"
    history = with_text(ESTER)
    sketch = history.sketch
    part = min(reaction.components(sketch).products)
    x0, y0, x1, _ = edits.subset(sketch, part).bounds()
    caption = words("3a", (x0 + x1) / 2, y0 - 0.8, align=CENTER)
    note = reaction.seat(sketch, words(long), (0.0, 0.3))
    do(history, lambda ch: [ch.add_annotation(note), ch.add_annotation(caption)])
    smiles = reaction.to_smiles(sketch)
    do(history, reaction.line_up)
    seated, moved = sketch.annotations.values()
    arrow = _arrow(sketch)
    a, b, c, _d = seated.box()
    assert arrow.x0 < a and c < arrow.x1 and b > arrow.y0
    now = edits.subset(sketch, part).bounds()
    assert ((now[0] + now[2]) / 2 - moved.x, now[1] - moved.y) == pytest.approx((0.0, 0.8))
    assert reaction.to_smiles(sketch) == smiles
    settled = sketch.copy()
    do(history, reaction.line_up)
    for nid, n in sketch.annotations.items():
        assert (n.x, n.y) == pytest.approx((settled.annotations[nid].x, settled.annotations[nid].y))


# -- ChemDraw --------------------------------------------------------------------------------------


NOTES = [
    Text(1.0, 2.5, (("H", ""), ("2", "d"), ("SO", "b"), ("4", "bd"), (", 80 °C\n12 h", "i")),
         12.0, CENTER, "#0040d0"),
    Text(-1.0, -2.0, (("1a", "b"), ("+", "u")), 8.0),
]  # fmt: skip


@pytest.mark.parametrize("form", ["cdxml", "cdx"])
def test_chemdraw_files_hold_the_text(form):
    sketch = with_text("CCO", *NOTES).sketch
    written = chemdraw.write(sketch)
    assert not written.lost
    data = written.cdx() if form == "cdx" else written.cdxml().encode()
    found = chemdraw.read(data)
    assert not found.lost
    (ax, ay), (bx, by) = sketch.atoms[1].pos, found.sketch.atoms[min(found.sketch.atoms)].pos
    for old, new in zip(NOTES, found.sketch.annotations.values(), strict=True):
        assert replace(new, x=old.x, y=old.y) == old
        assert (new.x - bx, new.y - by) == pytest.approx((old.x - ax, old.y - ay), abs=0.01)


def test_rdkit_reads_the_molecule_beside_the_text():
    text = chemdraw.write(with_text("CC(=O)Nc1ccccc1", *NOTES).sketch).cdxml()
    mols = Chem.MolsFromCDXML(text)
    assert [Chem.MolToSmiles(m) for m in mols] == ["CC(=O)Nc1ccccc1"]


def test_conditions_are_part_of_the_reaction_step():
    history = with_text(ESTER)
    for off, text in ((0.3, "acid"), (-0.3, "heat")):
        note = reaction.seat(history.sketch, words(text), (0.0, off))
        do(history, lambda ch, note=note: ch.add_annotation(note))
    root = chemdraw.write(history.sketch).root
    (step,) = root.iter("step")
    said = {t.get("id"): "".join(s.text for s in t) for t in root.iter("t")}
    assert said[step.get("ReactionStepObjectsAboveArrow")] == "acid"
    assert said[step.get("ReactionStepObjectsBelowArrow")] == "heat"


def _read(text: str, bond: str = "14.4"):
    return chemdraw.read(
        f'<CDXML BondLength="{bond}"><page><fragment><n id="1" p="0 0"/><n id="2" p="{bond} 0"/>'
        f'<b id="3" B="1" E="2"/></fragment>{text}</page></CDXML>'.encode()
    )


def test_captions_placed_by_their_baseline_and_formula_text():
    found = _read('<t p="20 40"><s face="96" size="10">K2CO3</s></t>')
    (note,) = found.sketch.annotations.values()
    assert note.runs == (("K", ""), ("2", "d"), ("CO", ""), ("3", "d")) and not found.lost
    atom = found.sketch.atoms[min(found.sketch.atoms)]
    assert note.x - atom.x == pytest.approx(20 / 14.4, abs=0.01)
    # the middle of a 10-point line is about a third of its size above the baseline
    assert atom.y - note.y == pytest.approx((40 - 3.55) / 14.4, abs=0.02)


def test_text_keeps_its_size_beside_the_bonds():
    (note,) = _read('<t p="0 60"><s size="12">x</s></t>', "28.8").sketch.annotations.values()
    assert note.size == 6.0


def test_what_text_cannot_keep_is_named():
    found = _read('<t p="0 9" RotationAngle="90"><s size="10" face="4">a</s><s size="8">b</s></t>')
    assert found.lost == [
        "underlined, outlined and shadowed text",
        "text of several sizes in one place",
        "the turn of some text",
    ]


def test_lines_and_colors_text_cannot_keep_are_named():
    page = '<t p="0 9" Justification="Right"><s size="10" color="4">a\n</s><s size="10">b</s></t>'
    table = '<colortable><color r="1" g="1" b="1"/><color r="0" g="0" b="0"/>'
    table += '<color r="1" g="0" b="0"/></colortable>'
    data = f'<CDXML BondLength="14.4">{table}<page>{page}</page></CDXML>'
    found = chemdraw.read(data.encode())
    assert found.lost == ["text of several colors in one place", "the alignment of some text"]


def test_only_real_text_is_held():
    assert words("x").holds()
    assert not any(n.holds() for n in (words(" \n"), words("x", size=1000), words("x", align="up")))
    assert set(annotations.KINDS.values()) == {Text}
