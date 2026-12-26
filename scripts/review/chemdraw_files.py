#!/usr/bin/env python3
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

"""Files to open in a real ChemDraw, to check what the sketcher writes (SKETCHER_PLAN K2 and K6).

    python scripts/review/chemdraw_files.py [FOLDER]

Writes each drawing as CDXML and CDX into FOLDER (default ``samples/chemdraw-check``), with a
picture of how it should look and ``CHECKLIST.md``. Each file is read back first, by chemsuite and
by RDKit. That says nothing about ChemDraw itself, which is what the checklist is for.
"""

from __future__ import annotations

import os
import sys
import tempfile
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path

os.environ["CHEMSUITE_CONFIG_DIR"] = tempfile.mkdtemp()  # not the user's own settings
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication
from rdkit import Chem

from chemsuite.chem.sketch import attachments, chemdraw, convert, edits, reaction
from chemsuite.chem.sketch.annotations import Text
from chemsuite.chem.sketch.edits import Change, History
from chemsuite.chem.sketch.mechanisms import CurvedArrow
from chemsuite.chem.sketch.model import ArrowKind, Look, Order, Sketch
from chemsuite.chem.sketch.shapes import BRACKETS, Kind, Shape, round_box
from chemsuite.ui.sketcher import SketcherDialog, export

ROOT = Path(__file__).resolve().parents[2]
RED, BLUE = "#d00000", "#0040d0"


def edited(sketch: Sketch, *steps: Callable[[Change], object]) -> Sketch:
    history = History(sketch)
    for step in steps:
        change = history.change("Draw")
        step(change)
        history.commit(change)
    return history.sketch


def beside(*parts: tuple[Sketch, float, float]) -> Sketch:
    """The drawings on one page, each moved by its own distance."""

    def shift(part: Sketch, dx: float, dy: float) -> Callable[[Change], None]:
        def act(change: Change) -> None:
            edits.move(change, part.atoms, dx, dy, merge=False)
            edits.move_objects(change, list(part.objects), dx, dy)

        return act

    moved = [edited(part, shift(part, dx, dy)) for part, dx, dy in parts]
    return edited(Sketch(), *(lambda ch, part=part: edits.insert(ch, part) for part in moved))


def structures() -> Sketch:
    return beside(
        (convert.from_text("C[C@H](N)C(=O)O"), 0, 0),
        (convert.from_text("C/C=C/[C@@H](O)CC#N"), 6, 0),
        (convert.from_text("[13CH3]C(=O)[O-].[NH4+]"), 0, -5),
        (convert.from_text("Nc1ccc(S(=O)(=O)NC(F)(F)F)cc1"), 7, -5),
    )


def looks() -> Sketch:
    sketch = convert.from_text("CCCCCCC(N)=O")
    bonds = sorted(sketch.bonds)

    def paint(change: Change) -> None:
        for bid, look in zip(bonds[1:4], (Look.BOLD, Look.DASHED, Look.HASHED), strict=True):
            change.set_bond(bid, replace(sketch.bonds[bid], look=look))
        change.set_bond(bonds[0], replace(sketch.bonds[bonds[0]], color=RED))
        for aid, atom in list(sketch.atoms.items()):
            if atom.symbol != "C":
                change.set_atom(aid, replace(atom, color=BLUE))

    return edited(sketch, paint)


def arrows() -> Sketch:
    rows = []
    for i, kind in enumerate(ArrowKind):
        one = reaction.from_text("CCO>>CC=O")
        one.arrows = {rid: replace(arrow, kind=kind) for rid, arrow in one.arrows.items()}
        rows.append((one, 0.0, -3.0 * i))
    return beside(*rows)


def conditions() -> Sketch:
    sketch = reaction.from_text("Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1")
    (arrow,) = sketch.arrows.values()
    x, y = (arrow.x0 + arrow.x1) / 2, arrow.y0
    over = Text(x, y, (("Pd(PPh", ""), ("3", "d"), (")", ""), ("4", "d")))
    under = Text(x, y, (("K", ""), ("2", "d"), ("CO", ""), ("3", "d"), ("\nTHF, 80 °C", "")))
    return edited(
        sketch,
        lambda ch: ch.add_annotation(reaction.seat(ch.sketch, over, (x, y + 0.5))),
        lambda ch: ch.add_annotation(reaction.seat(ch.sketch, under, (x, y - 0.5))),
        reaction.line_up,
    )


def text() -> Sketch:
    faces = (("plain ", ""), ("bold ", "b"), ("italic ", "i"), ("both", "bi"), (" x", ""),
             ("2", "u"), (" H", ""), ("2", "d"), ("O", ""))  # fmt: skip
    return edited(
        convert.from_text("CCO"),
        lambda ch: [
            ch.add_annotation(note)
            for note in (
                Text(0, -2, faces),
                Text(0, -3.5, (("α, β, Δ, µ, °, ±, →", ""),), 14.0),
                Text(0, -5, (("left\naligned lines", ""),)),
                Text(8, -5, (("centered\non two lines", ""),), 10.0, "center", BLUE),
            )
        ],
    )


def mechanism() -> Sketch:
    ketone, base = convert.from_text("CC(C)=O"), convert.from_text("[OH-]")
    bromide = convert.from_text("CC(C)(C)Br")
    sketch = beside((ketone, 0, 0), (base, -5, 0), (bromide, 6, 0))
    base_id = next(a for a, atom in sketch.atoms.items() if atom.charge)
    double = next(b for b in sketch.bonds.values() if b.order is Order.DOUBLE)
    ends = sorted((double.begin, double.end), key=lambda a: sketch.atoms[a].symbol)
    carbon, oxygen = ends
    bromine = next(a for a, atom in sketch.atoms.items() if atom.symbol == "Br")
    quaternary = sketch.neighbors(bromine)[0]
    pairs: list[int] = []

    def lone_pairs(change: Change) -> None:
        pairs.extend(attachments.add_pair(change, base_id, 1) for _ in range(3))
        for _ in range(2):
            attachments.add_pair(change, oxygen)

    def curves(change: Change) -> None:
        store, goal = change.sketch.annotations, sketch.atoms[carbon].x
        pair = min(pairs, key=lambda n: abs(store[n].center[0] - goal))
        blank = CurvedArrow(0, 0, 0, 0)
        for arrow in (
            replace(blank, pair=pair, end=(carbon,)),
            replace(blank, start=(carbon, oxygen), end=(oxygen,)).flipped(),
            replace(blank, start=(quaternary, bromine), end=(bromine,), half=True, color=RED),
            replace(blank, start=(quaternary, bromine), end=(quaternary,), half=True, color=RED),
        ):
            change.add_annotation(arrow)

    def widen(change: Change) -> None:  # as the tool does, once the ends are in place
        for nid, note in list(change.sketch.annotations.items()):
            if isinstance(note, CurvedArrow):
                shaped = note.shaped()
                same = shaped.bulge * note.bulge > 0
                change.set_annotation(nid, shaped if same else shaped.flipped())

    return edited(sketch, lone_pairs, curves, widen)


def shapes() -> Sketch:
    molecule = convert.from_text("CC(C)=O")
    notes = [round_box(molecule.bounds(), Kind.SQUARE)]
    for i, kind in enumerate(Kind):
        x, high = 3.0 * i, 0.0 if kind is Kind.LINE else 2.0
        notes.append(Shape.between((x, -5), (x + 2, -5 + high), kind))
        if kind not in BRACKETS:
            notes.append(Shape.between((x, -8), (x + 2, -8 + high), kind, dashed=True))
    notes[-1] = replace(notes[-1], color=RED)
    notes.append(Shape(14, -7, 3, 1.5, Kind.RECTANGLE, angle=0.5))
    return edited(molecule, lambda ch: [ch.add_annotation(note) for note in notes])


def polymer() -> Sketch:
    mol = Chem.MolFromSmiles("*CCO*")
    Chem.rdDepictor.Compute2DCoords(mol)
    unit = Chem.CreateMolSubstanceGroup(mol, "SRU")
    unit.SetProp("LABEL", "n")
    unit.SetProp("CONNECT", "HT")
    unit.SetAtoms([1, 2, 3])
    unit.SetBonds([0, 3])
    return convert.from_mol(mol)


#: name -> (the drawing, what to look for)
FILES: dict[str, tuple[Callable[[], Sketch], tuple[str, ...]]] = {
    "1-structures": (structures, (
        "Wedges, the E double bond, ¹³C, the charges and the triple bond are as in the picture.",
        "Labels such as NH₂ and OH sit on the ends of their bonds, not beside them.",
        "Structure ▸ Check Structure finds nothing wrong.",
    )),
    "2-colors-and-bonds": (looks, (
        "One red bond, blue N and O, and a bold, a dashed and a hashed bond, in that order.",
    )),
    "3-arrows": (arrows, ("A plain, an equilibrium, a retrosynthetic and a crossed-out arrow.",)),
    "4-conditions": (conditions, (
        "Pd(PPh₃)₄ is over the arrow, K₂CO₃ and THF, 80 °C under it, and nothing overlaps.",
        "Analyze Stoichiometry finds two reactants and one product.",
    )),
    "5-text": (text, (
        "Bold, italic, superscript and subscript are right, and so are the Greek letters.",
        "Text is where the picture has it, and the centered lines are centered.",
        "Double-clicking a text edits it.",
    )),
    "6-mechanism": (mechanism, (
        "Black arrows have full heads; the two red ones are fishhooks, barb on the outside.",
        "The arrows curve and end as in the picture, and can be bent.",
        "The lone pairs are beside their atoms and move when the molecule is dragged.",
    )),
    "7-brackets-and-shapes": (shapes, (
        "Every shape and pair of brackets is as in the picture, the right way round.",
        "The dashed ones are dashed, and one rectangle is turned.",
    )),
    "8-polymer": (polymer, ("Brackets cross the end bonds, with n at the lower right.",)),
}  # fmt: skip


def check(name: str, sketch: Sketch, written: chemdraw.Written) -> None:
    """Stop if either file does not come back as it was drawn."""
    kinds = sorted(type(note).__name__ for note in sketch.annotations.values())
    for data in (written.cdxml().encode(), written.cdx()):
        back = chemdraw.read(data)
        found = sorted(type(note).__name__ for note in back.sketch.annotations.values())
        same = len(back.sketch.atoms) == len(sketch.atoms) and found == kinds
        if not same or back.lost or written.lost:
            raise SystemExit(f"{name}: did not come back ({back.lost or written.lost})")
    if not Chem.MolsFromCDXML(written.cdxml(), sanitize=False):
        raise SystemExit(f"{name}: RDKit reads nothing")


def main(folder: Path) -> None:
    app = QApplication.instance() or QApplication([])
    folder.mkdir(parents=True, exist_ok=True)
    window = SketcherDialog("", reactions=True)
    lines = [
        "# ChemDraw check",
        "",
        "Open each `.cdxml` and `.cdx` in ChemDraw beside its `.png`. Both should open without a",
        "warning and look like the picture. Note what differs, and the version of ChemDraw.",
    ]
    for name, (draw, points) in FILES.items():
        sketch = draw()
        written = chemdraw.write(sketch)
        check(name, sketch, written)
        (folder / f"{name}.cdxml").write_text(written.cdxml(), encoding="utf-8")
        (folder / f"{name}.cdx").write_bytes(written.cdx())
        window.canvas.set_sketch(sketch)
        picture = export.lay_out(window.canvas, window.canvas.sketch, export.Options())
        export.image(picture, 200).save(str(folder / f"{name}.png"))
        lines += ["", f"## {name}", "", "- [ ] The CDXML opens.", "- [ ] The CDX opens."]
        lines += [f"- [ ] {point}" for point in points]
    lines += [
        "", "## Back again", "",
        "- [ ] In ChemDraw, change `6-mechanism` a little, save it as CDXML and as CDX under new",
        "  names, and open both in the sketcher: nothing is reported as lost.",
    ]  # fmt: skip
    (folder / "CHECKLIST.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    window.close()
    app.processEvents()
    print(f"{len(FILES)} drawings in {folder}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "samples" / "chemdraw-check")
