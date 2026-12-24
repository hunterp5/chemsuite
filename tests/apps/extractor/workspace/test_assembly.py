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

from __future__ import annotations

from dataclasses import replace

from chemsuite.apps.extractor.compounds.links import Links
from chemsuite.apps.extractor.recognize.read import Reading
from chemsuite.apps.extractor.workspace import assembly
from chemsuite.apps.extractor.workspace.assembly import Assembly
from chemsuite.apps.extractor.workspace.document import Document
from chemsuite.apps.extractor.workspace.review import Contents, State, drawing_of
from chemsuite.chem.sketch.model import RGROUP
from tests.apps.extractor.made import figured, joinable


def compounds(document: Document) -> dict:
    contents = document.contents
    made = Assembly(contents, Links(contents.findings)).compounds(contents)
    return {one.joined.label: one for one in made}


def opened() -> Document:
    document = Document()
    document.open(Contents(findings=joinable()), None)
    return document


def test_it_is_accepted_only_with_its_scaffold() -> None:
    document = opened()
    scaffold = document.findings.structures[0]
    one = compounds(document)["1"]
    assert one.joined.smiles == "CCCl" and one.waiting == (0,)
    document.settle([one.joined], State.ACCEPTED)
    assert compounds(document)["1"].state is State.UNREVIEWED
    document.set_state([scaffold], State.ACCEPTED)
    assert compounds(document)["1"].state is State.ACCEPTED
    document.set_state([scaffold], State.UNREVIEWED)
    assert compounds(document)["1"].state is State.UNREVIEWED


def test_a_review_holds_only_for_the_structure_that_was_seen() -> None:
    document = opened()
    document.set_state(document.findings.structures[:1], State.ACCEPTED)
    one = compounds(document)["1"]
    document.settle([one.joined], State.ACCEPTED)
    document.correct(one.joined.parts[0].key, "Br")
    changed = compounds(document)["1"]
    assert changed.joined.smiles == "CCBr" and changed.state is State.UNREVIEWED
    document.undo()
    assert compounds(document)["1"].state is State.ACCEPTED
    assert document.undo() == one.joined.key and compounds(document)["1"].state is State.UNREVIEWED


def test_a_scaffold_that_was_corrected_or_rejected() -> None:
    document = opened()
    scaffold = document.findings.structures[0]
    drawing = drawing_of(scaffold, document.review_of(scaffold))
    end = next(n for n, atom in drawing.atoms.items() if atom.symbol == "*")
    carbon = next(n for n in drawing.atoms if n != end)
    drawing.atoms[carbon] = replace(drawing.atoms[carbon], symbol="N")
    document.redraw(scaffold, drawing, "Edit")
    assert compounds(document)["1"].joined.smiles in ("NCCl", "CNCl")  # it is still the X there
    drawing = drawing.copy()
    drawing.atoms[end] = replace(drawing.atoms[end], symbol=RGROUP, rgroup=2)
    document.redraw(scaffold, drawing, "Edit")
    assert compounds(document)["1"].joined.problem == "The scaffold has no X"
    document.set_state([scaffold], State.REJECTED)
    assert compounds(document) == {}


def test_what_to_look_at() -> None:
    document = opened()
    notes = {label: one.notes for label, one in compounds(document).items()}
    assert notes["1"] == ()
    assert notes["2"] == ("The table says (S)", "The same structure as 3")
    assert notes["3"] == ("The same structure as 2", "X was read with low confidence")
    assert notes["4"] == ("X: “see text” is not understood",)
    document.correct(compounds(document)["3"].joined.parts[0].key, "OH")
    assert compounds(document)["3"].notes == ()


def test_a_drawing_not_read_yet_joins_nothing() -> None:
    found = joinable()
    unread = replace(found, structures=tuple(replace(s, reading=None) for s in found.structures))
    assert Assembly(Contents(findings=unread), Links(unread)).compounds(
        Contents(findings=unread)) == []  # fmt: skip
    assert isinstance(found.structures[0].reading, Reading)


def test_a_part_read_with_a_bond_that_is_not_drawn(monkeypatch) -> None:
    found = joinable()
    scaffold, other = found.structures
    part = replace(other, reading=replace(scaffold.reading, labels=("C", "C", "*")), marks=1)
    table = found.tables[0]
    rows = tuple(replace(r, cells=(r.cells[0], replace(r.cells[1], text="", drawn=((0, 1),)),
                                   *r.cells[2:])) for r in table.rows[:1])  # fmt: skip
    found = replace(found, structures=(scaffold, part), tables=(replace(table, rows=rows),))
    document = Document()
    document.open(Contents(findings=found), None)
    monkeypatch.setattr(assembly, "off_the_ink", lambda one: 0.3 if one is part else 0.0)
    assert compounds(document)["1"].notes == ("X may have a carbon too many at its open end",)
    document.set_state([part], State.ACCEPTED)  # someone compared it
    assert compounds(document)["1"].notes == ()


def test_a_compound_put_together_from_a_figure_says_so() -> None:
    """It is a newer reading than a table's, so it is never quietly right: the chemist is told
    where the structure came from, whatever else is or is not amiss."""
    document = Document()
    document.open(Contents(findings=figured()), None)
    one = compounds(document)["1"]
    assert one.joined.smiles == "CCCl" and one.joined.figure
    assert one.notes == ("Put together from the scaffold and the part drawn by its number",)
