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

"""The user's own templates: kept in a file, and placed as the drawing they were saved from."""

from __future__ import annotations

import json
from dataclasses import replace

import pytest
from rdkit import Chem

from chemsuite.chem.sketch import convert, layout, reaction, templates, user_templates
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.model import RGROUP, Order, Sketch
from chemsuite.chem.sketch.user_templates import TemplateError, add, delete, entry_of, load, rename


def drawn(smiles: str) -> Sketch:
    history = History(convert.from_text(smiles))
    assert layout.clean(history.change("Clean")) == ""
    return history.sketch


def key(sketch: Sketch) -> str:
    return Chem.MolToInchiKey(convert.to_mol(sketch))


def placed(template: templates.Template, on: Sketch | None = None, how: str = "canvas") -> Sketch:
    history = History(on)
    change = history.change("Add")
    if how == "canvas":
        templates.on_canvas(change, template, (3.0, 1.0), 0.7)
    elif how == "atom":
        templates.on_atom(change, template, min(history.sketch.atoms))
    elif how == "bond":
        templates.on_bond(change, template, min(history.sketch.bonds))
    else:
        templates.on_atom(change, template, min(history.sketch.atoms), 0.0, extra_bond=True)
    history.commit(change)
    return history.sketch


@pytest.mark.parametrize("smiles", [
    "c1ccc2[nH]ccc2c1",
    "C[C@H](N)C(=O)O",
    "C[C@@H]1CC[C@H](O)CN1",
    "C/C=C/C(=O)N",
    "C[N+](C)(C)CC(=O)[O-]",
    "[13CH3]c1ccncc1",
    "C[CH]CC",
    "CC(=O)O[C@H]1C[C@@H]2CC[C@H]1N2C",
])  # fmt: skip
def test_a_template_is_the_molecule_it_was_saved_from(tmp_path, smiles):
    path, sketch = tmp_path / "mine.json", drawn(smiles)
    add(path, entry_of(sketch, "Mine"))
    (entry,) = load(path)
    again = placed(user_templates.template(entry))
    assert key(again) == key(sketch)
    assert convert.to_smiles(again) == convert.to_smiles(sketch)


def test_it_attaches_by_the_atom_chosen(tmp_path):
    sketch = drawn("OC(=O)[C@@H]1CCCN1")  # proline, by its nitrogen
    nitrogen = next(a for a, atom in sketch.atoms.items() if atom.symbol == "N")
    entry = entry_of(sketch, "Proline", nitrogen)
    template = user_templates.template(entry)
    made = placed(template, drawn("CS(=O)(=O)c1ccccc1"), "substituent")
    want = "O=S(=O)(CN1CCC[C@H]1C(=O)O)c1ccccc1"
    # the first atom of the sulfone is its methyl: the new bond joins it to the nitrogen
    assert Chem.CanonSmiles(convert.to_smiles(made)) == Chem.CanonSmiles(want)


def test_a_heteroatom_it_attaches_by_is_kept_on_carbon_but_replaces_nothing_else():
    sketch = drawn("C1CCNCC1")
    nitrogen = next(a for a, atom in sketch.atoms.items() if atom.symbol == "N")
    template = user_templates.of_drawing(sketch, "Piperidine", nitrogen)
    assert convert.to_smiles(placed(template, drawn("CC(C)=O"), "atom")) == "CC(=O)N1CCCCC1"
    on_sulfur = placed(template, drawn("SC"), "atom")
    assert sorted(a.symbol for a in on_sulfur.atoms.values()) == ["C"] * 6 + ["S"]


def test_it_shares_an_atom_and_fuses_onto_a_bond():
    template = user_templates.of_drawing(drawn("c1ccncc1"), "Pyridine")
    assert template.aromatic
    assert convert.to_smiles(placed(template, drawn("CO"), "atom")) == "Oc1ccncc1"
    fused = convert.to_smiles(placed(template, drawn("C1CCCCC1"), "bond"))
    assert Chem.MolFromSmiles(fused).GetNumAtoms() == 10


def test_without_a_chosen_atom_it_attaches_by_a_ring():
    template = user_templates.of_drawing(drawn("CCc1ccccc1"), "Phenethyl")
    i, j, _order = template.bonds[template.attach_bond]
    assert template.attach_atom in (i, j) and template.attach_atom == 2
    chain = user_templates.of_drawing(drawn("CCO"), "Chain")
    assert chain.attach_atom == 0


def _with(sketch: Sketch, **fields) -> Sketch:
    first = min(sketch.atoms)
    sketch.atoms[first] = replace(sketch.atoms[first], **fields)
    return sketch


def _any_bond() -> Sketch:
    sketch = drawn("CCO")
    bid = min(sketch.bonds)
    sketch.bonds[bid] = replace(sketch.bonds[bid], order=Order.ANY)
    return sketch


@pytest.mark.parametrize(("make", "why"), [
    (lambda: drawn("CC.CC"), "one molecule"),
    (lambda: convert.from_text("O"), "at least one bond"),
    (lambda: reaction.from_text("CCO>>"), "reaction"),
    (lambda: _with(drawn("CCO"), symbol=RGROUP, rgroup=1), "R-groups"),
    (lambda: _with(drawn("CCO"), attach=1), "attachment"),
    (lambda: _with(drawn("CC(N)O"), enhanced="and1"), "enhanced stereo"),
    (_any_bond, "query bonds"),
])  # fmt: skip
def test_what_a_template_cannot_hold_is_refused(make, why):
    with pytest.raises(TemplateError, match=why):
        entry_of(make(), "Mine")


def test_rename_and_delete(tmp_path):
    path = tmp_path / "folder" / "mine.json"
    assert load(path) == []
    for name in ("One", "Two", "Three"):
        add(path, entry_of(drawn("CCO"), name))
    rename(path, "Two", "Zwei")
    delete(path, "One")
    assert [e.name for e in load(path)] == ["Zwei", "Three"]
    assert [p.name for p in path.parent.iterdir()] == ["mine.json"]


def test_entries_that_cannot_be_read_stay_in_the_file(tmp_path):
    path = tmp_path / "mine.json"
    add(path, entry_of(drawn("CCO"), "Good"))
    found = json.loads(path.read_text())
    bad = [
        {"name": "No molfile"}, "text", {"name": "Broken", "molblock": "x", "attach": 0},
        {**found["templates"][0], "name": "Too far", "attach": 99},
        {**found["templates"][0], "name": "Not a number", "attach": True},
    ]  # fmt: skip
    path.write_text(json.dumps({**found, "templates": [*bad, *found["templates"]]}))
    assert [e.name for e in load(path)] == ["Good"]
    add(path, entry_of(drawn("CCN"), "Another"))
    assert [e.name for e in load(path)] == ["Good", "Another"]
    assert json.loads(path.read_text())["templates"][:5] == bad


@pytest.mark.parametrize("text", ["not json", "[]", '{"templates": 3}', "\udcff"])
def test_a_file_that_cannot_be_read_is_set_aside(tmp_path, text):
    path = tmp_path / "mine.json"
    data = text.encode("utf-8", "surrogateescape")
    path.write_bytes(data)
    assert load(path) == []
    delete(path, "Mine")
    assert path.read_bytes() == data  # nothing to delete, nothing written
    add(path, entry_of(drawn("CCO"), "Mine"))
    assert [e.name for e in load(path)] == ["Mine"]
    assert (tmp_path / "mine.json.bad").read_bytes() == data
