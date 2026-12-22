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

"""Nothing in a structure is lost or changed by drawing it without the user being told:
dative bonds and S-groups survive sketch → molfile → RDKit, and ``losses`` names the rest."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.chem.sketch import (
    abbrev,
    edits,
    losses,
    reaction,
    render,
    sgroups,
    stereo,
    templates,
    valence,
)
from chemsuite.chem.sketch.convert import from_mol, from_text, to_mol, to_molblock, to_smiles
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.model import Order

#: Coordination compounds, donor -> metal, as RDKit writes dative bonds.
COMPLEXES = [
    "N->[Pt](Cl)(Cl)<-N",  # diamminedichloroplatinum
    "[NH3]->[Co+3](<-[NH3])(<-[NH3])(<-[NH3])(<-[NH3])<-[NH3]",  # hexaamminecobalt(III)
    "c1ccc(P(c2ccccc2)(c2ccccc2)->[Pd](Cl)Cl)cc1",
    "[C-]#[O+]->[Ni]",
    "CC#N->[Cu+]",
    "O=C1O[Pt]2(<-NCCN->2)OC1=O",
]


def drawn(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    AllChem.Compute2DCoords(mol)
    return mol


def facts(mol: Chem.Mol) -> list[tuple]:
    """Each S-group as its type, atoms, bonds, repeat atoms, text properties and data."""
    out = []
    for g in Chem.GetMolSubstanceGroups(mol):
        data = list(g.GetStringVectProp("DATAFIELDS")) if g.HasProp("DATAFIELDS") else []
        props = {n: g.GetProp(n).strip() for n in sgroups.PROPS if g.HasProp(n)}
        props.pop("FIELDTYPE", None)  # RDKit writes the default (text) where none was given
        out.append((g.GetProp("TYPE"), sorted(g.GetAtoms()), sorted(g.GetBonds()),
                    sorted(g.GetParentAtoms()), props, data))  # fmt: skip
    return out


@pytest.mark.parametrize("smiles", COMPLEXES)
def test_dative_bonds_come_back_as_drawn(smiles):
    mol = drawn(smiles)
    want = Chem.MolToSmiles(mol)
    for block in (Chem.MolToMolBlock(mol), Chem.MolToV3KMolBlock(mol)):
        sketch = from_text(block)
        assert to_smiles(sketch) == want
        again = Chem.MolFromMolBlock(to_molblock(sketch))
        assert Chem.MolToSmiles(again) == want
        assert [a.GetTotalNumHs() for a in again.GetAtoms()] == [
            a.GetTotalNumHs() for a in mol.GetAtoms()
        ]


def test_a_dative_bond_leaves_the_donor_its_hydrogens_and_is_drawn_as_an_arrow():
    history = History(from_text("N.[Pt]"))
    n, pt = sorted(history.sketch.atoms, key=lambda a: history.sketch.atoms[a].symbol)
    change = history.change("bond")
    bid = change.add_bond(n, pt, Order.DATIVE)
    history.commit(change)
    report = valence.check(history.sketch)
    assert report.valid and report.hydrogens[n] == 3
    scene = render.build(history.sketch, report)
    (head,) = scene.wedges
    metal = history.sketch.atoms[pt].pos
    donor = history.sketch.atoms[n].pos
    assert (head.tip[0] - metal[0]) ** 2 + (head.tip[1] - metal[1]) ** 2 < (
        (head.tip[0] - donor[0]) ** 2 + (head.tip[1] - donor[1]) ** 2
    )
    assert not Order.DATIVE.is_query
    change = history.change("turn")
    edits.click_bond(change, bid, Order.DATIVE)
    assert history.sketch.bonds[bid].begin == pt


def polymer() -> Chem.Mol:
    """Poly(ethylene oxide) with data attached to the repeat unit and a nested bracket."""
    mol = drawn("*CCO*")
    unit = Chem.CreateMolSubstanceGroup(mol, "SRU")
    unit.SetProp("LABEL", "n")
    unit.SetProp("CONNECT", "HH")
    unit.SetAtoms([1, 2, 3])
    unit.SetBonds([0, 3])
    unit.SetUnsignedProp("index", 1)
    data = Chem.CreateMolDataSubstanceGroup(mol, "purity", "98% (HPLC)")
    data.SetAtoms([1, 2])
    data.SetBonds([1])
    data.SetUnsignedProp("index", 2)
    data.SetUnsignedProp("PARENT", 1)
    return mol


def multiple() -> Chem.Mol:
    mol = drawn("CCCCC")
    group = Chem.CreateMolSubstanceGroup(mol, "MUL")
    group.SetProp("MULT", "3")
    group.SetAtoms([1, 2, 3])
    group.SetParentAtoms([1])
    group.SetBonds([0, 3])
    return mol


def copolymer() -> Chem.Mol:
    mol = drawn("CCOCC")
    group = Chem.CreateMolSubstanceGroup(mol, "COP")
    group.SetProp("SUBTYPE", "RAN")
    group.SetProp("CONNECT", "EU")
    group.SetAtoms([1, 2, 3])
    group.SetBonds([0, 3])
    return mol


@pytest.mark.parametrize("make", [polymer, multiple, copolymer])
@pytest.mark.parametrize("write", [Chem.MolToMolBlock, Chem.MolToV3KMolBlock])
def test_sgroups_come_back_unchanged(make, write):
    start = Chem.MolFromMolBlock(write(make()))
    assert facts(start)
    sketch = from_mol(start)
    assert losses.of_mol(start) == []
    again = Chem.MolFromMolBlock(to_molblock(sketch))
    assert facts(again) == facts(start)
    copy = History()
    copy.replace(sketch)  # opening or pasting numbers everything afresh
    assert facts(Chem.MolFromMolBlock(to_molblock(copy.sketch))) == facts(start)


def test_a_nested_group_keeps_its_parent():
    again = Chem.MolFromMolBlock(to_molblock(from_mol(polymer())))
    unit, data = Chem.GetMolSubstanceGroups(again)
    assert data.GetUnsignedProp("PARENT") == unit.GetUnsignedProp("index")


def test_sgroups_sit_beside_an_abbreviation_and_a_dative_bond():
    sketch = from_mol(polymer())
    history = History(sketch)
    change = history.change("phenyl")
    abbrev.place(change, edits.atom_on_canvas(change, (0.0, 9.0)), abbrev.find("Ph"))
    history.commit(change)
    names = [g.GetProp("TYPE") for g in Chem.GetMolSubstanceGroups(to_mol(sketch))]
    assert names == ["SUP", "SRU", "DAT"]
    _phenyl, unit, data = Chem.GetMolSubstanceGroups(Chem.MolFromMolBlock(to_molblock(sketch)))
    assert data.GetUnsignedProp("PARENT") == unit.GetUnsignedProp("index")
    change = history.change("metal")
    oxygen = next(a for a, atom in sketch.atoms.items() if atom.symbol == "O")
    metal = edits.bond_from_atom(change, oxygen, Order.DATIVE)
    edits.set_element(change, sketch.bonds[metal].other(oxygen), "Pt")
    history.commit(change)
    block = to_molblock(sketch)
    assert "V3000" in block
    again = Chem.MolFromMolBlock(block)
    assert "->[Pt]" in Chem.MolToSmiles(again) or "[Pt]<-" in Chem.MolToSmiles(again)
    assert [f[0] for f in facts(again)] == ["SUP", "SRU", "DAT"]


def test_editing_atoms_of_an_sgroup_and_undo():
    history = History(from_mol(polymer()))
    before = dict(history.sketch.sgroups)
    unit = next(g for g in before.values() if g.kind == "SRU")
    gone = max(unit.atoms)
    change = history.change("erase")
    edits.erase(change, atoms=[gone])
    history.commit(change)
    left = next(g for g in history.sketch.sgroups.values() if g.kind == "SRU")
    assert left.atoms == unit.atoms - {gone}
    history.undo()
    assert history.sketch.sgroups == before
    change = history.change("erase all")
    edits.erase(change, atoms=list(history.sketch.atoms))
    history.commit(change)
    assert not history.sketch.sgroups


def test_a_multiple_group_goes_when_one_of_its_repeats_is_cut():
    history = History(from_mol(multiple()))
    (group,) = history.sketch.sgroups.values()
    change = history.change("erase")
    edits.erase(change, atoms=[max(group.atoms)])
    assert not history.sketch.sgroups


def test_brackets_cross_the_bonds_that_leave_the_group():
    sketch = from_mol(polymer())
    unit = next(g for g in sketch.sgroups.values() if g.kind == "SRU")
    found = sgroups.brackets(sketch, unit)
    middles = {(round((a[0] + b[0]) / 2, 6), round((a[1] + b[1]) / 2, 6)) for a, b, _ in found}
    want = set()
    for bid in sgroups.crossing(sketch, unit):
        a, b = (sketch.atoms[x].pos for x in (sketch.bonds[bid].begin, sketch.bonds[bid].end))
        want.add((round((a[0] + b[0]) / 2, 6), round((a[1] + b[1]) / 2, 6)))
    assert len(want) == 2 and middles == want
    scene = render.build(sketch, valence.check(sketch))
    assert len(scene.brackets) == 6
    assert {text for _at, text in scene.tags} == {"n hh", "purity: 98% (HPLC)"}


@pytest.mark.parametrize(
    ("smiles", "phrase"),
    [
        ("CO.C1=CN=CC=C1 |m:0:2.3.4|", "several atoms"),
        ("OC1CCC(F)C1 |LN:1:1.3.2.6|", "link nodes"),
        ("Cl[Pt@SP1](Cl)([NH3])[NH3]", "square-planar"),
    ],
)
def test_what_cannot_be_drawn_is_named(smiles, phrase):
    mol = Chem.MolFromSmiles(smiles)
    assert phrase in "; ".join(losses.of_mol(mol))


def test_a_hydrogen_bond_is_reported_and_takes_no_hydrogens():
    mol = Chem.RWMol(Chem.MolFromSmiles("O.O"))
    mol.AddBond(0, 1, Chem.BondType.HYDROGEN)
    mol.UpdatePropertyCache()
    assert "hydrogen" in losses.of_mol(mol)[0]
    (bond,) = from_mol(mol.GetMol()).bonds.values()
    assert bond.order is Order.ANY


@pytest.mark.parametrize(
    "text",
    ["", "not a structure", "CC(=O)Oc1ccccc1C(=O)O", "C[C@@H](N)C(=O)O", "CCO>>CC=O",
     "[CH3:1][OH:2]>>[CH2:1]=[O:2]"],
)  # fmt: skip
def test_ordinary_text_loses_nothing(text):
    assert losses.of_text(text) == []


@pytest.mark.parametrize("label", ["A", "Q", "X", "M", "AH", "*", "[C,N,O]", "![F,Cl]", "R2"])
def test_query_atoms_are_not_reported_as_lost(label):
    history = History(from_text("CCO"))
    change = history.change("query")
    edits.set_element(change, max(history.sketch.atoms), label)
    history.commit(change)
    assert losses.of_text(to_molblock(history.sketch)) == []


@pytest.mark.parametrize(
    ("order", "topology"),
    [(o, 0) for o in Order if o.is_query] + [(Order.SINGLE, 1), (Order.SINGLE, 2)],
)
def test_query_bonds_and_attachment_points_are_not_reported_as_lost(order, topology):
    history = History(from_text("CCO"))
    change = history.change("query")
    edits.set_bond_query(change, min(history.sketch.bonds), order, topology)
    edits.set_attach(change, [min(history.sketch.atoms)], 1)
    history.commit(change)
    block = to_molblock(history.sketch)
    assert losses.of_text(block) == []
    again = from_text(block)  # no false valence, which would read as unpaired electrons
    assert [a.radical for a in again.atoms.values()] == [0, 0, 0]
    assert to_molblock(again) == block


# -- drawing onto a bracketed unit --------------------------------------------------------------


def _methyl(change, atom):
    edits.bond_from_atom(change, atom)


def _phenyl(change, atom):
    templates.on_atom(change, templates.BENZENE, atom, extra_bond=True)


def _hydrogens(change, _atom):
    counts = dict(valence.check(change.sketch).hydrogens)
    stereo.show_hydrogens(change, list(change.sketch.atoms), counts)


@pytest.mark.parametrize(("draw", "joined"), [(_methyl, 1), (_phenyl, 6), (_hydrogens, 0)])
def test_what_is_drawn_on_a_unit_joins_it(draw, joined):
    history = History(from_mol(polymer()))
    sketch = history.sketch
    carbon = min(a for a, atom in sketch.atoms.items() if atom.symbol == "C")
    before = {gid: g for gid, g in sketch.sgroups.items()}
    change = history.change("draw")
    draw(change, carbon)
    history.commit(change)
    unit = next(g for g in sketch.sgroups.values() if g.kind == "SRU")
    assert len(sgroups.crossing(sketch, unit)) == 2
    stored = Chem.MolFromMolBlock(to_molblock(sketch))  # hydrogens go, as in a table cell
    found = {f[0]: f for f in facts(stored)}
    assert len(found["SRU"][1]) == 3 + joined and len(found["SRU"][2]) == 2
    assert len(found["DAT"][1]) == 2
    history.undo()
    assert sketch.sgroups == before


def test_a_multiple_group_goes_when_a_repeat_changes_but_not_when_it_moves():
    history = History(from_mol(multiple()))
    (group,) = history.sketch.sgroups.values()
    atom = min(group.atoms)
    change = history.change("move")
    edits.move(change, list(history.sketch.atoms), 1.0, 0.0)
    history.commit(change)
    assert history.sketch.sgroups
    for edit in (_methyl, lambda ch, a: edits.set_element(ch, a, "N")):
        change = history.change("edit")
        edit(change, atom)
        history.commit(change)
        assert not history.sketch.sgroups
        history.undo()
        assert history.sketch.sgroups


# -- reactions ----------------------------------------------------------------------------------

CATALYSED = "Brc1ccccc1.OB(O)c1ccccc1>N->[Pd](Cl)(Cl)<-N>c1ccc(-c2ccccc2)cc1"


def test_a_reaction_with_a_dative_agent_comes_back():
    from chemsuite.chem.io.rdf import rxn_blocks
    from chemsuite.core.reactions import parse_reaction

    sketch = reaction.from_text(CATALYSED)
    assert sketch is not None
    want = reaction.to_smiles(sketch)
    assert "->[Pd]" in want
    assert reaction.to_smiles(reaction.from_text(want)) == want
    block = reaction.to_rxn_block(sketch)
    assert block.startswith("$RXN V3000") and "V2000" not in block
    blob, shown = parse_reaction(block)
    assert blob and shown == want
    (stored,) = rxn_blocks(([blob], [shown]))  # what a reaction cell opens from
    assert stored.startswith("$RXN V3000") and "V2000" not in stored
    assert reaction.to_smiles(reaction.from_text(stored)) == want
    assert losses.of_text(want) == []


@pytest.mark.parametrize(
    "smiles", ["N->[Pt]<-N", "N->[Pt](Cl)(Cl)<-NCCN->[Pt]", "N->[Pt]<-NN->[Pd]"]
)
def test_a_complex_is_not_taken_for_a_reaction(smiles):
    from chemsuite.core.reactions import looks_like_reaction

    assert not looks_like_reaction(smiles)
    assert looks_like_reaction(f"{smiles}>>{smiles}") and looks_like_reaction("CCO>>CC=O")
