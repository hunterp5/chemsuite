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
"""ChemDraw exchange: CDX and CDXML read and written. RDKit's reader is the independent check of
what is written; the files in ``tests/data/chemdraw`` were written by ChemDraw itself."""

from __future__ import annotations

import contextlib
import math
from dataclasses import replace
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest
from rdkit import Chem
from rdkit.Chem import rdChemReactions, rdCIPLabeler

from chemsuite.chem.sketch import abbrev, cdx, chemdraw, convert, files, reaction
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.model import Arrow, ArrowKind, Atom, Bond, Order, Plus, Sketch, Stereo
from tests.chem.sketch.test_convert import DRUGS
from tests.chem.sketch.test_lossless import COMPLEXES, copolymer, polymer

DATA = Path(__file__).parents[2] / "data" / "chemdraw"


def by_rdkit(data: str | bytes) -> str:
    """One canonical SMILES for everything RDKit reads in a CDXML text or a CDX file."""
    params = Chem.CDXMLParserParams()
    if isinstance(data, bytes):
        params.format = Chem.CDXMLFormat.CDX
    mols = Chem.MolsFromCDXML(data, params)
    return Chem.CanonSmiles(".".join(Chem.MolToSmiles(m) for m in mols))


def labeled(smiles: str, *labels: str) -> Sketch:
    """*smiles* with each dummy atom turned into the next abbreviation."""
    history = History(convert.from_text(smiles))
    stars = [i for i, a in sorted(history.sketch.atoms.items()) if a.symbol != "C"]
    for atom, label in zip(stars, labels, strict=True):
        change = history.change("label")
        assert abbrev.set_label(change, atom, label) == ""
        history.commit(change)
    return history.sketch


def both(sketch: Sketch) -> list[chemdraw.Read]:
    written = chemdraw.write(sketch)
    return [chemdraw.read(written.cdxml().encode()), chemdraw.read(written.cdx())]


# -- the binary format --------------------------------------------------------------------------


#: dimethylamine, the worked example of the published CDX specification
DIMETHYLAMINE = bytes.fromhex(
    "56 6A 43 44 30 31 30 30 04 03 02 01 00 00 00 00 00 00 00 00 00 00 00 00 00 00 00 00"
    "01 80 01 00 00 00 03 80 08 00 00 00"
    "04 80 05 00 00 00 00 02 08 00 00 40 A4 00 00 80 94 00 02 04 02 00 07 00 00 00"
    "04 80 06 00 00 00 00 02 08 00 BA 03 AC 00 4F 7A B1 00 00 00"
    "05 80 02 00 00 00 04 06 04 00 05 00 00 00 05 06 04 00 06 00 00 00 00 00"
    "04 80 04 00 00 00 00 02 08 00 BA 03 AC 00 B0 85 77 00 00 00"
    "05 80 03 00 00 00 04 06 04 00 05 00 00 00 05 06 04 00 04 00 00 00 00 00"
    "00 00 00 00 00 00"
)


def test_the_specifications_own_example_reads():
    root = cdx.decode(DIMETHYLAMINE)
    nitrogen = next(n for n in root.iter("n") if n.get("Element") == "7")
    assert nitrogen.get("p") == "148.5 164.25"  # y is stored first
    assert convert.to_smiles(chemdraw.read(DIMETHYLAMINE).sketch) == "CNC"


def test_every_tabled_property_survives_the_binary_form():
    root = chemdraw.write(reaction.from_text("[CH3:1][OH:2]>>[CH2:1]=[O:2]")).root
    again = cdx.decode(cdx.encode(root))
    for tag in ("n", "b", "arrow", "step"):
        for one, two in zip(root.iter(tag), again.iter(tag), strict=True):
            shared = {k: v for k, v in one.attrib.items() if k in two.attrib}
            assert set(one.attrib) == set(shared), tag
            for name, value in shared.items():
                if name in ("p", "BoundingBox", "Head3D", "Tail3D"):
                    a, b = (list(map(float, v.split())) for v in (value, two.get(name)))
                    assert a == pytest.approx(b, abs=1e-3)
                else:
                    assert two.get(name) == value


@pytest.mark.parametrize("cut", [9, 21, 23, 30, 200, 300, -7])
def test_a_file_cut_short_is_refused(cut):
    data = chemdraw.write(convert.from_text("CC(=O)Nc1ccccc1")).cdx()
    with pytest.raises(chemdraw.ChemDrawError):
        chemdraw.read(data[:cut])


def test_no_damaged_file_raises_anything_else():
    data = bytearray(chemdraw.write(convert.from_text("C[C@H](N)C(=O)O")).cdx())
    for at in range(8, len(data)):
        for value in (0x00, 0x7F, 0xFF):
            damaged = bytearray(data)
            damaged[at] = value
            with contextlib.suppress(chemdraw.ChemDrawError):
                chemdraw.read(bytes(damaged))


@pytest.mark.parametrize(
    "text",
    [
        "<CDXML",
        "<html/>",
        "<CDXML>" + "<group>" * 5000 + "</group>" * 5000 + "</CDXML>",
        '<!DOCTYPE CDXML [<!ENTITY a "aaaa">]><CDXML>&a;</CDXML>',
        '<CDXML><page><fragment><n id="1" p="x y"/></fragment></page></CDXML>',
        '<CDXML><page><fragment><n id="1" p="nan 0"/></fragment></page></CDXML>',
        '<CDXML><page><fragment><n id="1" p="0 0" Element="999"/></fragment></page></CDXML>',
        '<CDXML><page><fragment><n id="1" p="0 0" Charge="one"/></fragment></page></CDXML>',
    ],
)
def test_bad_cdxml_is_refused(text):
    with pytest.raises(chemdraw.ChemDrawError):
        chemdraw.read(text.encode())


def test_a_drawing_without_positions_is_laid_out():
    root = cdx.decode(DIMETHYLAMINE)
    for node in root.iter("n"):
        del node.attrib["p"]
    sketch = chemdraw.read(ET.tostring(root)).sketch
    assert convert.to_smiles(sketch) == "CNC"
    assert convert.bond_length_spread(sketch) < 0.05


# -- what is written ----------------------------------------------------------------------------


@pytest.mark.parametrize("smiles", [*DRUGS, *COMPLEXES])
def test_structures_survive_and_rdkit_reads_the_same(smiles):
    sketch = convert.from_text(smiles)
    want = convert.to_smiles(sketch)
    written = chemdraw.write(sketch)
    assert written.lost == []
    assert by_rdkit(written.cdxml()) == by_rdkit(written.cdx()) == want
    for read in both(sketch):
        assert (convert.to_smiles(read.sketch), read.lost) == (want, [])


@pytest.mark.parametrize(
    ("smiles", "labels"),
    [
        ("Cc1ccccc1", []),
        ("[2H]CC", ["Boc"]),
        ("[2H]O", ["Boc", "OMe"]),  # two labels bonded to each other
        ("[2H]CCO", ["CO2Me", "NHBoc"]),
    ],
)
def test_contracted_labels_stay_labels(smiles, labels):
    sketch = labeled(smiles, *labels)
    want = convert.to_smiles(sketch)
    assert by_rdkit(chemdraw.write(sketch).cdxml()) == want
    for read in both(sketch):
        assert convert.to_smiles(read.sketch) == want
        assert sorted(g.label for g in read.sketch.groups.values()) == sorted(labels)
        assert read.lost == []


def test_attachment_points_keep_their_numbers():
    sketch = convert.from_text("CCO")
    first, _middle, last = sorted(sketch.atoms)
    for points in ({first: 2}, {first: 2, last: 1}, {first: 3}):
        drawn = sketch.copy()
        for atom, number in points.items():
            old = drawn.atoms[atom]
            drawn.atoms[atom] = Atom(old.x, old.y, symbol=old.symbol, attach=number)
        for read in both(drawn):
            found = {(a.symbol, a.attach) for a in read.sketch.atoms.values() if a.attach}
            assert found == {(drawn.atoms[a].symbol, n) for a, n in points.items()}


@pytest.mark.parametrize("order", [o for o in Order])
def test_every_bond_order_survives(order):
    sketch = Sketch({1: Atom(0, 0), 2: Atom(1, 0)}, {3: Bond(1, 2, order)}, 4)
    for read in both(sketch):
        assert [b.order for b in read.sketch.bonds.values()] == [order]


@pytest.mark.parametrize("label", ["R3", "A", "Q", "X", "M", "*", "[C,N,O]", "![F,Cl]"])
def test_query_atoms_survive(label):
    history = History(convert.from_text("CC"))
    change = history.change("label")
    assert abbrev.set_label(change, min(history.sketch.atoms), label) == ""
    history.commit(change)
    for read in both(history.sketch):
        assert label in [a.label for a in read.sketch.atoms.values()] and read.lost == []


def test_a_reaction_survives_with_its_maps_agents_and_arrow():
    sketch = reaction.from_text("[CH3:1][OH:2].Brc1ccccc1>CN(C)C=O>[CH2:1]=[O:2]")
    want = reaction.to_smiles(sketch)
    for read in both(sketch):
        assert reaction.to_smiles(read.sketch) == want and read.lost == []
    (rxn,) = rdChemReactions.ReactionsFromCDXMLBlock(chemdraw.write(sketch).cdxml())
    assert rxn.GetNumReactantTemplates() == 2 and rxn.GetNumProductTemplates() == 1


@pytest.mark.parametrize("kind", list(ArrowKind))
def test_arrow_kinds_and_pluses_survive(kind):
    sketch = Sketch({1: Atom(0, 0), 2: Atom(1, 0)}, {3: Bond(1, 2)}, 6)
    sketch.arrows[4] = Arrow(2, 0, 4.5, 1, kind)
    sketch.pluses[5] = Plus(6, 0)
    for read in both(sketch):
        (arrow,), (plus,) = read.sketch.arrows.values(), read.sketch.pluses.values()
        assert arrow.kind is kind
        start = min(read.sketch.atoms.values(), key=lambda a: a.x)
        moved = [arrow.x0 - start.x, arrow.y0 - start.y, arrow.x1 - start.x, arrow.y1 - start.y]
        assert moved == pytest.approx([2, 0, 4.5, 1], abs=0.01)
        assert (plus.x - start.x, plus.y - start.y) == pytest.approx((6, 0), abs=0.01)


def test_brackets_survive_and_attached_data_is_said_to_be_lost():
    written = chemdraw.write(convert.from_mol(polymer()))
    assert written.lost == ["attached data"]
    for mol, kind in ((polymer(), "SRU"), (copolymer(), "COP")):
        before = [g for g in convert.from_mol(mol).sgroups.values() if g.kind == kind]
        for read in both(convert.from_mol(mol)):
            assert not read.sketch.annotations  # a polymer's brackets are not drawn twice
            after = [g for g in read.sketch.sgroups.values() if g.kind == kind]
            assert [len(g.atoms) for g in after] == [len(g.atoms) for g in before]
            assert [g.prop("CONNECT") for g in after] == [g.prop("CONNECT") for g in before]


def test_the_drawing_is_acs_sized():
    root = chemdraw.write(convert.from_text("CCCC")).root
    assert (root.get("BondLength"), root.get("LineWidth")) == ("14.4", "0.6")
    at = {n.get("id"): tuple(map(float, n.get("p").split())) for n in root.iter("n")}
    for bond in root.iter("b"):
        assert math.dist(at[bond.get("B")], at[bond.get("E")]) == pytest.approx(14.4, abs=0.02)


# -- files written by ChemDraw ------------------------------------------------------------------


@pytest.mark.parametrize("name", ["stereo1-3d.cdxml", "hydrogen-dot.cdxml", "perspective.cdxml"])
def test_stereo_that_is_not_wedged_matches_chemdraws_own_labels(name):
    """RDKit's reader gives the mirror image of the first; ChemDraw's R and S decide."""
    root = ET.fromstring((DATA / name).read_bytes())
    reader = chemdraw._Reader(root)
    read = reader.read()
    mol = convert.to_rdkit(read.sketch)
    rdCIPLabeler.AssignCIPLabels(mol)
    order = convert.atom_order(read.sketch)
    centers = [n for n in root.iter("n") if n.get("AS") in ("R", "S", "r", "s")]
    assert centers and read.lost == []
    for node in centers:
        atom = mol.GetAtomWithIdx(order.index(reader.ids[node.get("id")]))
        assert atom.GetProp("_CIPCode") == node.get("AS")
    assert any(b.stereo in (Stereo.WEDGE, Stereo.HASH) for b in read.sketch.bonds.values())


def test_a_label_with_a_structure_inside_reads_as_an_abbreviation():
    read = chemdraw.read((DATA / "reaction-with-boc.cdxml").read_bytes())
    assert "Boc" in [g.label for g in read.sketch.groups.values()]
    assert len(read.sketch.arrows) == 1


def test_an_old_binary_file_names_the_labels_it_cannot_read():
    read = chemdraw.read((DATA / "patent.cdx").read_bytes())
    assert convert.to_smiles(read.sketch) == "*N(*(C)C)[C@@H](CCCCN)C(B)=O"
    assert "the labels “Gln”, “(Aax)m” (drawn as any atom)" in read.lost


def node(text: str, kind: str = "Unspecified") -> bytes:
    return (
        '<CDXML BondLength="14.4"><page><fragment><n id="1" p="0 0"/>'
        f'<n id="2" p="14.4 0" NodeType="{kind}"><t><s>{text}</s></t></n>'
        '<b id="3" B="1" E="2"/></fragment></page></CDXML>'
    ).encode()


@pytest.mark.parametrize(("text", "plain"), [
    ("Cl,", "Cl"), ("OMe;", "OMe"), ("NH2.", "NH2"), ("O, and", "O"), ("CF3 , or", "CF3"),
])  # fmt: skip
def test_a_sentences_punctuation_is_no_part_of_a_label(text, plain):
    found = chemdraw.read(node(text))
    assert not found.lost
    assert convert.to_smiles(found.sketch) == convert.to_smiles(chemdraw.read(node(plain)).sketch)


@pytest.mark.parametrize(
    ("text", "smiles"),
    [("F3C", "CC(F)(F)F"), ("tBu", "CC(C)(C)C"), ("H\nN", "CN"), ("H2N", "CN"), ("BOC", None)],
)
def test_labels_chemdraw_left_as_text_are_read(text, smiles):
    read = chemdraw.read(node(text))
    assert convert.to_smiles(read.sketch) == (smiles or "CC(=O)OC(C)(C)C") and read.lost == []


@pytest.mark.parametrize("text", ["Z", "Gln", "polymer"])
def test_a_label_that_could_mean_anything_is_not_guessed(text):
    read = chemdraw.read(node(text))
    assert convert.to_smiles(read.sketch) == "*C"  # Z is a variable here, not Cbz
    assert read.lost == [f"the label “{text}” (drawn as any atom)"]


@pytest.mark.parametrize(("shown", "smiles"), [("R5", "[5*]"), ("R", "[1*]"), ("Rx", "[1*]")])
def test_an_r_groups_number_is_read_from_its_label(shown, smiles):
    """ChemDraw files R5 under the nickname R, with the number only in the text."""
    text = f'<t p="0 0"><s>{shown[0]}</s><s face="64">{shown[1:]}</s></t>'
    data = (
        '<CDXML><page id="1"><fragment id="2"><n id="3" p="0 0" NodeType="GenericNickname" '
        f'GenericNickname="R">{text}</n></fragment></page></CDXML>'
    )
    assert convert.to_smiles(chemdraw.read(data.encode()).sketch) == smiles


def test_what_the_page_has_besides_structures_is_named():
    page = (
        '<curve/><tlcplate/><t p="9 9"><s>reflux</s></t>'
        '<graphic GraphicType="Rectangle" BoundingBox="0 0 9 9"/>'
    )
    data = node("O").replace(b"</page>", page.encode() + b"</page>")
    lost = chemdraw.read(data).lost
    assert {"curves without an arrowhead", "TLC plates"} <= set(lost)


@pytest.mark.parametrize(("text", "smiles"), [("O-", "C[O-]"), ("N+", "C[NH3+]")])
def test_a_charge_written_only_in_the_label_is_kept(text, smiles):
    assert convert.to_smiles(chemdraw.read(node(text)).sketch) == smiles


def test_atom_and_bond_details_survive():
    sketch = convert.from_text("C[C@H](N)C=CCC")
    atoms, bonds = sketch.atoms, sketch.bonds
    first, center = sorted(atoms)[:2]
    atoms[center] = replace(atoms[center], enhanced="and2")
    atoms[first] = replace(atoms[first], radical=1, isotope=13)
    double = next(b for b, bond in bonds.items() if bond.order is Order.DOUBLE)
    bonds[double] = replace(bonds[double], stereo=Stereo.EITHER)
    last = max(b for b, bond in bonds.items() if bond.order is Order.SINGLE)
    bonds[last] = replace(bonds[last], stereo=Stereo.EITHER, topology=2)

    def details(s: Sketch) -> tuple:
        return (
            sorted((a.symbol, a.enhanced, a.radical, a.isotope) for a in s.atoms.values()),
            sorted((b.order.name, b.stereo.name, b.topology) for b in s.bonds.values()),
        )

    for read in both(sketch):
        assert details(read.sketch) == details(sketch)


# -- files --------------------------------------------------------------------------------------


@pytest.mark.parametrize("suffix", [".mol", ".sdf", ".smi", ".cdxml", ".cdx"])
def test_a_saved_structure_opens_again(tmp_path, suffix):
    sketch = convert.from_text("C[C@@H](N)C(=O)O")
    path = tmp_path / f"alanine{suffix}"
    path.write_bytes(files.file_data(sketch, suffix)[0])
    read = files.read_file(path)
    assert convert.to_smiles(read.sketch) == convert.to_smiles(sketch) and read.lost == []


@pytest.mark.parametrize("suffix", [".rxn", ".smi", ".cdxml", ".cdx"])
def test_a_saved_reaction_opens_again(tmp_path, suffix):
    sketch = reaction.from_text("CCO.CC(=O)O>>CC(=O)OCC")
    path = tmp_path / f"ester{suffix}"
    path.write_bytes(files.file_data(sketch, suffix)[0])
    assert reaction.to_smiles(files.read_file(path).sketch) == reaction.to_smiles(sketch)


def test_opening_a_file_of_many_says_that_only_the_first_is_drawn(tmp_path):
    path = tmp_path / "three.smi"
    path.write_text("CCO ethanol\nCCN\nCCC\n")
    read = files.read_file(path)
    assert convert.to_smiles(read.sketch) == "CCO"
    assert read.lost == ["the 2 structures after the first"]
    block = Chem.MolToMolBlock(Chem.MolFromSmiles("CO"))
    path = tmp_path / "two.sdf"
    path.write_text(f"{block}> <Name>\nfirst\n\n$$$$\n{block}$$$$\n", newline="\r\n")
    assert files.read_file(path).lost == ["the second structure"]


@pytest.mark.parametrize("name", ["a.mol", "a.cdx", "a.cdxml", "a.smi", "a.rxn", "a.sdf"])
def test_a_file_without_a_structure_is_refused(tmp_path, name):
    for data in (b"", b"hello there\n", b"\x00\xff\x00"):
        (tmp_path / name).write_bytes(data)
        with pytest.raises(ValueError):
            files.read_file(tmp_path / name)
