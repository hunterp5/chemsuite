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

import time

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.table.model import depict
from chemsuite.apps.table.model.depict import cip_labeled, depiction_mol, render_png
from tests.core.conftest import DRUGS


def test_keeps_file_2d_coordinates_and_replaces_3d() -> None:
    flat = Chem.MolFromSmiles("CCO")
    AllChem.Compute2DCoords(flat)
    assert depiction_mol(flat) is flat
    three_d = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(three_d, randomSeed=1)
    drawn = depiction_mol(three_d)
    assert drawn is not three_d and not drawn.GetConformer().Is3D()
    assert three_d.GetConformer().Is3D()  # the stored molecule is untouched


def test_renders_png_quickly_in_light_and_dark() -> None:
    mol = Chem.MolFromSmiles(DRUGS["imatinib"])
    start = time.perf_counter()
    for dark in (False, True) * 10:
        png = render_png(mol, 220, 110, scale=2.0, dark=dark)
    per_mol = (time.perf_counter() - start) / 20
    assert png.startswith(b"\x89PNG")
    assert per_mol < 0.05, f"{per_mol * 1000:.1f} ms per structure"


def test_attachment_points_draw_differently_from_dummy_atoms() -> None:
    fragment = Chem.MolFromSmiles("Cl[*:1]")
    plain = render_png(fragment, 120, 60)
    attached = render_png(fragment, 120, 60, attachments=True)
    assert attached.startswith(b"\x89PNG") and attached != plain


def _labels(mol: Chem.Mol) -> tuple[list[str], list[str]]:
    atoms = [a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")]
    bonds = [b.GetProp("_CIPCode") for b in mol.GetBonds() if b.HasProp("_CIPCode")]
    return atoms, bonds


def test_stereo_labels_come_from_the_true_cip_ranking() -> None:
    assert _labels(cip_labeled(Chem.MolFromSmiles("C[C@H](N)C(=O)O"))) == (["S"], [])
    assert _labels(cip_labeled(Chem.MolFromSmiles("C/C=C/C"))) == ([], ["E"])
    # pseudoasymmetric ring carbons, which the legacy ranking leaves unlabeled
    trans = Chem.MolFromSmiles("O[C@H]1CC[C@@H](O)CC1")
    assert _labels(cip_labeled(trans)) == (["s", "s"], [])
    assert not trans.GetAtomWithIdx(1).HasProp("_CIPCode")  # the molecule given is untouched


def test_stereo_labels_fall_back_when_ranking_runs_over_budget(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(depict, "_CIP_BUDGET", 1)
    mol = Chem.MolFromSmiles("O[C@H]1CC[C@@H](O)CC1")
    assert _labels(cip_labeled(mol)) == ([], [])
    assert render_png(mol, 160, 120, stereo_labels=True).startswith(b"\x89PNG")


def test_stereo_labels_are_drawn_only_when_asked() -> None:
    mol = Chem.MolFromSmiles("C[C@H](N)C(=O)O")
    assert render_png(mol, 160, 120, stereo_labels=True) != render_png(mol, 160, 120)
    racemic = Chem.MolFromSmiles("CC(N)C(=O)O")
    assert render_png(racemic, 160, 120, stereo_labels=True) == render_png(racemic, 160, 120)


def test_unkekulizable_structure_still_draws() -> None:
    mol = Chem.MolFromSmiles("c1cccc1", sanitize=False)
    mol.UpdatePropertyCache(strict=False)
    assert render_png(mol, 100, 80).startswith(b"\x89PNG")


def test_aligned_drawings_put_the_core_where_the_core_is_drawn() -> None:
    from chemsuite.apps.table.model.depict import aligned_mol, alignment_core

    core = alignment_core("c1ccc2ncccc2c1")
    assert core is not None and core.GetNumConformers() == 1
    want = core.GetConformer()
    for smiles in ("Cc1ccc2ncccc2c1", "OCCc1cccc2ncccc12"):
        mol = Chem.MolFromSmiles(smiles)
        drawn = aligned_mol(mol, core)
        assert drawn is not mol and Chem.MolToSmiles(drawn) == Chem.MolToSmiles(mol)
        got = drawn.GetConformer()
        for core_atom, atom in enumerate(drawn.GetSubstructMatch(core)):
            a, b = got.GetAtomPosition(atom), want.GetAtomPosition(core_atom)
            assert abs(a.x - b.x) < 0.01 and abs(a.y - b.y) < 0.01

    smarts = alignment_core("[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1")  # SMARTS works as well
    assert smarts is not None
    other = aligned_mol(Chem.MolFromSmiles("CCO"), smarts)  # no core: drawn as usual
    assert other.GetNumConformers() == 1
    assert alignment_core("not [[ a structure") is None


def test_graded_highlight_fades_with_the_ranking_and_ties_share_a_color() -> None:
    from chemsuite.apps.table.model.depict import graded_colors

    def faded(color: tuple[float, float, float]) -> float:
        """How far the color has blended away from the full-strength highlight."""
        return sum(abs(a - b) for a, b in zip(color, colors[7], strict=True))

    colors = graded_colors(((7, 0.81), (3, 0.05), (9, 0.04)))
    assert list(colors) == [7, 3, 9]
    assert faded(colors[7]) == 0 and faded(colors[3]) < faded(colors[9])
    tied = graded_colors(((7, 0.40), (3, 0.40), (9, 0.02)))
    assert tied[7] == tied[3] != tied[9]  # symmetry-equivalent atoms score the same
    assert len(set(graded_colors(((7, None), (3, None))).values())) == 1  # no scores, no grading
    on_dark = graded_colors(((7, 0.81), (3, 0.05)), dark=True)
    assert on_dark[7] == colors[7] and on_dark[3] != colors[3]  # fades toward the dark base
    assert on_dark[3][2] < on_dark[7][2]  # toward the dark base, not toward white
    assert graded_colors(()) == {}


def test_highlighted_atoms_follow_the_hydrogens_a_drawing_leaves_out() -> None:
    from chemsuite.apps.table.model.depict import drawn_highlight

    flat = Chem.MolFromSmiles("CC(=O)Nc1ccc(O)cc1")
    atoms, colors = drawn_highlight(depiction_mol(flat), ((3, 0.81), (9, 0.05), (99, 0.01)))
    assert atoms == [3, 9] and set(colors) == {3, 9}  # the index past the end is left out

    three_d = Chem.AddHs(flat)
    AllChem.EmbedMolecule(three_d, randomSeed=1)
    shown = depiction_mol(three_d)  # the hydrogens are not drawn, so the rest renumber
    assert shown.GetNumAtoms() == flat.GetNumAtoms()
    hydrogen = flat.GetNumAtoms()
    atoms, colors = drawn_highlight(shown, ((3, 0.81), (9, 0.05), (hydrogen, 0.01)))
    assert [shown.GetAtomWithIdx(a).GetSymbol() for a in atoms] == ["N", "C"]
    assert set(colors) == set(atoms)  # a hydrogen is not a site and is left out

    # AddHs puts the hydrogens last, so nothing above renumbers. A 3D structure read from a
    # file can carry them between the heavy atoms, and then every later index moves.
    heavy = list(range(flat.GetNumAtoms()))
    hydrogens = list(range(flat.GetNumAtoms(), three_d.GetNumAtoms()))
    order = [i for pair in zip(hydrogens, heavy, strict=False) for i in pair]
    order += heavy[len(hydrogens) :] + hydrogens[len(heavy) :]
    mixed = Chem.RenumberAtoms(three_d, order)
    nitrogen = next(a.GetIdx() for a in mixed.GetAtoms() if a.GetSymbol() == "N")
    assert nitrogen != 3  # the site's index in the molecule is not its index in the drawing
    shown = depiction_mol(mixed)
    atoms, colors = drawn_highlight(shown, ((nitrogen, 0.81),))
    assert [shown.GetAtomWithIdx(a).GetSymbol() for a in atoms] == ["N"]
    assert set(colors) == set(atoms)


def test_scored_highlight_shades_by_the_score_itself_not_the_ranking() -> None:
    from chemsuite.apps.table.model.depict import graded_colors, scored_colors

    colors = scored_colors(((7, 0.80), (3, 0.40), (9, 0.08)))
    best, half, weak = colors[7], colors[3], colors[9]
    assert best != half != weak and best != weak
    # halfway down in score is halfway down in shading; the ranking alone cannot say that
    assert half[0] == pytest.approx((best[0] + weak[0]) / 2, abs=0.02)
    # where graded_colors steps one notch per rank, a fourth and a tenth atom share a tint
    many = tuple((i, 0.9 - 0.1 * i) for i in range(10))
    assert len(set(graded_colors(many).values())) < len(set(scored_colors(many).values()))
    assert len(set(scored_colors(many).values())) == len(many)

    tied = scored_colors(((7, 0.40), (3, 0.40)))
    assert tied[7] == tied[3]  # equal scores, equal shading
    on_dark = scored_colors(((7, 0.80), (3, 0.08)), dark=True)
    assert on_dark[7] == colors[7] and on_dark[3] != colors[3]  # the best is the same orange
    assert len(set(scored_colors(((7, 0.0), (3, 0.0))).values())) == 1  # nothing stands out
    assert scored_colors(()) == {}


def test_an_emphasized_atom_comes_forward_and_the_others_fade_back_in_order() -> None:
    from chemsuite.apps.table.model.depict import emphasis_radii, emphasized, scored_colors

    colors = scored_colors(((7, 0.80), (3, 0.40), (9, 0.08)))
    shown = emphasized(colors, 9)
    assert shown[9] == depict._HIGHLIGHT  # the weakest atom, picked, in full strength
    assert sum(shown[7]) > sum(colors[7])  # the best fades toward white paper
    assert sum(shown[7]) < sum(shown[3])  # but stays stronger than the second
    on_dark = emphasized(colors, 9, dark=True)
    assert sum(on_dark[7]) < sum(colors[7])  # on the dark theme, toward the dark base

    mol = Chem.MolFromSmiles("CC(=O)Nc1ccc(O)cc1")
    plain = render_png(mol, 200, 150, highlight_atoms=[3], highlight_colors=colors)
    radii = emphasis_radii(3)
    larger = render_png(
        mol, 200, 150, highlight_atoms=[3], highlight_colors=colors, highlight_radii=radii
    )
    assert plain != larger


def test_atom_notes_follow_the_hydrogens_a_drawing_leaves_out_and_leave_the_molecule_alone() -> (
    None
):
    from chemsuite.apps.table.model.depict import drawn_notes, render_png

    flat = Chem.MolFromSmiles("CC(=O)Nc1ccc(O)cc1")
    AllChem.Compute2DCoords(flat)  # as a structure cell holds it, laid out already
    shown = depiction_mol(flat)
    assert shown is flat  # a 2D molecule is drawn as it is: the notes must not stay on it
    assert drawn_notes(shown, {3: "N3", 99: "C99"}) == {3: "N3"}
    plain = render_png(flat, 200, 150)
    noted = render_png(flat, 200, 150, atom_notes={3: "N3"})
    assert noted != plain
    assert not flat.GetAtomWithIdx(3).HasProp("atomNote")
    assert render_png(flat, 200, 150) == plain  # and the next drawing is unchanged

    three_d = Chem.AddHs(flat)
    AllChem.EmbedMolecule(three_d, randomSeed=1)
    heavy = list(range(flat.GetNumAtoms()))
    hydrogens = list(range(flat.GetNumAtoms(), three_d.GetNumAtoms()))
    order = [i for pair in zip(hydrogens, heavy, strict=False) for i in pair]
    order += heavy[len(hydrogens) :] + hydrogens[len(heavy) :]
    mixed = Chem.RenumberAtoms(three_d, order)
    nitrogen = next(a.GetIdx() for a in mixed.GetAtoms() if a.GetSymbol() == "N")
    hydrogen = next(a.GetIdx() for a in mixed.GetAtoms() if a.GetSymbol() == "H")
    drawn = depiction_mol(mixed)
    notes = drawn_notes(drawn, {nitrogen: f"N{nitrogen}", hydrogen: "H"})
    assert [drawn.GetAtomWithIdx(a).GetSymbol() for a in notes] == ["N"]
    assert list(notes.values()) == [f"N{nitrogen}"]  # the hydrogen is not drawn and drops out
