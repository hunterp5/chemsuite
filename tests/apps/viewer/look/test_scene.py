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
"""What the protein view draws: styles, geometry, look, colors and picking."""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.ligands import poses
from chemsuite.apps.viewer.look import colors, scene
from chemsuite.apps.viewer.look.pick import ScreenPicker
from chemsuite.apps.viewer.structure.model import ION, LIGAND, WATER, Structure
from chemsuite.apps.viewer.structure.select import select
from chemsuite.chem.molview.camera import Camera
from chemsuite.chem.molview.pick import pick_sphere


def test_default_styles(kinase: Structure, nmr: Structure) -> None:
    styles = scene.default_styles(kinase)
    assert (styles[kinase.atom_kind == WATER] == scene.HIDDEN).all()
    assert (styles[kinase.atom_kind == LIGAND] == scene.STICK).all()
    assert (styles[select(kinase, "protein")] == scene.WIRE).all()
    nmr_styles = scene.default_styles(nmr)
    polar = select(nmr, "hydrogen and name H")  # backbone amide hydrogens stay
    assert (nmr_styles[polar] == scene.WIRE).all()
    assert (nmr_styles[select(nmr, "hydrogen and name HA")] == scene.HIDDEN).all()


def test_only_the_shown_alternate_location_is_drawn(lysozyme: Structure) -> None:
    styles = scene.default_styles(lysozyme)
    assert not (styles[~lysozyme.active()] != scene.HIDDEN).any()


def test_geometry_draws_shown_atoms_and_bonds_between_them(kinase: Structure) -> None:
    styles = scene.default_styles(kinase)
    geometry = scene.geometry(kinase, styles)
    assert np.array_equal(geometry.atoms, np.flatnonzero(styles != scene.HIDDEN))
    assert np.allclose(geometry.spheres[:, :3], kinase.coords[0][geometry.atoms])
    ends = kinase.bonds[geometry.bonds]
    assert np.array_equal(ends, geometry.ends)
    assert (styles[ends] != scene.HIDDEN).all()
    # every bond drawn; a double bond's two sticks sit either side of it
    shown = np.flatnonzero((styles[kinase.bonds] != scene.HIDDEN).all(axis=1))
    assert np.array_equal(np.unique(geometry.bonds), shown)
    for bond in np.unique(geometry.bonds).tolist():
        rows = np.flatnonzero(geometry.bonds == bond)
        a, b = kinase.coords[0][kinase.bonds[bond]]
        assert np.allclose(geometry.cylinders[rows, :3].mean(axis=0), a, atol=1e-4)
        assert np.allclose(geometry.cylinders[rows, 4:7].mean(axis=0), b, atol=1e-4)
    # the ligand as sticks: joints as wide as its bonds, but for ATP's three P=O oxygens;
    # ions are visible balls
    ligand = np.isin(geometry.atoms, np.flatnonzero(kinase.atom_kind == LIGAND))
    radii = geometry.spheres[ligand, 3]
    assert np.allclose(radii[radii > 0], 0.15) and (radii == 0).sum() == 3
    ion = np.isin(geometry.atoms, np.flatnonzero(kinase.atom_kind == ION))
    assert ion.sum() == 2 and (geometry.spheres[ion, 3] > 0.5).all()


def _doubles(s: Structure, orders: np.ndarray, residue: int) -> list[set[str]]:
    inside = np.zeros(s.n_atoms, bool)
    inside[s.atoms_of(residue)] = True
    rows = np.flatnonzero(inside[s.bonds].all(axis=1) & (orders == 2))
    return [{str(s.name[a]), str(s.name[b])} for a, b in s.bonds[rows].tolist()]


def test_aromatic_rings_are_drawn_in_a_kekule_form(kinase: Structure) -> None:
    """Rings alternate single and double bonds; a pyrrole-type N (Trp's NE1) takes none, and
    where an unprotonated His has a ring atom left over it is a nitrogen, not a carbon."""
    s = kinase
    orders = scene.drawn_orders(s)
    assert set(np.unique(orders).tolist()) <= {1, 2, 3}
    assert (orders[s.order == 2] == 2).all()
    for name, ring_doubles in (("PHE", 3), ("TYR", 3), ("TRP", 4), ("HIS", 2)):
        residue = int(np.flatnonzero(s.res_name == name)[0])
        ring = [d for d in _doubles(s, orders, residue) if d != {"C", "O"}]
        assert len(ring) == ring_doubles, (name, ring)
        touched = set().union(*ring)
        if name == "TRP":
            assert "NE1" not in touched
        if name == "HIS":
            assert {"CG", "CD2", "CE1"} <= touched  # the carbons all double-bonded


def test_double_bonds_are_two_cylinders_in_sticks_and_in_wire(kinase: Structure) -> None:
    orders = scene.drawn_orders(kinase)
    wires = scene.geometry(kinase, np.full(kinase.n_atoms, scene.WIRE, np.uint8))
    sticks = scene.geometry(kinase, np.full(kinase.n_atoms, scene.STICK, np.uint8))
    assert len(sticks.cylinders) == len(kinase.bonds) + int((orders == 2).sum()) + 2 * int(
        (orders == 3).sum()
    )
    double = int(np.flatnonzero(orders == 2)[0])
    assert np.array_equal(wires.bonds, sticks.bonds)  # a focused pocket's residues are wire
    thin = np.flatnonzero(wires.bonds == double)
    gap = np.linalg.norm(wires.cylinders[thin[0], :3] - wires.cylinders[thin[1], :3])
    assert gap > 4 * wires.cylinders[thin[0], 3]  # clear space between the two lines
    rows = np.flatnonzero(sticks.bonds == double)
    assert len(rows) == 2
    assert (sticks.cylinders[rows, 3] < 0.15).all()  # thinner than a single stick
    apart = np.linalg.norm(sticks.cylinders[rows[0], :3] - sticks.cylinders[rows[1], :3])
    assert apart > 2 * sticks.cylinders[rows[0], 3]  # with a gap between them
    # rounded ends on the double and triple bonds' cylinders alone
    assert np.array_equal(sticks.cylinders[:, 7] == 1, orders[sticks.bonds] > 1)


@pytest.mark.parametrize("style", [scene.WIRE, scene.STICK, scene.BALL_AND_STICK])
def test_an_atom_ending_a_multiple_bond_has_no_loose_ball(style: int) -> None:
    """A carbonyl's O and a nitrile's N are their bonds' rounded ends in wire and stick; they
    can still be picked, and every cylinder reaches the joint at the bond's other end."""
    mol = Chem.MolFromSmiles("N#CCC(=O)O")
    AllChem.EmbedMolecule(mol, randomSeed=7)
    s = poses.from_mol(mol)
    geometry = scene.geometry(s, np.full(s.n_atoms, style, np.uint8))
    assert np.array_equal(geometry.atoms, np.arange(s.n_atoms))
    bare = np.flatnonzero(geometry.spheres[:, 3] == 0).tolist()
    assert bare == ([] if style == scene.BALL_AND_STICK else [0, 4])  # not the hydroxyl O
    assert (geometry.pick_radii >= scene.MIN_PICK_RADIUS).all()
    for row, (a, b) in zip(geometry.cylinders, geometry.ends.tolist(), strict=True):
        for atom, end in ((a, row[:3]), (b, row[4:7])):
            if atom not in bare:
                off = np.linalg.norm(end - geometry.spheres[atom, :3])
                assert off - row[3] < geometry.spheres[atom, 3]


def test_a_multiple_bond_keeps_its_joint_where_another_bond_is_drawn(kinase: Structure) -> None:
    """Only the drawn bonds count: a C=O drawn alone has no ball at either end."""
    orders = scene.drawn_orders(kinase)
    names = kinase.name[kinase.bonds]
    bond = int(np.flatnonzero((orders == 2) & (names == ["C", "O"]).all(axis=1))[0])
    styles = np.zeros(kinase.n_atoms, np.uint8)
    styles[kinase.bonds[bond]] = scene.STICK
    assert (scene.geometry(kinase, styles).spheres[:, 3] == 0).all()
    styles[:] = scene.STICK
    carbon, oxygen = kinase.bonds[bond]
    radii = scene.geometry(kinase, styles).spheres[:, 3]
    assert radii[carbon] == pytest.approx(0.15) and radii[oxygen] == 0


def test_spacefill_atoms_have_no_bonds_and_hidden_atoms_nothing(crambin) -> None:
    styles = np.full(crambin.n_atoms, scene.SPACEFILL, np.uint8)
    styles[:10] = scene.HIDDEN
    geometry = scene.geometry(crambin, styles)
    assert len(geometry.cylinders) == 0
    assert len(geometry.spheres) == crambin.n_atoms - 10
    assert scene.geometry(crambin, np.zeros(crambin.n_atoms, np.uint8)).spheres.shape == (0, 4)


def test_look_rows_follow_the_geometry(kinase: Structure) -> None:
    geometry = scene.geometry(kinase, scene.default_styles(kinase))
    rgba = colors.color(kinase)
    selected = select(kinase, "ligand")
    flags = scene.flags(kinase.n_atoms, selected=selected, ghost=select(kinase, "chain I"))
    spheres = scene.sphere_look(geometry, rgba, flags)
    assert spheres.shape == (len(geometry.atoms), scene.SPHERE_LOOK_FLOATS)
    assert np.allclose(spheres[:, :4], rgba[geometry.atoms])
    assert set(np.unique(spheres[:, 4])) == {0.0, scene.SELECTED, scene.GHOST}
    cylinders = scene.cylinder_look(geometry, rgba, flags)
    assert np.allclose(cylinders[:, 0:4], rgba[geometry.ends[:, 0]])
    assert np.allclose(cylinders[:, 9], flags[geometry.ends[:, 1]])


@pytest.mark.parametrize("scheme", list(colors.SCHEMES))
def test_every_scheme_colors_every_atom(kinase: Structure, scheme: str) -> None:
    rgba = colors.color(kinase, scheme)
    assert rgba.shape == (kinase.n_atoms, 4) and rgba.dtype == np.float32
    assert (rgba >= 0).all() and (rgba <= 1).all()


def test_ligand_carbons_stand_out_from_the_protein(kinase: Structure) -> None:
    rgba = colors.color(kinase)
    ligand_carbon = rgba[select(kinase, "ligand and elem C")]
    protein_carbon = rgba[select(kinase, "protein and elem C")]
    assert np.allclose(ligand_carbon[:, :3], colors.LIGAND_CARBON)

    def saturation(rgba: np.ndarray) -> np.ndarray:
        return rgba[:, :3].max(axis=1) - rgba[:, :3].min(axis=1)

    assert (saturation(ligand_carbon) > saturation(protein_carbon).max() + 0.2).all()
    oxygen = rgba[select(kinase, "elem O")]
    assert (oxygen[:, 0] > 0.9).all() and (oxygen[:, 1] < 0.2).all()


def test_the_screen_picker_agrees_with_ray_testing_every_sphere(kinase: Structure) -> None:
    geometry = scene.geometry(kinase, scene.default_styles(kinase))
    centers, radii = geometry.spheres[:, :3].astype(float), geometry.pick_radii.astype(float)
    camera = Camera()
    camera.orient(centers, 1.25)
    camera.fit(centers, radii, 1.25)
    width, height = 500, 400
    picker = ScreenPicker(camera, centers, radii, width, height)
    rng = np.random.default_rng(3)
    hits = 0
    for x, y in rng.uniform((0, 0), (width, height), size=(300, 2)):
        origin, direction = camera.ray(x, y, width, height)
        expected = pick_sphere(origin, direction, centers, radii)
        assert picker.pick(x, y) == (-1 if expected is None else expected)
        hits += expected is not None
    assert hits > 50


def test_the_picker_ignores_what_the_slab_cuts_away(crambin: Structure) -> None:
    geometry = scene.geometry(crambin, np.full(crambin.n_atoms, scene.SPACEFILL, np.uint8))
    centers, radii = geometry.spheres[:, :3].astype(float), geometry.pick_radii.astype(float)
    camera = Camera()
    camera.fit(centers, radii, 1.0)
    whole = ScreenPicker(camera, centers, radii, 300, 300)
    front = whole.pick(150, 150)
    _, depth = camera.project(centers[front : front + 1], 300, 300)
    cut = ScreenPicker(camera, centers, radii, 300, 300, slab=(float(depth[0]) + 1.0, 1e9))
    assert cut.pick(150, 150) not in (front, -1)


def test_another_model_moves_the_drawing_and_keeps_the_look(nmr: Structure) -> None:
    from chemsuite.apps.viewer.look.display import Display, compose

    shown = Display("1D3Z", "1D3Z", nmr)
    shown.show(np.ones(nmr.n_atoms, bool), scene.STICK)
    shown.selected[:40] = True
    before = compose([shown])
    assert len(before.geometry.atoms)
    assert shown.set_model(1)
    after = compose([shown])
    atoms = after.geometry.atoms
    assert np.allclose(after.geometry.spheres[:, :3], nmr.xyz(1)[atoms])
    assert not np.allclose(before.geometry.spheres[:, :3], after.geometry.spheres[:, :3])
    assert not np.allclose(before.cartoon.vertices, after.cartoon.vertices)
    assert np.array_equal(before.sphere_look, after.sphere_look)  # colors and selection stay
    assert np.allclose(after.pick_centers, nmr.xyz(1)[after.pick_atoms])
    assert not shown.set_model(1) and not shown.set_model(2) and not shown.set_model(-1)


def test_colors_given_by_hand_are_saved(kinase: Structure) -> None:
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1ATP", "1ATP", kinase)
    ligand = select(kinase, "ligand")
    chain = select(kinase, "chain E and resi 50-60")
    shown.color(ligand, (1.0, 0.0, 0.5))
    shown.color_by(colors.CHAIN, chain)
    again = Display("1ATP", "1ATP", kinase)
    again.set_state(shown.state())
    assert np.allclose(again.colors[:, :3], shown.colors[:, :3], atol=0.5 / 255)
    assert np.array_equal(again.colors[:, 3], shown.colors[:, 3])
    plain = Display("1ATP", "1ATP", kinase)
    assert set(plain.state()["custom_colours"][::2]) == {-1}  # nothing given: one short run
    again.set_state({**shown.state(), "custom_colours": [5, 3]})  # does not fit: ignored
    assert np.allclose(again.colors, plain.colors)


def test_the_model_shown_is_saved_and_a_bad_one_is_ignored(nmr: Structure) -> None:
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1D3Z", "1D3Z", nmr)
    shown.set_model(1)
    again = Display("1D3Z", "1D3Z", nmr)
    again.set_state(shown.state())
    assert again.model == 1
    for bad in (7, -1, "1", None):
        again.set_state({**shown.state(), "model": bad})
        assert again.model == 0


def test_a_deferring_display_keeps_the_last_result_until_the_new_one_arrives(kinase) -> None:
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1ATP", "1ATP", kinase, deferred=True)
    assert shown.pending() == []  # the cartoon of 350 residues is quick: built inline
    assert len(shown.cartoon_mesh().triangles)
    ligand = kinase.atom_kind == LIGAND
    shown.show_interactions(ligand)
    (first,) = shown.pending()
    assert first.part == "interactions"
    built = first()
    assert shown.accept("interactions", first.version, built) and shown.pending() == []
    shown.show_interactions(ligand)
    (second,) = shown.pending()
    assert not shown.accept("interactions", first.version, built)  # stale: dropped
    assert shown.accept("interactions", second.version, second())


def test_without_deferring_everything_is_built_at_once(kinase) -> None:
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1ATP", "1ATP", kinase)
    shown.show_interactions(kinase.atom_kind == LIGAND)
    assert shown.pending() == []


def test_deferred_work_reads_copies_taken_when_it_was_handed_out(kinase) -> None:
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1ATP", "1ATP", kinase, deferred=True)
    shown.show_interactions(kinase.atom_kind == LIGAND)
    (build,) = shown.pending()
    query = build.args[1].copy()
    shown.query[:] = False
    assert np.array_equal(build.args[1], query) and len(build())


def test_hydrogens_are_saved_and_bad_ones_ignored(nmr: Structure) -> None:
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1D3Z", "1D3Z", nmr)
    shown.show_hydrogens("all")
    again = Display("1D3Z", "1D3Z", nmr)
    again.set_state(shown.state())
    assert again.hydrogens == "all"
    again.set_state({**shown.state(), "hydrogens": "some"})
    assert again.hydrogens == "polar"


def test_a_hydrogen_is_drawn_as_its_atom_is(nmr: Structure) -> None:
    styles = np.full(nmr.n_atoms, scene.HIDDEN, np.uint8)
    amide = select(nmr, "resi 5 and name N")
    styles[amide] = scene.SPACEFILL
    shown = scene.shown_styles(nmr, styles, nmr.active(), "polar")
    assert (shown[select(nmr, "resi 5 and name H")] == scene.SPACEFILL).all()
    assert (shown[select(nmr, "resi 5 and name HA")] == scene.HIDDEN).all()


def test_the_protein_s_own_interactions_are_a_part_of_their_own(kinase) -> None:
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1ATP", "1ATP", kinase, deferred=True)
    shown.show_protein_interactions(np.ones(kinase.n_atoms, bool))
    (first,) = shown.pending()
    assert first.part == "protein_interactions"
    assert shown.accept(first.part, first.version, first()) and shown.pending() == []
    shown.show_interactions(kinase.atom_kind == LIGAND)  # the ligand's: the protein's still hold
    assert [b.part for b in shown.pending()] == ["interactions"]
    shown.touch("interactions")  # the structure moved: both are out of date
    assert [b.part for b in shown.pending()] == ["interactions", "protein_interactions"]
    assert not shown.accept(first.part, first.version, first())


def test_what_is_drawn_of_the_protein_s_own_interactions(kinase) -> None:
    from chemsuite.apps.viewer.ligands import interactions as it
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1ATP", "1ATP", kinase)
    shown.show_protein_interactions(np.ones(kinase.n_atoms, bool))
    found = shown.interactions()
    assert len(found) and not np.isin(found.kind, list(shown.hidden_kinds)).any()
    assert not it.between_backbones(kinase, found).any()
    shown.backbone_hbonds = True
    every = shown.interactions()
    assert it.between_backbones(kinase, every).any() and len(every) > len(found)
    # a residue's, shown both ways, are drawn once
    shown.show_interactions(select(kinase, "chain E and resi 72"))
    keys = shown.interactions().keys(kinase.n_atoms)
    assert len(np.unique(keys)) == len(keys)
    shown.show_interactions(None)
    # a faded end leaves a contact out
    shown.ghost = ~select(kinase, "chain E and resi 40-100")
    near = shown.interactions()
    assert 0 < len(near) < len(every)
    assert not (shown.ghost[near.a] | shown.ghost[near.b]).any()


def test_the_protein_s_own_interactions_are_saved_and_kept_through_an_edit(kinase) -> None:
    from chemsuite.apps.viewer.look.display import Display

    shown = Display("1ATP", "1ATP", kinase)
    shown.show_protein_interactions(select(kinase, "chain E and resi 40-100"))
    shown.backbone_hbonds = True
    again, edited = (Display("1ATP", "1ATP", kinase) for _ in range(2))
    again.set_state(shown.state())
    edited.carry(shown)
    for other in (again, edited):
        assert other.backbone_hbonds and np.array_equal(other.protein_query, shown.protein_query)
        assert len(other.interactions()) == len(shown.interactions())


def test_a_clash_is_drawn_on_wider_dashes(kinase) -> None:
    from chemsuite.apps.viewer.ligands import interactions as it
    from chemsuite.apps.viewer.look.display import CLASH_DASH_RADIUS, _dashes

    ends = (np.zeros((1, 3)), np.array([[3.0, 0.0, 0.0]]))
    plain = _dashes(*ends, np.array([it.HBOND]))
    clash = _dashes(*ends, np.array([it.CLASH]))

    def width(mesh) -> float:
        return float(np.abs(mesh.vertices[:, 1:3]).max())

    assert width(clash) == pytest.approx(CLASH_DASH_RADIUS, abs=1e-5)
    assert width(plain) < width(clash)
    both = _dashes(np.zeros((2, 3)), np.array([[3.0, 0, 0], [0, 3.0, 0]]),
                   np.array([it.HBOND, it.CLASH]))  # fmt: skip
    assert set(np.unique(both.owner).tolist()) == {0, 1}  # each vertex still owns its line
