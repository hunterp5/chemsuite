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
"""A pharmacophore drawn in the pocket: the spheres, the cones and their look."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.viewer.look import mesh as meshes
from chemsuite.apps.viewer.look.pharmacophore import (
    CONE_LENGTH,
    EXCLUSION_ALPHA,
    EXCLUSIONS,
    FEATURE_ALPHA,
    NO_OWNER,
    Shown,
    drawn,
)
from chemsuite.apps.viewer.look.scene import SELECTED
from chemsuite.apps.viewer.pharmacophore.model import (
    ACCEPTOR,
    COLORS,
    HYDROPHOBE,
    Exclusion,
    Feature,
    Hypothesis,
)

HYPOTHESIS = Hypothesis(
    features=(
        Feature.make(ACCEPTOR, (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), tolerance=1.0),
        Feature.make(HYDROPHOBE, (6.0, 0.0, 0.0), tolerance=1.4),
    ),
    exclusions=(Exclusion.make((0.0, 6.0, 0.0), 1.2),),
)


def _volume(mesh: meshes.Mesh) -> float:
    """The signed volume the mesh encloses: positive when its triangles face outward."""
    t = mesh.triangles.astype(np.int64)
    a, b, c = mesh.positions[t[:, 0]], mesh.positions[t[:, 1]], mesh.positions[t[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6)


def test_an_icosphere_is_watertight_round_and_faces_outward() -> None:
    points, faces = meshes.unit_sphere(1)
    assert len(points) == 42 and len(faces) == 80
    assert np.allclose(np.linalg.norm(points, axis=1), 1.0)
    ball = meshes.spheres([[0.0, 0.0, 0.0]], [2.0], divisions=3)
    assert meshes.open_edges(ball) == 0
    assert np.allclose(np.linalg.norm(ball.positions, axis=1), 2.0, atol=1e-5)
    assert np.allclose(np.linalg.norm(ball.normals, axis=1), 1.0, atol=1e-6)
    outward = np.einsum("ij,ij->i", ball.normals, ball.positions)
    assert (outward > 0).all()
    assert _volume(ball) == np.float32(np.float32(_volume(ball)))  # a number, not a NaN
    assert 4 / 3 * np.pi * 8 * 0.95 < _volume(ball) < 4 / 3 * np.pi * 8


def test_spheres_are_made_one_per_centre_and_own_it() -> None:
    two = meshes.spheres([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]], [1.0, 3.0], divisions=0)
    assert len(two) == 24 and sorted(np.unique(two.owner)) == [0, 1]
    first = two.positions[two.owner == 0]
    second = two.positions[two.owner == 1]
    assert np.allclose(np.linalg.norm(first, axis=1), 1.0, atol=1e-6)
    assert np.allclose(np.linalg.norm(second - [10.0, 0.0, 0.0], axis=1), 3.0, atol=1e-5)
    assert not len(meshes.spheres([], []))


def test_a_cone_stands_on_its_base_points_at_its_tip_and_holds_its_volume() -> None:
    cone = meshes.cones([[0.0, 0.0, 0.0]], [[0.0, 0.0, 3.0]], [1.0], sides=24)
    assert np.allclose(cone.positions[:, 2].min(), 0.0) and cone.positions[:, 2].max() == 3.0
    assert np.allclose(np.linalg.norm(cone.normals, axis=1), 1.0, atol=1e-6)
    exact = np.pi * 1.0**2 * 3.0 / 3
    assert exact * 0.97 < _volume(cone) < exact  # a 24-gon, so just under the circle's
    assert sorted(np.unique(cone.owner)) == [0]


def test_a_cone_with_no_length_is_left_out_without_moving_the_others() -> None:
    cones = meshes.cones(
        [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]], [[0.0, 0.0, 0.0], [1.0, 1.0, 2.0]], [1.0, 0.5]
    )
    assert sorted(np.unique(cones.owner)) == [1]  # the second cone keeps its own number
    assert not len(meshes.cones([], [], []))


def test_a_pharmacophore_is_drawn_as_spheres_and_a_cone_owned_by_no_atom() -> None:
    mesh, look = drawn([Shown("h1", HYPOTHESIS)])
    assert len(mesh) == len(look) and look.shape[1] == meshes.LOOK_FLOATS
    assert (mesh.owner == NO_OWNER).all()  # the view's hover can never light a feature
    # three spheres (two features, one exclusion volume) and one cone on the acceptor
    assert len(mesh) == 3 * len(meshes.unit_sphere(2)[0]) + 2 * meshes.CONE_SIDES + 2
    reach = np.linalg.norm(mesh.positions - [0.0, 0.0, 0.0], axis=1).max()
    assert reach > CONE_LENGTH  # the cone leaves the acceptor's sphere
    colors = np.unique(look[:, :4], axis=0)

    def has(rgba) -> bool:
        return bool(np.isclose(colors, np.array(rgba, np.float32), atol=1e-6).all(axis=1).any())

    assert has((*COLORS[ACCEPTOR], FEATURE_ALPHA))
    assert has((*COLORS[HYDROPHOBE], FEATURE_ALPHA))
    assert np.isclose(colors[:, 3], EXCLUSION_ALPHA, atol=1e-6).any()
    assert has((*COLORS[ACCEPTOR], 1.0))  # the cone is solid
    assert not look[:, 4].any()  # nothing is selected


def test_a_feature_whose_direction_is_switched_off_keeps_its_sphere_and_loses_its_cone() -> None:
    from dataclasses import replace

    from chemsuite.apps.viewer.pharmacophore.model import ANY_DIRECTION

    with_cone, _ = drawn([Shown("h1", HYPOTHESIS)])
    off = replace(HYPOTHESIS, features=(
        replace(HYPOTHESIS.features[0], angle=ANY_DIRECTION), HYPOTHESIS.features[1],
    ))  # fmt: skip
    mesh, look = drawn([Shown("h1", off)])
    assert len(mesh) == len(with_cone) - (2 * meshes.CONE_SIDES + 2)
    assert len(mesh) == 3 * len(meshes.unit_sphere(2)[0])  # the three spheres, no cone
    assert len(mesh) == len(look)


def test_a_hidden_feature_and_a_hidden_hypothesis_are_not_drawn() -> None:
    whole, _ = drawn([Shown("h1", HYPOTHESIS)])
    part, _ = drawn([Shown("h1", HYPOTHESIS, frozenset({0}))])
    assert len(part) < len(whole)  # the acceptor's sphere and its cone have gone
    assert not len(drawn([])[0]) and drawn([])[1].shape == (0, meshes.LOOK_FLOATS)


def test_the_selected_feature_is_lit_through_the_look_and_not_the_mesh() -> None:
    mesh, look = drawn([Shown("h1", HYPOTHESIS)], selected=[("h1", 0)])
    plain, _ = drawn([Shown("h1", HYPOTHESIS)])
    assert len(mesh) == len(plain)  # selecting rebuilds the same mesh, only the look changes
    assert sorted(np.unique(look[:, 4])) == [0.0, SELECTED]
    lit = look[:, 4] == SELECTED
    # the acceptor's sphere and its cone light up: nothing else does
    assert np.allclose(np.unique(np.round(look[lit, :3], 3), axis=0), np.array(COLORS[ACCEPTOR]))
    _, others = drawn([Shown("h1", HYPOTHESIS)], selected=[("h1", EXCLUSIONS)])
    assert others[:, 4].any() and (others[:, 4] == SELECTED).sum() < lit.sum()
    _, none = drawn([Shown("h1", HYPOTHESIS)], selected=[("h2", 0)])
    assert not none[:, 4].any()  # another hypothesis's selection lights nothing here


def _annotated():
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from chemsuite.apps.viewer.pharmacophore.annotate import annotate

    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)Nc1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    return annotate(Chem.RemoveHs(mol))


def test_annotation_points_show_around_their_atom_and_projected_ones_are_small() -> None:
    from chemsuite.apps.viewer.look.pharmacophore import (
        ANNOTATION_MARGIN,
        ANNOTATION_MIN,
        PROJECTED_RADIUS,
        annotation_radii,
    )

    points = _annotated()
    radii = annotation_radii(points, [0.8] * len(points))  # spacefill-sized atoms
    for point, radius in zip(points, radii, strict=True):
        expected = PROJECTED_RADIUS if point.projected else 0.8 + ANNOTATION_MARGIN
        assert radius == expected
    sticks = annotation_radii(points, [0.1] * len(points))
    assert min(r for p, r in zip(points, sticks, strict=True) if not p.projected) == ANNOTATION_MIN


def test_annotation_points_are_one_mesh_owned_by_no_atom_lit_through_the_look() -> None:
    from chemsuite.apps.viewer.look.pharmacophore import (
        MIXED_RGB,
        annotation_radii,
        annotations_drawn,
    )

    points = _annotated()
    radii = annotation_radii(points, [0.2] * len(points))
    mesh, look = annotations_drawn(points, radii, lit=[0])
    assert len(mesh) == len(look) and (mesh.owner == NO_OWNER).all()
    assert (look[:, 4] == SELECTED).any() and (look[:, 4] == 0.0).any()
    keep = np.array([not p.projected for p in points])
    assert not keep.all()
    plain, _ = annotations_drawn([p for p in points if not p.projected], radii[keep])
    assert len(mesh) > len(plain)  # projected points add spheres and their leashes
    mixed = [p for p in points if len(p.kinds) > 1]
    if mixed:
        rgb = [tuple(np.round(row[:3], 3)) for row in look]
        assert tuple(np.round(np.array(MIXED_RGB, np.float32), 3)) in rgb
    assert tuple(np.round(np.array(COLORS[ACCEPTOR], np.float32), 3)) in {
        tuple(np.round(row[:3], 3)) for row in look
    }
