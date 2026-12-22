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
"""One surface: cut near a ligand from only the atoms that shape it, its styles and its colors."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from scipy.spatial import cKDTree

from chemsuite.macromolecule.look import colours, legend, skin, surface
from chemsuite.macromolecule.look import electrostatics as es
from chemsuite.macromolecule.look import mesh as meshes
from chemsuite.macromolecule.look.surface import SurfaceOptions
from chemsuite.macromolecule.structure.select import select

COARSE = SurfaceOptions(quality="coarse")


def _heavy(kinase, text: str) -> np.ndarray:
    return np.flatnonzero(select(kinase, text) & (kinase.element != 1))


@pytest.mark.parametrize("kind", list(surface.KINDS))
def test_a_cut_surface_is_the_whole_ones_piece(kinase, kind) -> None:
    options = SurfaceOptions(kind=kind, quality="coarse")
    atoms = _heavy(kinase, "polymer")
    near = kinase.coords[0][select(kinase, "resn ATP")]
    piece = skin.build(kinase, atoms, 0, options, near, 5.0)
    whole = surface.build(kinase, atoms, 0, options)
    cut = meshes.carve(whole, near, 5.0)
    assert len(piece.triangles) == pytest.approx(len(cut.triangles), rel=0.04)
    corners = whole.vertices[whole.triangles]
    on_it = np.concatenate(
        [whole.vertices, corners.mean(axis=1), (corners[:, 0] + corners[:, 1]) / 2]
    )
    away, _ = cKDTree(on_it).query(piece.vertices)
    # as near as two whole surfaces are whose coarse grids start in different places
    assert np.quantile(away, 0.98) < 1.3 and away.max() < 2.5


def test_a_surface_near_nothing_is_empty(kinase) -> None:
    far = np.array([[900.0, 900.0, 900.0]])
    assert not len(skin.build(kinase, _heavy(kinase, "chain I"), 0, COARSE, far, 5.0).triangles)
    assert not len(skin.build(kinase, np.zeros(0, np.int64), 0, COARSE, far, 5.0).triangles)


def test_the_look_is_by_scheme_flat_or_by_potential(kinase) -> None:
    atoms = _heavy(kinase, "chain I")
    mesh = skin.build(kinase, atoms, 0, COARSE)
    flags = np.zeros(kinase.n_atoms, np.float32)
    by_chain = skin.look(kinase, mesh, flags, colours.CHAIN, skin.FLAT_RGB, 0.2)
    assert by_chain[:, 3] == pytest.approx(0.8)
    assert by_chain[:, :3] == pytest.approx(colours.colour(kinase, colours.CHAIN)[mesh.owner, :3])
    flat = skin.look(kinase, mesh, flags, skin.FLAT, (0.0, 0.5, 1.0), 0.0)
    assert flat[:, :3] == pytest.approx(np.tile([0.0, 0.5, 1.0], (len(mesh), 1)))
    waiting = skin.look(kinase, mesh, flags, skin.ELECTROSTATICS, skin.FLAT_RGB, 0.0)
    assert (waiting[:, :3] == 1).all()
    values = skin.potential(kinase, mesh, 0, np.ones(kinase.n_atoms, bool))
    colored = skin.look(kinase, mesh, flags, skin.ELECTROSTATICS, skin.FLAT_RGB, 0.0, values)
    assert colored[:, :3] == pytest.approx(es.colour(values))


def test_dots_know_the_vertices_they_stand_for(kinase) -> None:
    mesh = skin.build(kinase, _heavy(kinase, "chain I"), 0, COARSE)
    assert skin.drawn(mesh, skin.MESH) == (mesh, None)
    dots, source = skin.drawn(mesh, skin.DOTS)
    assert len(source) == len(dots) and (mesh.owner[source] == dots.owner).all()


@pytest.mark.parametrize("scheme", [*colours.SCHEMES, skin.ELECTROSTATICS])
def test_a_legend_says_the_colors_drawn_and_its_own_are_drawn(kinase, scheme) -> None:
    everything = np.ones(kinase.n_atoms, bool)
    mesh = skin.build(kinase, _heavy(kinase, "chain I"), 0, COARSE)
    values = np.linspace(-10, 10, len(mesh))
    values[1] = 0.0
    flags = np.zeros(kinase.n_atoms, np.float32)

    def draw(own):
        return skin.look(kinase, mesh, flags, scheme, skin.FLAT_RGB, 0.0, values, own)[:, :3]

    said = legend.of(kinase, everything, scheme, {})
    assert said.ramp == (scheme in colours.RAMPS or scheme == skin.ELECTROSTATICS)
    if scheme in colours.SCHEMES:
        assert np.array_equal(legend.colour(kinase, scheme, {}), colours.colour(kinase, scheme))
    if not said.ramp:  # every atom's color is one the legend has
        atoms = np.unique(colours.colour(kinase, scheme)[:, :3], axis=0)
        assert {tuple(c) for c in atoms.tolist()} == {e.rgb for e in said.entries}
    own = {e.key: (0.0, 1.0, 0.0) for e in said.entries}
    before = draw({})
    assert np.allclose(draw(own), (0.0, 1.0, 0.0))
    assert np.array_equal(draw({}), before)  # nothing shared was changed
    again = legend.of(kinase, everything, scheme, own)
    assert {e.rgb for e in again.entries} == {(0.0, 1.0, 0.0)}


def test_a_legend_lists_only_what_is_covered(kinase) -> None:
    peptide = np.zeros(kinase.n_atoms, bool)
    peptide[_heavy(kinase, "chain I and polymer")] = True
    assert [e.title for e in legend.of(kinase, peptide, colours.CHAIN, {}).entries] == ["Chain I"]
    elements = [e.title for e in legend.of(kinase, peptide, colours.ELEMENT, {}).entries]
    assert elements[0] == "C (Chain I)" and {"N", "O"} <= set(elements)


def test_small_b_factors_are_not_rounded_away(kinase) -> None:
    scores = replace(kinase, b=np.linspace(0, 1, kinase.n_atoms, dtype=np.float32))
    said = legend.of(scores, np.ones(kinase.n_atoms, bool), colours.B_FACTOR, {})
    assert [e.title for e in said.entries] == ["Low (0.05)", "0.5", "High (0.95)"]


def test_chains_of_one_label_are_one_entry(kinase) -> None:
    twins = replace(kinase, chain_name=np.full_like(kinase.chain_name, "A"))
    said = legend.of(twins, np.ones(kinase.n_atoms, bool), colours.CHAIN, {})
    assert [e.title for e in said.entries] == ["Chain A"]
