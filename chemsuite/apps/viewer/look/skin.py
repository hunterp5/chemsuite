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
"""One surface as it is drawn: built over some atoms, cut to what lies near a ligand, drawn
solid, as a wire frame or as dots, and colored.

A surface kept only near some points (a pocket's wall) is a piece of the whole protein's: it is
built from the atoms near enough to shape that piece, not from all of them, and then cut
(:func:`build`), so a pocket in a large protein takes no longer than one in a small one.
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import partial

import numpy as np
from scipy.spatial import cKDTree

from ..structure.model import Structure
from . import colors as schemes
from . import electrostatics, legend
from . import mesh as meshes
from .surface import SurfaceOptions
from .surface import build as build_surface

#: how see-through a surface is drawn (0 opaque, 1 invisible), and the choices offered
TRANSPARENCY = 0.4
TRANSPARENCIES = (0.0, 0.2, 0.4, 0.6, 0.8)
#: the scheme for one color over the whole surface
FLAT = "flat"
FLAT_RGB = (0.85, 0.85, 0.85)
#: the scheme for the electrostatic potential, per vertex
ELECTROSTATICS = "electrostatics"
#: how far (Å) a cut surface reaches from what it was cut around, and the choices
REACH = 5.0
REACHES = (3.0, 5.0, 8.0, 12.0)
#: how a surface is drawn: filled, as its wire frame, or as dots
SOLID, MESH, DOTS = "solid", "mesh", "dots"
STYLES = {SOLID: "Solid", MESH: "Mesh", DOTS: "Dots"}
#: Å past a cut surface's reach, besides the probe's width twice over, that an atom can still
#: shape it from: the largest atom's radius, the smoothing and a grid step
MARGIN = 4.0


def valid_scheme(scheme: object) -> bool:
    return scheme in schemes.SCHEMES or scheme in (FLAT, ELECTROSTATICS)


def build(
    structure: Structure,
    atoms: np.ndarray,
    model: int,
    options: SurfaceOptions,
    near: np.ndarray | None = None,
    reach: float = REACH,
) -> meshes.Mesh:
    """The surface of *atoms* (indices), or its part within *reach* Å of the points *near*."""
    if near is None or not len(near):
        return build_surface(structure, atoms, model, options)
    atoms = np.asarray(atoms, np.int64)
    if not len(atoms):
        return meshes.Mesh.empty()
    away, _ = cKDTree(near).query(structure.xyz(model)[atoms])
    shaping = atoms[away <= reach + 2 * options.probe + MARGIN]
    cut = partial(meshes.carve, points=near, distance=reach)
    return build_surface(structure, shaping, model, options, cut)


def potential(
    structure: Structure, mesh: meshes.Mesh, model: int, active: np.ndarray
) -> np.ndarray:
    """The electrostatic potential at each vertex of *mesh*."""
    return electrostatics.surface_potential(structure, mesh, model, active).values


def drawn(mesh: meshes.Mesh, style: str) -> tuple[meshes.Mesh, np.ndarray | None]:
    """*mesh* in its *style*, and each drawn vertex's in it (None: the same). A wire frame is
    drawn from the mesh itself."""
    return meshes.dotted(mesh) if style == DOTS else (mesh, None)


def look(
    structure: Structure,
    mesh: meshes.Mesh,
    flags: np.ndarray,
    scheme: str,
    rgb: tuple[float, float, float],
    transparency: float,
    values: np.ndarray | None = None,
    own: Mapping[str, legend.RGB] | None = None,
) -> np.ndarray:
    """The look of *mesh*, owned by *structure*'s atoms: *scheme*'s colors (*rgb* when FLAT; by
    ELECTROSTATICS, those of *values*, the potential per vertex, and zero's without them), at
    its transparency, with each owner's *flags*. *own* are colors to use in place of the
    scheme's, by their keys in its legend (:mod:`.legend`)."""
    own = own or {}
    if scheme in schemes.SCHEMES:
        colors = legend.color(structure, scheme, own)
    else:
        colors = np.ones((structure.n_atoms, 4), np.float32)
        if scheme == FLAT:
            colors[:, :3] = rgb
        elif legend.MID in own:
            colors[:, :3] = own[legend.MID]  # until the potential arrives
    colors[:, 3] = 1.0 - transparency
    out = meshes.look(mesh, colors, flags)
    if scheme == ELECTROSTATICS and values is not None:
        out[:, :3] = electrostatics.color(values, legend.with_own(electrostatics.RAMP, own))
    return out
