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
"""How each protein in a view is shown, and all of them as one scene.

A :class:`Display` holds one structure's representation: a style per atom, which residues
show as cartoon and which atoms make up a surface, colours, the selection and the ghosted
atoms, the alternate locations chosen and which model is shown (an NMR model). It builds its
geometry and
meshes only when what they depend on changed (each part has its own version), so a selection
or a colour change rebuilds nothing but the look, and a model change nothing but what depends
on positions.

**A run's frames play over the structure, never inside it** (MD_PLAN, D2). :meth:`Display.play`
keeps them beside it, one position per atom of the structure, and while they play :attr:`xyz`
and :meth:`positioned` give the frame shown; :attr:`structure` stays the document's, so an edit
never writes a trajectory into the document. Tools that act on the structure (minimize, dock)
read ``structure`` and ``model`` and so never run on a frame.

A display that *defers* (the viewer has a way to run work in the background) never builds its
slow parts inline: surfaces, interactions and the cartoon of a large protein. It draws the last
one it accepted while :meth:`Display.pending` hands out the work (a :class:`Build`, whose
arguments are copies taken when it was asked for) and :meth:`Display.accept` takes a result
only if that part has not changed since. Without deferring, everything builds inline, as
scripts and tests want.

:func:`compose` puts the visible displays together for the view: atoms and residues are
numbered one after the other (a display's ``atom_offset`` and ``residue_offset``), so a pick
on the combined scene maps back to its protein with :meth:`Scene.locate`.

Representation state round-trips through :meth:`Display.state` as run-length lists, small
enough for a saved document.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from chemsuite.molview.geometry import HYDROGENS, POLAR_H

from ..chem import interactions as contacts
from ..structure.fetch import holds_plddt
from ..structure.model import AMINO, NUCLEIC, Structure
from . import cartoon as cartoons
from . import colours as schemes
from . import electrostatics
from . import mesh as meshes
from . import scene as scenes
from . import surface as surfaces

#: how see-through a surface is drawn (0 opaque, 1 invisible), and the choices offered
SURFACE_TRANSPARENCY = 0.4
TRANSPARENCIES = (0.0, 0.2, 0.4, 0.6, 0.8)
#: a surface's scheme for one color (``surface_rgb``) over the whole surface
FLAT = "flat"
FLAT_RGB = (0.85, 0.85, 0.85)
#: a surface's scheme for its electrostatic potential, per vertex (the ``potential`` part)
ELECTROSTATICS = "electrostatics"
#: how far (Å) a carved surface reaches from the atoms it was carved around, and the choices
CARVE_DISTANCE = 5.0
CARVE_DISTANCES = (3.0, 5.0, 8.0, 12.0)
#: how a surface is drawn: filled, as its wire frame, or as dots
SOLID, MESH, DOTS = "solid", "mesh", "dots"
SURFACE_STYLES = {SOLID: "Solid", MESH: "Mesh", DOTS: "Dots"}
#: the parts a deferring display builds in the background
DEFERRED = ("surface", "pocket", "interactions", "cartoon", "potential")
#: a cartoon of more residues than this is built in the background
LARGE_CARTOON = 2000
_EMPTY: dict[str, Callable[[], Any]] = {
    "surface": meshes.Mesh.empty,
    "pocket": meshes.Mesh.empty,
    "cartoon": meshes.Mesh.empty,
    "interactions": contacts.Interactions.empty,
    "potential": lambda: electrostatics.Potential(meshes.Mesh.empty(), np.zeros(0, np.float32)),
}


@dataclass(frozen=True, eq=False)
class Build:
    """A part to build off the GUI thread: ``fn(*args)``, safe to call on any thread (the
    structure is immutable and the arguments are copies)."""

    part: str
    version: int
    fn: Callable[..., Any]
    args: tuple

    def __call__(self) -> Any:
        return self.fn(*self.args)


@dataclass(eq=False)
class Display:
    id: str
    name: str
    structure: Structure
    visible: bool = True
    scheme: str = schemes.ELEMENT
    surface_scheme: str = schemes.HYDROPHOBICITY
    altlocs: dict[int, str] = field(default_factory=dict)
    model: int = 0  # which of the structure's coordinate sets is shown
    deferred: bool = False  # slow parts are built through pending() and accept()
    hydrogens: str = POLAR_H  # which hydrogens are drawn: all, polar, none
    transparency: float = SURFACE_TRANSPARENCY  # of the surface
    surface_options: surfaces.SurfaceOptions = surfaces.DEFAULT_OPTIONS  # also the pocket's
    surface_rgb: tuple[float, float, float] = FLAT_RGB  # the surface's color when FLAT
    pocket_transparency: float = SURFACE_TRANSPARENCY
    carve_points: np.ndarray | None = None  # float32 (k, 3): the surface shown near these only
    carve_distance: float = CARVE_DISTANCE
    surface_style: str = SOLID
    pocket_style: str = SOLID
    #: interaction kinds (:mod:`..chem.interactions`) left out of the drawing
    hidden_kinds: frozenset[int] = frozenset()
    #: a run's frames playing over the structure (float32 (k, n, 3), the structure's atom
    #: order), the one shown, the simulated time between two, and the run's key; None when no
    #: run plays
    frames: np.ndarray | None = field(default=None, init=False, repr=False)
    frame: int = field(default=0, init=False)
    frame_ps: float = field(default=0.0, init=False)
    played: str = field(default="", init=False)
    #: whether the document saves what plays (a PCA's mode is not: it is not a run's frames)
    played_saved: bool = field(default=True, init=False)
    #: a saved document's run to play once its frames are read: (run key, frame), or None
    wanted: tuple[str, int] | None = field(default=None, init=False)
    styles: np.ndarray = field(init=False)
    cartoon: np.ndarray = field(init=False)  # bool per residue
    surface: np.ndarray = field(init=False)  # bool per atom
    pocket: np.ndarray = field(init=False)  # bool per atom: the focused pocket's skin
    colours: np.ndarray = field(init=False)  # rgba per atom
    selected: np.ndarray = field(init=False)  # bool per atom
    ghost: np.ndarray = field(init=False)  # bool per atom
    query: np.ndarray = field(init=False)  # bool per atom: whose interactions are shown
    #: bool per atom: left out of calculations (the asset's meta, :mod:`..structure.parts`), so
    #: not drawn or selected; their look is kept for when they are included again
    excluded: np.ndarray = field(init=False)
    _cache: dict = field(default_factory=dict, init=False, repr=False)
    _latest: dict = field(default_factory=dict, init=False, repr=False)  # last built, per part
    _rgba: dict = field(default_factory=dict, init=False, repr=False)  # surface and pocket colors
    #: (whole, how, carved, each carved vertex's in the whole)
    _carved: tuple | None = field(default=None, init=False, repr=False)
    #: per part: (mesh, dots, each dot vertex's in the mesh)
    _dotted: dict = field(default_factory=dict, init=False, repr=False)
    _versions: dict = field(init=False, repr=False)
    _positioned: tuple[int, Structure] | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        s = self.structure
        polymer = np.isin(s.res_kind, (AMINO, NUCLEIC))
        self.cartoon = polymer.copy()
        self.excluded = np.zeros(s.n_atoms, bool)
        self.styles = scenes.default_styles(s, self.located, cartoon=bool(polymer.any()))
        self.surface = np.zeros(s.n_atoms, bool)
        self.pocket = np.zeros(s.n_atoms, bool)
        if self.scheme == schemes.ELEMENT and holds_plddt(s):
            self.scheme = schemes.CONFIDENCE  # a predicted model opens showing its confidence
        self.colours = schemes.colour(s, self.scheme)
        self.selected = np.zeros(s.n_atoms, bool)
        self.ghost = np.zeros(s.n_atoms, bool)
        self.query = np.zeros(s.n_atoms, bool)
        self._versions = {"geometry": 0, "cartoon": 0, "surface": 0, "pocket": 0, "trace": 0,
                          "interactions": 0, "potential": 0}  # fmt: skip

    # what changed
    def touch(self, *parts: str) -> None:
        for part in parts:
            self._versions[part] += 1
            if part == "surface":  # the potential is of the surface's vertices
                self._versions["potential"] += 1

    @property
    def located(self) -> np.ndarray:
        """The atoms at the locations shown (one per atom: :meth:`Structure.active`)."""
        return self.structure.active(self.altlocs)

    @property
    def active(self) -> np.ndarray:
        """The atoms drawn, selected and measured: :attr:`located` less the excluded ones."""
        located = self.located
        return located & ~self.excluded if self.excluded.any() else located

    def set_excluded(self, mask: np.ndarray) -> bool:
        """Leave these atoms out (and only these); False when nothing changed."""
        mask = np.asarray(mask, dtype=bool)
        if np.array_equal(mask, self.excluded):
            return False
        self.excluded = mask.copy()
        self.selected &= ~mask
        self.touch("geometry", "cartoon", "surface", "pocket", "trace", "interactions")
        return True

    @property
    def xyz(self) -> np.ndarray:
        """The positions shown: the frame playing, or else the current model's."""
        if self.frames is not None:
            return self.frames[self.frame]
        return self.structure.xyz(self.model)

    def positioned(self) -> tuple[Structure, int]:
        """The structure at the positions shown, and the model to read: the frame playing as
        a structure of one model, or else the structure and its current model."""
        if self.frames is None:
            return self.structure, self.model
        if self._positioned is None or self._positioned[0] != self.frame:
            self._positioned = (self.frame, self.structure.with_coords(self.frames[self.frame]))
        return self._positioned[1], 0

    @property
    def n_models(self) -> int:
        return self.structure.n_models

    def set_model(self, model: int) -> bool:
        """Show another model; False when it is already shown or out of range. Only what
        depends on positions is rebuilt: colours, styles and the selection stay."""
        if not 0 <= model < self.n_models or model == self.model:
            return False
        self.model = model
        self.touch("geometry", "cartoon", "surface", "pocket", "interactions")
        return True

    # a run's frames
    @property
    def playing(self) -> bool:
        return self.frames is not None

    @property
    def n_frames(self) -> int:
        return 0 if self.frames is None else len(self.frames)

    def play(
        self, frames: np.ndarray, frame_ps: float, key: str, frame: int = 0, *, saved: bool = True
    ) -> None:
        """Play a run's *frames* (k, n, 3) over the structure, showing *frame* (clamped);
        *saved* False keeps it out of the document's state."""
        frames = np.asarray(frames, dtype=np.float32)
        if frames.ndim != 3 or frames.shape[1:] != (self.structure.n_atoms, 3) or not len(frames):
            raise ValueError(f"frames for {self.structure.n_atoms} atoms are (k, n, 3)")
        self.frames, self.frame_ps, self.played = frames, float(frame_ps), key
        self.played_saved = saved
        self.frame = min(max(frame, 0), len(frames) - 1)
        self.wanted, self._positioned = None, None
        self.touch("geometry", "cartoon", "surface", "pocket", "interactions")

    def extend(self, more: np.ndarray) -> bool:
        """Add frames a run has written since; False when none was playing or none came."""
        if self.frames is None or not len(more):
            return False
        self.frames = np.concatenate([self.frames, np.asarray(more, dtype=np.float32)])
        return True

    def set_frame(self, frame: int) -> bool:
        """Show another frame; False when it is already shown, out of range or none plays."""
        if self.frames is None or not 0 <= frame < len(self.frames) or frame == self.frame:
            return False
        self.frame = frame
        self.touch("geometry", "cartoon", "surface", "pocket", "interactions")
        return True

    def stop_playing(self) -> bool:
        """Back to the structure's own positions; False when no run was playing."""
        if self.frames is None:
            return False
        self.frames, self.frame, self.frame_ps, self.played = None, 0, 0.0, ""
        self._positioned = None
        self.touch("geometry", "cartoon", "surface", "pocket", "interactions")
        return True

    # representations
    def show(self, atoms: np.ndarray, style: int) -> None:
        """Show these atoms in ``style`` (HIDDEN hides them); other locations stay hidden."""
        self.styles[atoms & self.active] = style
        self.styles[~self.located] = scenes.HIDDEN
        self.touch("geometry")

    def show_cartoon(self, atoms: np.ndarray, on: bool = True) -> None:
        residues = np.unique(self.structure.residue_of[atoms])
        polymer = np.isin(self.structure.res_kind[residues], (AMINO, NUCLEIC))
        self.cartoon[residues[polymer]] = on
        self.touch("cartoon")

    def show_surface(self, atoms: np.ndarray, on: bool = True) -> None:
        heavy = self.structure.element != 1
        self.surface[atoms & heavy & self.located] = on
        self.touch("surface")

    def show_pocket(self, atoms: np.ndarray | None) -> None:
        """Draw a skin over these atoms (a focused ligand's pocket), or none."""
        heavy = self.structure.element != 1
        pocket = np.zeros(self.structure.n_atoms, bool) if atoms is None else atoms & heavy
        if not np.array_equal(pocket, self.pocket):
            self.pocket = pocket
            self.touch("pocket")

    def show_hydrogens(self, which: str) -> None:
        """Draw all, the polar or no hydrogens (each as its heavy atom is shown)."""
        if which in HYDROGENS and which != self.hydrogens:
            self.hydrogens = which
            self.touch("geometry")

    def surface_alpha(self) -> float:
        return 1.0 - self.transparency

    def surface_colours(self, pocket: bool = False) -> np.ndarray:
        """Per atom, the surface's colors (a pocket's: hydrophobicity) at its alpha; kept, one
        set each for the surface and the pocket, as they change only with the scheme, the flat
        color or the transparency (do not modify)."""
        if pocket:
            key = ("pocket", schemes.HYDROPHOBICITY, None, 1.0 - self.pocket_transparency)
        else:
            # one color: the flat one, or white under an electrostatic potential's colors
            flat = {FLAT: self.surface_rgb, ELECTROSTATICS: (1.0, 1.0, 1.0)}.get(
                self.surface_scheme
            )
            key = ("surface", self.surface_scheme, flat, self.surface_alpha())
        rgba = self._rgba.get(key)
        if rgba is None:
            if key[2] is not None:
                rgba = np.empty((self.structure.n_atoms, 4), np.float32)
                rgba[:, :3] = key[2]
            else:
                rgba = schemes.colour(self.structure, key[1])
            rgba[:, 3] = key[3]
            self._rgba = {key: rgba, **{k: v for k, v in self._rgba.items() if k[0] != key[0]}}
        return rgba

    def colour_surface(self, scheme: str, rgb: tuple[float, float, float] | None = None) -> None:
        """Color the surface by a scheme, or (FLAT) all in *rgb* (the last one, when None)."""
        if scheme in schemes.SCHEMES or scheme in (FLAT, ELECTROSTATICS):
            self.surface_scheme = scheme
            if rgb is not None:
                self.surface_rgb = tuple(float(c) for c in rgb)

    def set_surface_options(self, options: surfaces.SurfaceOptions) -> None:
        """How the surface (and the pocket's skin) is made: rebuilt when it changes."""
        if options != self.surface_options:
            self.surface_options = options
            self.touch("surface", "pocket")

    def carve_surface(self, points: np.ndarray | None, distance: float = CARVE_DISTANCE) -> None:
        """Show the surface only within *distance* Å of *points* (None or none: all of it).
        Carving rebuilds nothing; it cuts the built surface."""
        points = None if points is None else np.asarray(points, np.float32).reshape(-1, 3)
        self.carve_points = points.copy() if points is not None and len(points) else None
        self.carve_distance = float(distance)

    def colour_by(self, scheme: str, atoms: np.ndarray | None = None) -> None:
        coloured = schemes.colour(self.structure, scheme)
        if atoms is None:
            self.scheme = scheme
            self.colours = coloured
        else:
            self.colours[atoms] = coloured[atoms]

    def colour(self, atoms: np.ndarray, rgb: tuple[float, float, float]) -> None:
        self.colours[atoms, :3] = rgb

    def choose_altloc(self, residue: int, letter: str) -> None:
        was = self.located
        for member in self.structure.altloc_members(residue).tolist():
            self.altlocs.pop(member, None)  # one pick for a place, under its first residue
        self.altlocs[int(self.structure.altloc_group[residue])] = letter
        now = self.located
        span = self.structure.altloc_span(residue)  # a group's other residue may now show
        # the newly shown location takes the style its partner had
        for i in range(span.start, span.stop):
            if now[i] and not was[i]:
                twins = np.flatnonzero(
                    (self.structure.name[span] == self.structure.name[i]) & was[span]
                )
                self.styles[i] = self.styles[span.start + twins[0]] if len(twins) else 0
        self.styles[~now] = scenes.HIDDEN
        self.surface &= now
        self.pocket &= now
        self.touch("geometry", "cartoon", "surface", "pocket", "trace", "interactions")

    def show_interactions(self, atoms: np.ndarray | None) -> None:
        """Show the interactions of these atoms with the rest (None: none)."""
        self.query = np.zeros(self.structure.n_atoms, bool) if atoms is None else atoms.copy()
        self.touch("interactions")

    # built parts, cached by version
    def _work(self, part: str) -> tuple[Callable[..., Any], tuple]:
        """What builds a part, with copies of what it reads."""
        s, model = self.positioned()
        if part == "geometry":
            styles = scenes.shown_styles(s, self.styles, self.active, self.hydrogens)
            return scenes.geometry, (s, styles, model)
        if part == "cartoon":
            return cartoons.build, (s, np.flatnonzero(self.cartoon), model, self.active)
        if part in ("surface", "pocket"):
            atoms = (self.surface if part == "surface" else self.pocket) & ~self.excluded
            return surfaces.build, (s, np.flatnonzero(atoms), model, self.surface_options)
        if part == "trace":
            return cartoons.trace, (self.structure, self.active)
        if part == "potential":
            return electrostatics.surface_potential, (s, self._part("surface"), model,
                                                      self.active)  # fmt: skip
        return contacts.find, (s, self.query.copy(), self.active, model)

    def _inline(self, part: str, args: tuple) -> bool:
        """Whether a part is built at once: always unless deferring, and then when it is quick."""
        if not self.deferred or part not in DEFERRED:
            return True
        if part == "cartoon":
            return len(args[1]) <= LARGE_CARTOON
        if part in ("surface", "pocket", "potential"):
            return not len(args[1])
        return False

    def _part(self, part: str) -> Any:
        key = (part, self._versions[part])
        if key in self._cache:
            return self._cache[key]
        fn, args = self._work(part)
        if not self._inline(part, args):
            latest = self._latest.get(part)
            return latest if latest is not None else _EMPTY[part]()
        result = fn(*args)
        self._store(key, result)
        return result

    def _store(self, key: tuple[str, int], result: Any) -> None:
        part = key[0]
        self._cache = {k: v for k, v in self._cache.items() if k[0] != part}
        self._cache[key] = result
        self._latest[part] = result

    def pending(self) -> list[Build]:
        """The deferred parts that are out of date, as work to run in the background."""
        out = []
        for part in DEFERRED:
            if part == "interactions" and not self.query.any():
                continue
            if part == "potential" and not self._potential_due():
                continue
            version = self._versions[part]
            if (part, version) in self._cache:
                continue
            fn, args = self._work(part)
            if not self._inline(part, args):
                out.append(Build(part, version, fn, args))
        return out

    def accept(self, part: str, version: int, result: Any) -> bool:
        """Take a part built in the background; False (dropped) when the part has changed
        since its work was handed out."""
        if version != self._versions[part]:
            return False
        self._store((part, version), result)
        return True

    def geometry(self) -> scenes.Geometry:
        return self._part("geometry")

    def cartoon_mesh(self) -> meshes.Mesh:
        return self._part("cartoon")

    def surface_mesh(self) -> meshes.Mesh:
        """The surface as shown: carved, when it is, from the last one built."""
        return self._carve()[0]

    def _carve(self) -> tuple[meshes.Mesh, np.ndarray | None]:
        """The surface as shown, and each of its vertices' in the whole surface (None when it
        is the whole)."""
        whole = self._part("surface")
        if self.carve_points is None:
            return whole, None
        how = (self.carve_points.tobytes(), self.carve_distance)
        if self._carved is None or self._carved[0] is not whole or self._carved[1] != how:
            carved, used = meshes.carved(whole, self.carve_points, self.carve_distance)
            self._carved = (whole, how, carved, used)
        return self._carved[2], self._carved[3]

    def pocket_mesh(self) -> meshes.Mesh:
        return self._part("pocket")

    def drawn_mesh(self, pocket: bool = False) -> tuple[meshes.Mesh, str]:
        """The surface (or the pocket's skin) and its style, as drawn: a dotted one as its
        dots (kept until the surface changes); a wire frame is drawn from the mesh itself."""
        mesh, style, _source = self._drawn(pocket)
        return mesh, style

    def _drawn(self, pocket: bool) -> tuple[meshes.Mesh, str, np.ndarray | None]:
        """:meth:`drawn_mesh`, and each vertex's in the whole surface (None: the same)."""
        part, style = ("pocket", self.pocket_style) if pocket else ("surface", self.surface_style)
        mesh, source = (self.pocket_mesh(), None) if pocket else self._carve()
        if style != DOTS or not len(mesh):
            return mesh, style, source
        kept = self._dotted.get(part)
        if kept is None or kept[0] is not mesh:
            kept = self._dotted[part] = (mesh, *meshes.dotted(mesh))
        dots, of = kept[1], kept[2]
        return dots, style, of if source is None else source[of]

    def drawn_potential(self, pocket: bool = False) -> np.ndarray | None:
        """Per vertex of the drawn surface, its electrostatic potential when the surface is
        colored by it (0, white, until it is computed); None otherwise."""
        if pocket or self.surface_scheme != ELECTROSTATICS:
            return None
        mesh, _style, source = self._drawn(False)
        whole = self._part("surface")
        found = self._part("potential")
        values = found.values if found.mesh is whole else np.zeros(len(whole), np.float32)
        return values if source is None else values[source]

    def _potential_due(self) -> bool:
        """Whether the potential is wanted and its surface is built (it is of that surface)."""
        if self.surface_scheme != ELECTROSTATICS:
            return False
        return ("surface", self._versions["surface"]) in self._cache

    def set_surface_style(self, style: str, pocket: bool = False) -> None:
        if style in SURFACE_STYLES:
            if pocket:
                self.pocket_style = style
            else:
                self.surface_style = style

    def trace(self) -> tuple[np.ndarray, np.ndarray]:
        """Cartoon residues and their trace atoms (what picks the cartoon)."""
        residues, atoms = self._part("trace")
        shown = self.cartoon[residues]
        return residues[shown], atoms[shown]

    def interactions(self) -> contacts.Interactions:
        """The query's interactions, but for the kinds hidden."""
        if not self.query.any():
            return contacts.Interactions.empty()
        found = self._part("interactions")
        if not self.hidden_kinds or not len(found):
            return found
        keep = ~np.isin(found.kind, list(self.hidden_kinds))
        return contacts.Interactions(found.kind[keep], found.a[keep], found.b[keep],
                                     found.start[keep], found.end[keep],
                                     found.distance[keep])  # fmt: skip

    def flags(self) -> np.ndarray:
        return scenes.flags(self.structure.n_atoms, selected=self.selected, ghost=self.ghost)

    def residue_look(self) -> tuple[np.ndarray, np.ndarray]:
        """Colour and flags per residue, for the cartoon: the trace atom's colour (or the
        residue's first atom's), selected when any of its atoms is."""
        s = self.structure
        colour = self.colours[s.res_start[:-1]].copy()
        residues, atoms = self.trace()
        colour[residues] = self.colours[atoms]
        flags = np.zeros(s.n_residues, np.float32)
        flags[np.unique(s.residue_of[self.selected])] += scenes.SELECTED
        flags[np.unique(s.residue_of[self.ghost])] += scenes.GHOST
        return colour, flags

    # an edited structure
    def carry(self, old: Display) -> None:
        """Take *old*'s look for this display of an edited structure, atom by atom through
        their uids (the run lists of :meth:`state` are by position, which an edit shifts).
        Atoms new to this structure (brought back by an undo) keep the default look; an atom
        whose element changed takes its scheme's colour."""
        s, o = self.structure, old.structure
        self.visible, self.scheme, self.surface_scheme = old.visible, old.scheme, old.surface_scheme
        self.hydrogens, self.transparency = old.hydrogens, old.transparency
        self.surface_options, self.surface_rgb = old.surface_options, old.surface_rgb
        self.pocket_transparency = old.pocket_transparency
        self.carve_points, self.carve_distance = old.carve_points, old.carve_distance
        self.surface_style, self.pocket_style = old.surface_style, old.pocket_style
        self.hidden_kinds = old.hidden_kinds
        self.model = old.model if old.model < self.n_models else 0
        source = o.indices(s.uid)  # each atom's index in the old structure, or -1
        kept = source >= 0
        was = source[kept]
        first = source[s.res_start[:-1]]  # each residue's first atom, in the old structure
        old_residue = np.where(first >= 0, o.residue_of[np.maximum(first, 0)], -1)
        residue_now = {int(r): i for i, r in enumerate(old_residue) if r >= 0}
        self.altlocs = {residue_now[r]: letter for r, letter in old.altlocs.items()
                        if r in residue_now}  # fmt: skip
        carried = old_residue >= 0
        self.cartoon[carried] = old.cartoon[old_residue[carried]]
        self.styles[kept] = old.styles[was]
        self.surface[kept] = old.surface[was]
        self.query[kept] = old.query[was]
        self.selected[kept] = old.selected[was]
        self.colours = schemes.colour(s, self.scheme)
        same = kept.copy()
        same[kept] = s.element[kept] == o.element[was]
        self.colours[same] = old.colours[source[same]]
        self.styles[~self.located] = scenes.HIDDEN
        self.surface &= self.located
        self.touch("geometry", "cartoon", "surface", "pocket", "trace", "interactions")

    # saving
    def state(self) -> dict:
        return {
            "visible": self.visible,
            "scheme": self.scheme,
            "surface_scheme": self.surface_scheme,
            "altlocs": {str(k): v for k, v in self.altlocs.items()},
            "model": self.model,
            **self._played_state(),
            "hydrogens": self.hydrogens,
            "transparency": self.transparency,
            "surface_options": self.surface_options.state(),
            "surface_rgb": list(self.surface_rgb),
            "pocket_transparency": self.pocket_transparency,
            "carve": None if self.carve_points is None else np.round(self.carve_points, 3).tolist(),
            "carve_distance": self.carve_distance,
            "surface_style": self.surface_style,
            "pocket_style": self.pocket_style,
            "styles": runs(self.styles),
            "cartoon": runs(self.cartoon.astype(np.uint8)),
            "surface": runs(self.surface.astype(np.uint8)),
            "interactions": runs(self.query.astype(np.uint8)),
            "hidden_interactions": sorted(self.hidden_kinds),
            "custom_colours": runs(self._custom_colours()),
        }

    def _played_state(self) -> dict:
        """The run playing and its frame, or the one still to be read (saved meanwhile)."""
        if self.played and self.played_saved:
            return {"played": {"run": self.played, "frame": self.frame}}
        if self.wanted is not None:
            return {"played": {"run": self.wanted[0], "frame": self.wanted[1]}}
        return {}

    def _custom_colours(self) -> np.ndarray:
        """Per atom, the colour given by hand as 0xRRGGBB, or -1 where the scheme's shows."""
        own = np.full(self.structure.n_atoms, -1, np.int64)
        scheme = schemes.colour(self.structure, self.scheme)
        changed = np.any(np.abs(self.colours[:, :3] - scheme[:, :3]) > 1e-6, axis=1)
        rgb = np.clip(np.round(self.colours[changed, :3] * 255), 0, 255).astype(np.int64)
        own[changed] = rgb[:, 0] << 16 | rgb[:, 1] << 8 | rgb[:, 2]
        return own

    def set_state(self, state: Mapping) -> None:
        n, r = self.structure.n_atoms, self.structure.n_residues
        self.visible = bool(state.get("visible", True))
        self.altlocs = {int(k): str(v) for k, v in dict(state.get("altlocs", {})).items()}
        model = state.get("model", 0)
        self.model = model if isinstance(model, int) and 0 <= model < self.n_models else 0
        self.wanted = _wanted(state.get("played"))
        hydrogens = state.get("hydrogens", POLAR_H)
        self.hydrogens = hydrogens if hydrogens in HYDROGENS else POLAR_H
        self.transparency = _fraction(state.get("transparency"), SURFACE_TRANSPARENCY)
        self.pocket_transparency = _fraction(state.get("pocket_transparency"), self.transparency)
        # a document saved before surfaces had kinds drew the Gaussian
        self.surface_options = surfaces.SurfaceOptions.from_state(state.get("surface_options"))
        rgb = state.get("surface_rgb")
        if _numbers(rgb, 3) and all(0 <= c <= 1 for c in rgb):
            self.surface_rgb = (float(rgb[0]), float(rgb[1]), float(rgb[2]))
        carve = state.get("carve")
        points = [p for p in carve if _numbers(p, 3)] if isinstance(carve, list) else []
        self.carve_points = np.array(points, np.float32).reshape(-1, 3) if points else None
        distance = state.get("carve_distance")
        valid = isinstance(distance, int | float) and 0 < distance <= 50
        self.carve_distance = float(distance) if valid else CARVE_DISTANCE
        style, pocket_style = state.get("surface_style"), state.get("pocket_style")
        self.surface_style = style if style in SURFACE_STYLES else SOLID
        self.pocket_style = pocket_style if pocket_style in SURFACE_STYLES else SOLID
        styles = unruns(state.get("styles"), n)
        if styles is not None:
            self.styles = styles.astype(np.uint8)
        cartoon = unruns(state.get("cartoon"), r)
        if cartoon is not None:
            self.cartoon = cartoon.astype(bool)
        surface = unruns(state.get("surface"), n)
        if surface is not None:
            self.surface = surface.astype(bool)
        query = unruns(state.get("interactions"), n)
        self.query = np.zeros(n, bool) if query is None else query.astype(bool)
        hidden = state.get("hidden_interactions")
        self.hidden_kinds = frozenset(
            k for k in (hidden if isinstance(hidden, list) else []) if k in contacts.NAMES
        )
        scheme = str(state.get("scheme", self.scheme))
        self.scheme = scheme if scheme in schemes.SCHEMES else schemes.ELEMENT
        self.colours = schemes.colour(self.structure, self.scheme)
        own = unruns(state.get("custom_colours"), n)
        if own is not None:
            given = own >= 0
            rgb = own[given] & 0xFFFFFF
            self.colours[given, :3] = np.stack([rgb >> 16, rgb >> 8 & 255, rgb & 255], 1) / 255
        surface_scheme = str(state.get("surface_scheme", self.surface_scheme))
        if surface_scheme in schemes.SCHEMES or surface_scheme in (FLAT, ELECTROSTATICS):
            self.surface_scheme = surface_scheme
        self.touch("geometry", "cartoon", "surface", "pocket", "interactions")


def _wanted(saved: object) -> tuple[str, int] | None:
    """The run a saved display was playing, and its frame; None for anything else."""
    if not isinstance(saved, Mapping):
        return None
    run, frame = saved.get("run"), saved.get("frame", 0)
    if not isinstance(run, str) or not run:
        return None
    whole = isinstance(frame, int) and not isinstance(frame, bool) and frame >= 0
    return run, frame if whole else 0


def _fraction(value: object, default: float) -> float:
    """A saved transparency: a number from 0 to under 1, else *default*."""
    valid = isinstance(value, int | float) and not isinstance(value, bool) and 0 <= value < 1
    return float(value) if valid else default


def _numbers(value: object, count: int) -> bool:
    if not isinstance(value, list) or len(value) != count:
        return False
    return all(isinstance(v, int | float) and not isinstance(v, bool) for v in value)


def runs(values: np.ndarray) -> list[int]:
    """``[value, count, value, count, ...]``: a per-atom array, small."""
    values = np.asarray(values)
    if not len(values):
        return []
    starts = np.flatnonzero(np.concatenate([[True], values[1:] != values[:-1]]))
    counts = np.diff(np.append(starts, len(values)))
    return np.stack([values[starts], counts], axis=1).ravel().astype(int).tolist()


def unruns(data, length: int) -> np.ndarray | None:
    """The array :func:`runs` gave, or None when it does not fit ``length`` atoms."""
    if not isinstance(data, list) or len(data) % 2:
        return None
    pairs = np.array(data, dtype=np.int64).reshape(-1, 2)
    if pairs[:, 1].sum() != length or (pairs[:, 1] < 0).any():
        return None
    return np.repeat(pairs[:, 0], pairs[:, 1])


@dataclass(frozen=True)
class Scene:
    """The visible displays as one: what the view draws."""

    displays: tuple[Display, ...]
    atom_offsets: np.ndarray  # int64 (d + 1)
    residue_offsets: np.ndarray  # int64 (d + 1)
    geometry: scenes.Geometry
    sphere_look: np.ndarray
    cylinder_look: np.ndarray
    cartoon: meshes.Mesh  # owners: global residues
    cartoon_look: np.ndarray
    surface: meshes.Mesh  # owners: global atoms
    surface_look: np.ndarray
    pocket: meshes.Mesh  # owners: global atoms
    pocket_look: np.ndarray
    pick_atoms: np.ndarray  # global atoms of the cartoon trace
    pick_centres: np.ndarray
    interactions: tuple[contacts.Interactions, ...] = ()  # per display
    lines: meshes.Mesh = field(default_factory=meshes.Mesh.empty)  # owners: global atoms
    lines_look: np.ndarray = field(default_factory=lambda: np.zeros((0, meshes.LOOK_FLOATS)))
    #: the surfaces and pocket skins drawn as wire frames (owners: global atoms)
    surface_wire: meshes.Mesh = field(default_factory=meshes.Mesh.empty)
    surface_wire_look: np.ndarray = field(default_factory=lambda: _no_look())
    pocket_wire: meshes.Mesh = field(default_factory=meshes.Mesh.empty)
    pocket_wire_look: np.ndarray = field(default_factory=lambda: _no_look())
    #: per vertex of surface and surface_wire, the potential that colors it (NaN: by scheme)
    surface_potential: np.ndarray = field(default_factory=lambda: np.zeros(0, np.float32))
    surface_wire_potential: np.ndarray = field(default_factory=lambda: np.zeros(0, np.float32))

    def locate(self, atom: int) -> tuple[Display, int] | None:
        """The display and its own atom index for a global atom index."""
        if atom < 0 or atom >= self.atom_offsets[-1]:
            return None
        d = int(np.searchsorted(self.atom_offsets, atom, side="right") - 1)
        return self.displays[d], atom - int(self.atom_offsets[d])

    def global_atoms(self, display: Display, atoms: np.ndarray) -> np.ndarray:
        d = self.displays.index(display)
        return np.asarray(atoms, np.int64) + int(self.atom_offsets[d])

    def global_residues(self, display: Display, residues: np.ndarray) -> np.ndarray:
        d = self.displays.index(display)
        return np.asarray(residues, np.int64) + int(self.residue_offsets[d])


def compose(displays: list[Display] | tuple[Display, ...]) -> Scene:
    shown = tuple(d for d in displays if d.visible)
    atom_offsets = np.cumsum([0] + [d.structure.n_atoms for d in shown]).astype(np.int64)
    residue_offsets = np.cumsum([0] + [d.structure.n_residues for d in shown]).astype(np.int64)
    parts = [d.geometry() for d in shown]
    geometry = scenes.Geometry(
        atoms=_cat([p.atoms + o for p, o in zip(parts, atom_offsets, strict=False)], np.int64),
        spheres=_cat([p.spheres for p in parts], np.float32, scenes.SPHERE_FLOATS),
        bonds=_cat([p.bonds for p in parts], np.int64),
        ends=_cat([p.ends + o for p, o in zip(parts, atom_offsets, strict=False)], np.int64, 2),
        cylinders=_cat([p.cylinders for p in parts], np.float32, scenes.CYLINDER_FLOATS),
    )
    colours = _cat([d.colours for d in shown], np.float32, 4)
    flags = _cat([d.flags() for d in shown], np.float32)
    cartoon = meshes.join([_shifted(d.cartoon_mesh(), o) for d, o in
                           zip(shown, residue_offsets, strict=False)])  # fmt: skip
    looks = [d.residue_look() for d in shown]
    residue_colours = _cat([c for c, _ in looks], np.float32, 4)
    residue_flags = _cat([f for _, f in looks], np.float32)
    surface, surface_wire, potential, wire_potential = _drawn(shown, atom_offsets, pocket=False)
    pocket, pocket_wire, _, _ = _drawn(shown, atom_offsets, pocket=True)
    traces = [d.trace()[1] for d in shown]
    pick_atoms = _cat([t + o for t, o in zip(traces, atom_offsets, strict=False)], np.int64)
    pick_centres = _cat([d.xyz[t] for d, t in zip(shown, traces, strict=True)], np.float32, 3)
    found = tuple(d.interactions() for d in shown)
    lines, lines_look = interaction_lines(found, atom_offsets)
    return Scene(
        displays=shown,
        atom_offsets=atom_offsets,
        residue_offsets=residue_offsets,
        geometry=geometry,
        sphere_look=scenes.sphere_look(geometry, colours, flags),
        cylinder_look=scenes.cylinder_look(geometry, colours, flags),
        cartoon=cartoon,
        cartoon_look=meshes.look(cartoon, residue_colours, residue_flags),
        surface=surface,
        surface_look=_surface_look(shown, surface, flags, potential),
        pocket=pocket,
        pocket_look=_surface_look(shown, pocket, flags, pocket=True),
        pick_atoms=pick_atoms,
        pick_centres=pick_centres,
        interactions=found,
        lines=lines,
        lines_look=lines_look,
        surface_wire=surface_wire,
        surface_wire_look=_surface_look(shown, surface_wire, flags, wire_potential),
        pocket_wire=pocket_wire,
        pocket_wire_look=_surface_look(shown, pocket_wire, flags, pocket=True),
        surface_potential=potential,
        surface_wire_potential=wire_potential,
    )


def _drawn(
    shown: tuple[Display, ...], atom_offsets: np.ndarray, pocket: bool
) -> tuple[meshes.Mesh, meshes.Mesh, np.ndarray, np.ndarray]:
    """The displays' surfaces (or pocket skins) as two meshes, those drawn filled (solid or
    dotted) and those drawn as wire frames, and each one's per-vertex potential (NaN where a
    surface is colored by a scheme)."""
    filled: tuple[list, list] = ([], [])
    wire: tuple[list, list] = ([], [])
    for d, offset in zip(shown, atom_offsets, strict=False):
        mesh, style = d.drawn_mesh(pocket)
        if not len(mesh):
            continue
        values = d.drawn_potential(pocket)
        into = wire if style == MESH else filled
        into[0].append(_shifted(mesh, offset))
        into[1].append(np.full(len(mesh), np.nan, np.float32) if values is None else values)
    return (meshes.join(filled[0]), meshes.join(wire[0]),
            _cat(filled[1], np.float32), _cat(wire[1], np.float32))  # fmt: skip


def _surface_look(
    shown: tuple[Display, ...],
    mesh: meshes.Mesh,
    flags: np.ndarray,
    potential: np.ndarray | None = None,
    pocket: bool = False,
) -> np.ndarray:
    """A surface's look: its atoms' surface colors, or where it has a *potential*, that."""
    look = meshes.look(mesh, _surface_colours(shown, mesh, pocket), flags)
    if potential is not None and len(potential):
        known = np.isfinite(potential)
        if known.any():
            look[known, :3] = electrostatics.colour(potential[known])
    return look


def _no_look() -> np.ndarray:
    return np.zeros((0, meshes.LOOK_FLOATS), np.float32)


def interaction_lines(found, atom_offsets) -> tuple[meshes.Mesh, np.ndarray]:
    """Dashed lines for the interactions, coloured by kind; each line is owned by its
    query atom, so hovering that atom lights its lines."""
    found = [f for f in found]
    if not any(len(f) for f in found):
        return meshes.Mesh.empty(), np.zeros((0, meshes.LOOK_FLOATS), np.float32)
    starts = np.concatenate([f.start for f in found])
    ends = np.concatenate([f.end for f in found])
    owners = np.concatenate([f.a + o for f, o in zip(found, atom_offsets, strict=False)])
    kinds = np.concatenate([f.kind for f in found])
    lines = meshes.dashes(starts, ends)
    palette = np.array([(*contacts.COLOURS[k], 1.0) for k in sorted(contacts.COLOURS)],
                       np.float32)  # fmt: skip
    look = np.zeros((len(lines), meshes.LOOK_FLOATS), np.float32)
    look[:, :4] = palette[kinds[lines.owner]]
    return meshes.Mesh(lines.vertices, lines.triangles, owners[lines.owner]), look


def relook(scene: Scene) -> Scene:
    """The same scene with the displays' current colours and flags (nothing rebuilt)."""
    from dataclasses import replace

    colours = _cat([d.colours for d in scene.displays], np.float32, 4)
    flags = _cat([d.flags() for d in scene.displays], np.float32)
    looks = [d.residue_look() for d in scene.displays]
    shown = scene.displays
    return replace(
        scene,
        sphere_look=scenes.sphere_look(scene.geometry, colours, flags),
        cylinder_look=scenes.cylinder_look(scene.geometry, colours, flags),
        cartoon_look=meshes.look(
            scene.cartoon,
            _cat([c for c, _ in looks], np.float32, 4),
            _cat([f for _, f in looks], np.float32),
        ),
        surface_look=_surface_look(shown, scene.surface, flags, scene.surface_potential),
        pocket_look=_surface_look(shown, scene.pocket, flags, pocket=True),
        surface_wire_look=_surface_look(
            shown, scene.surface_wire, flags, scene.surface_wire_potential
        ),
        pocket_wire_look=_surface_look(shown, scene.pocket_wire, flags, pocket=True),
    )


def _surface_colours(
    shown: tuple[Display, ...], mesh: meshes.Mesh, pocket: bool = False
) -> np.ndarray:
    """Per atom, each display's surface scheme (a pocket's: hydrophobicity) with its surface's
    alpha; nothing when there is no surface to colour."""
    if not len(mesh):
        return np.zeros((0, 4), np.float32)
    return _cat([d.surface_colours(pocket) for d in shown], np.float32, 4)


def _shifted(mesh: meshes.Mesh, offset: int) -> meshes.Mesh:
    return meshes.Mesh(mesh.vertices, mesh.triangles, mesh.owner + int(offset))


def _cat(arrays: list[np.ndarray], dtype, width: int | None = None) -> np.ndarray:
    if arrays:
        return np.concatenate(arrays).astype(dtype, copy=False)
    return np.zeros((0, width) if width else 0, dtype)
