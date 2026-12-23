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
show as cartoon, colors, the selection and the ghosted
atoms, the alternate locations chosen and which model is shown (an NMR model). It builds its
geometry and
meshes only when what they depend on changed (each part has its own version), so a selection
or a color change rebuilds nothing but the look, and a model change nothing but what depends
on positions.

**A run's frames play over the structure, never inside it** (MD_PLAN, D2). :meth:`Display.play`
keeps them beside it, one position per atom of the structure, and while they play :attr:`xyz`
and :meth:`positioned` give the frame shown; :attr:`structure` stays the document's, so an edit
never writes a trajectory into the document. Tools that act on the structure (minimize, dock)
read ``structure`` and ``model`` and so never run on a frame.

A display that *defers* (the viewer has a way to run work in the background) never builds its
slow parts inline: interactions and the cartoon of a large protein. It draws the last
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

from chemsuite.chem.molview.geometry import HYDROGENS, POLAR_H

from ..ligands import interactions as contacts
from ..structure.fetch import holds_plddt
from ..structure.model import AMINO, NUCLEIC, Structure
from . import cartoon as cartoons
from . import collars as collaring
from . import colors as schemes
from . import mesh as meshes
from . import scene as scenes

#: the parts a deferring display builds in the background
DEFERRED = ("interactions", "protein_interactions", "cartoon")
#: a cartoon of more residues than this is built in the background
LARGE_CARTOON = 2000
#: the interaction kinds a new structure leaves out: hydrophobic and metal contacts are many
#: and crowd the pocket's directed interactions, and a salt bridge is what is left where a
#: charged pair makes no hydrogen bond, which reads as an ionic contact rather than a bond
HIDDEN_KINDS = frozenset({contacts.SALT_BRIDGE, contacts.HYDROPHOBIC, contacts.METAL})
_EMPTY: dict[str, Callable[[], Any]] = {
    "cartoon": meshes.Mesh.empty,
    "interactions": contacts.Interactions.empty,
    "protein_interactions": contacts.Interactions.empty,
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
    altlocs: dict[int, str] = field(default_factory=dict)
    model: int = 0  # which of the structure's coordinate sets is shown
    deferred: bool = False  # slow parts are built through pending() and accept()
    hydrogens: str = POLAR_H  # which hydrogens are drawn: all, polar, none
    #: interaction kinds (:mod:`..chem.interactions`) left out of the drawing
    hidden_kinds: frozenset[int] = HIDDEN_KINDS
    #: whether each interaction line wears a collar as long as its strength
    show_strength: bool = True
    #: whether the protein's own interactions include the hydrogen bonds between backbones
    backbone_hbonds: bool = False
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
    #: int64 per residue: its ribbon's own color as 0xRRGGBB, or -1 to follow its atoms'
    ribbon: np.ndarray = field(init=False)
    colors: np.ndarray = field(init=False)  # rgba per atom
    selected: np.ndarray = field(init=False)  # bool per atom
    ghost: np.ndarray = field(init=False)  # bool per atom
    query: np.ndarray = field(init=False)  # bool per atom: whose interactions are shown
    #: bool per atom: whose interactions within the protein are shown
    protein_query: np.ndarray = field(init=False)
    #: bool per atom: left out of calculations (the asset's meta, :mod:`..structure.parts`).
    #: It says nothing about the drawing: a part left out is still drawn and selectable
    excluded: np.ndarray = field(init=False)
    #: bool per atom: hidden by hand (a part's eye in the structures list), so neither drawn
    #: nor selectable. Their styles and colors are kept for when they are shown again
    hidden: np.ndarray = field(init=False)
    _cache: dict = field(default_factory=dict, init=False, repr=False)
    _latest: dict = field(default_factory=dict, init=False, repr=False)  # last built, per part
    _versions: dict = field(init=False, repr=False)
    _positioned: tuple[int, Structure] | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        s = self.structure
        polymer = np.isin(s.res_kind, (AMINO, NUCLEIC))
        self.cartoon = polymer.copy()
        self.ribbon = np.full(s.n_residues, -1, np.int64)
        self.excluded = np.zeros(s.n_atoms, bool)
        self.hidden = np.zeros(s.n_atoms, bool)
        self.styles = scenes.default_styles(s, self.located, cartoon=bool(polymer.any()))
        if self.scheme == schemes.ELEMENT and holds_plddt(s):
            self.scheme = schemes.CONFIDENCE  # a predicted model opens showing its confidence
        self.colors = schemes.color(s, self.scheme)
        self.selected = np.zeros(s.n_atoms, bool)
        self.ghost = np.zeros(s.n_atoms, bool)
        self.query = np.zeros(s.n_atoms, bool)
        self.protein_query = np.zeros(s.n_atoms, bool)
        self._versions = dict.fromkeys(("geometry", "cartoon", "trace", *DEFERRED), 0)

    # what changed
    def touch(self, *parts: str) -> None:
        """These parts are out of date; the protein's own interactions go with the others."""
        for part in parts:
            self._versions[part] += 1
        if "interactions" in parts:
            self._versions["protein_interactions"] += 1

    @property
    def located(self) -> np.ndarray:
        """The atoms at the locations shown (one per atom: :meth:`Structure.active`)."""
        return self.structure.active(self.altlocs)

    @property
    def active(self) -> np.ndarray:
        """The atoms drawn, selected and measured: :attr:`located` less the hidden ones. A
        part left out of calculations is still here: it is drawn and can be selected."""
        located = self.located
        return located & ~self.hidden if self.hidden.any() else located

    @property
    def included(self) -> np.ndarray:
        """The atoms a calculation reads: :attr:`located` less those left out. Hiding a part
        is not here, so what is drawn never changes a number."""
        located = self.located
        return located & ~self.excluded if self.excluded.any() else located

    def set_excluded(self, mask: np.ndarray) -> bool:
        """Leave these atoms out of calculations (and only these); False when nothing changed.
        The drawing and the selection are untouched: that is :meth:`set_hidden`."""
        mask = np.asarray(mask, dtype=bool)
        if np.array_equal(mask, self.excluded):
            return False
        self.excluded = mask.copy()
        return True

    def set_hidden(self, mask: np.ndarray) -> bool:
        """Hide these atoms (and only these); False when nothing changed. An atom shown again
        that has no style to come back to is drawn as its kind usually is."""
        mask = np.asarray(mask, dtype=bool)
        if np.array_equal(mask, self.hidden):
            return False
        back = self.hidden & ~mask & self.located  # shown again
        self.hidden = mask.copy()
        self.selected &= ~mask
        if back.any():
            self._dress(back)
        self.touch("geometry", "cartoon", "trace", "interactions")
        return True

    def hide(self, atoms: np.ndarray) -> bool:
        """Hide *atoms* as well as those already hidden."""
        return self.set_hidden(self.hidden | np.asarray(atoms, dtype=bool))

    def unhide(self, atoms: np.ndarray) -> bool:
        """Show *atoms* again, the rest staying as they are. Atoms drawn in nothing at all
        (a file's waters, hidden by their style when it opened) are given a style, so showing
        them really does draw them."""
        mask = np.asarray(atoms, dtype=bool)
        changed = self.set_hidden(self.hidden & ~mask)
        was = self.styles.copy()
        self._dress(mask & self.located)
        if np.array_equal(was, self.styles):
            return changed
        self.touch("geometry")
        return True

    def _dress(self, atoms: np.ndarray) -> None:
        """Give *atoms* that are drawn in nothing at all the style their kind usually takes,
        so showing a part that was never drawn (a file's waters) draws it."""
        s = self.structure
        bare = atoms & (self.styles == scenes.HIDDEN) & ~self.cartoon[s.residue_of]
        parents = scenes.hydrogen_parents(s)
        heavy = parents < 0  # a hydrogen follows its heavy atom: it needs no style of its own
        bare &= heavy
        if bare.any():
            self.styles[bare] = scenes.kind_styles(s)[bare]

    def shown_atoms(self) -> np.ndarray:
        """The atoms the view really draws: not hidden, and drawn by a style or a cartoon.
        What a part's eye in the structures list reads."""
        drawn = (self.styles != scenes.HIDDEN) | self.cartoon[self.structure.residue_of]
        return drawn & self.active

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
        depends on positions is rebuilt: colors, styles and the selection stay."""
        if not 0 <= model < self.n_models or model == self.model:
            return False
        self.model = model
        self.touch("geometry", "cartoon", "interactions")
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
        self.touch("geometry", "cartoon", "interactions")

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
        self.touch("geometry", "cartoon", "interactions")
        return True

    def stop_playing(self) -> bool:
        """Back to the structure's own positions; False when no run was playing."""
        if self.frames is None:
            return False
        self.frames, self.frame, self.frame_ps, self.played = None, 0, 0.0, ""
        self._positioned = None
        self.touch("geometry", "cartoon", "interactions")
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

    def show_hydrogens(self, which: str) -> None:
        """Draw all, the polar or no hydrogens (each as its heavy atom is shown)."""
        if which in HYDROGENS and which != self.hydrogens:
            self.hydrogens = which
            self.touch("geometry")

    def color_by(self, scheme: str, atoms: np.ndarray | None = None) -> None:
        colored = schemes.color(self.structure, scheme)
        if atoms is None:
            self.scheme = scheme
            self.colors = colored
            self.ribbon[:] = -1
        else:
            self.colors[atoms] = colored[atoms]
            self._follow_atoms(atoms)

    def color(self, atoms: np.ndarray, rgb: tuple[float, float, float] | np.ndarray) -> None:
        """Color these atoms (a mask or indices) in *rgb*, one for all or a row each."""
        self.colors[atoms, :3] = rgb
        self._follow_atoms(atoms)

    def _follow_atoms(self, atoms: np.ndarray) -> None:
        """A residue whose ribbon atom was just colored drops its ribbon's own color, so the
        color given shows on both."""
        colored = np.zeros(self.structure.n_atoms, bool)
        colored[atoms] = True
        self.ribbon[colored[self._ribbon_atoms()]] = -1

    def _ribbon_atoms(self) -> np.ndarray:
        """Per residue, the atom its ribbon takes its color from: its trace atom, or else its
        first."""
        out = self.structure.res_start[:-1].copy()
        residues, atoms = self._part("trace")
        out[residues] = atoms
        return out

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
        self.touch("geometry", "cartoon", "trace", "interactions")

    def show_interactions(self, atoms: np.ndarray | None) -> None:
        """Show the interactions of these atoms with the rest (None: none)."""
        self.query = np.zeros(self.structure.n_atoms, bool) if atoms is None else atoms.copy()
        self._versions["interactions"] += 1  # the protein's own are as they were

    def show_protein_interactions(self, atoms: np.ndarray | None) -> None:
        """Show the interactions of these atoms within the protein (None: none)."""
        none = np.zeros(self.structure.n_atoms, bool)
        self.protein_query = none if atoms is None else atoms.copy()
        self.touch("protein_interactions")

    # built parts, cached by version
    def _work(self, part: str) -> tuple[Callable[..., Any], tuple]:
        """What builds a part, with copies of what it reads."""
        s, model = self.positioned()
        if part == "geometry":
            styles = scenes.shown_styles(s, self.styles, self.active, self.hydrogens)
            return scenes.geometry, (s, styles, model)
        if part == "cartoon":
            return cartoons.build, (s, np.flatnonzero(self.cartoon), model, self.active)
        if part == "trace":
            return cartoons.trace, (self.structure, self.active)
        if part == "protein_interactions":
            return contacts.find_in_protein, (s, self.protein_query.copy(), self.active, model)
        return contacts.find, (s, self.query.copy(), self.active, model)

    def _inline(self, part: str, args: tuple) -> bool:
        """Whether a part is built at once: always unless deferring, and then when it is quick."""
        if not self.deferred or part not in DEFERRED:
            return True
        if part == "cartoon":
            return len(args[1]) <= LARGE_CARTOON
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
            if part == "protein_interactions" and not self.protein_query.any():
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

    def trace(self) -> tuple[np.ndarray, np.ndarray]:
        """Cartoon residues and their trace atoms (what picks the cartoon)."""
        residues, atoms = self._part("trace")
        shown = self.cartoon[residues]
        return residues[shown], atoms[shown]

    def interactions(self) -> contacts.Interactions:
        """The query's interactions, then the protein's own, but for the kinds hidden."""
        found = contacts.Interactions.empty()
        if self.query.any():
            found = self._part("interactions")
            if self.hidden_kinds and len(found):
                found = found.subset(~np.isin(found.kind, list(self.hidden_kinds)))
        if not self.protein_query.any():
            return found
        return found.joined(self._protein_interactions(found))

    def _protein_interactions(self, drawn: contacts.Interactions) -> contacts.Interactions:
        """The protein's own interactions, but for the kinds hidden, those *drawn* already,
        those with a faded end (a focus shows its pocket's alone) and, unless they are asked
        for, the hydrogen bonds between backbones."""
        own = self._part("protein_interactions")
        keep = ~np.isin(own.kind, list(self.hidden_kinds))
        keep &= ~(self.ghost[own.a] | self.ghost[own.b])
        n = self.structure.n_atoms
        keep &= ~np.isin(own.keys(n), drawn.keys(n))
        if not self.backbone_hbonds:
            keep &= ~contacts.between_backbones(self.structure, own)
        return own.subset(keep)

    def flags(self) -> np.ndarray:
        return scenes.flags(self.structure.n_atoms, selected=self.selected, ghost=self.ghost)

    def residue_look(self) -> tuple[np.ndarray, np.ndarray]:
        """Color and flags per residue, for the cartoon: its ribbon's own color, or else its
        trace atom's (or first atom's); selected when any of its atoms is."""
        s = self.structure
        color = self.colors[s.res_start[:-1]].copy()
        residues, atoms = self.trace()
        color[residues] = self.colors[atoms]
        own = self.ribbon >= 0
        color[own, :3] = _unpacked(self.ribbon[own])
        flags = np.zeros(s.n_residues, np.float32)
        flags[np.unique(s.residue_of[self.selected])] += scenes.SELECTED
        flags[np.unique(s.residue_of[self.ghost])] += scenes.GHOST
        return color, flags

    # an edited structure
    def carry(self, old: Display) -> None:
        """Take *old*'s look for this display of an edited structure, atom by atom through
        their uids (the run lists of :meth:`state` are by position, which an edit shifts).
        Atoms new to this structure (brought back by an undo) keep the default look; an atom
        whose element changed takes its scheme's color."""
        s, o = self.structure, old.structure
        self.visible, self.scheme, self.hydrogens = old.visible, old.scheme, old.hydrogens
        self.hidden_kinds, self.show_strength = old.hidden_kinds, old.show_strength
        self.backbone_hbonds = old.backbone_hbonds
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
        self.ribbon[carried] = old.ribbon[old_residue[carried]]
        self.styles[kept] = old.styles[was]
        self.hidden[kept] = old.hidden[was]
        self.query[kept] = old.query[was]
        self.protein_query[kept] = old.protein_query[was]
        self.selected[kept] = old.selected[was]
        self.colors = schemes.color(s, self.scheme)
        same = kept.copy()
        same[kept] = s.element[kept] == o.element[was]
        self.colors[same] = old.colors[source[same]]
        self.styles[~self.located] = scenes.HIDDEN
        self.touch("geometry", "cartoon", "trace", "interactions")

    # saving
    def state(self) -> dict:
        return {
            "visible": self.visible,
            "scheme": self.scheme,
            "altlocs": {str(k): v for k, v in self.altlocs.items()},
            "model": self.model,
            **self._played_state(),
            "hydrogens": self.hydrogens,
            "styles": runs(self.styles),
            "hidden": runs(self.hidden.astype(np.uint8)),
            "cartoon": runs(self.cartoon.astype(np.uint8)),
            "ribbon": runs(self.ribbon),
            "interactions": runs(self.query.astype(np.uint8)),
            "protein_interactions": runs(self.protein_query.astype(np.uint8)),
            "backbone_hbonds": self.backbone_hbonds,
            "hidden_interactions": sorted(self.hidden_kinds),
            "interaction_strength": self.show_strength,
            "custom_colours": runs(self._custom_colors()),
        }

    def _played_state(self) -> dict:
        """The run playing and its frame, or the one still to be read (saved meanwhile)."""
        if self.played and self.played_saved:
            return {"played": {"run": self.played, "frame": self.frame}}
        if self.wanted is not None:
            return {"played": {"run": self.wanted[0], "frame": self.wanted[1]}}
        return {}

    def _custom_colors(self) -> np.ndarray:
        """Per atom, the color given by hand as 0xRRGGBB, or -1 where the scheme's shows."""
        own = np.full(self.structure.n_atoms, -1, np.int64)
        scheme = schemes.color(self.structure, self.scheme)
        changed = np.any(np.abs(self.colors[:, :3] - scheme[:, :3]) > 1e-6, axis=1)
        rgb = np.clip(np.round(self.colors[changed, :3] * 255), 0, 255).astype(np.int64)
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
        styles = unruns(state.get("styles"), n)
        if styles is not None:
            self.styles = styles.astype(np.uint8)
        hidden = unruns(state.get("hidden"), n)
        self.hidden = np.zeros(n, bool) if hidden is None else hidden.astype(bool)
        cartoon = unruns(state.get("cartoon"), r)
        if cartoon is not None:
            self.cartoon = cartoon.astype(bool)
        ribbon = unruns(state.get("ribbon"), r)
        self.ribbon = np.full(r, -1, np.int64)
        if ribbon is not None:
            self.ribbon = np.where(ribbon >= 0, ribbon & 0xFFFFFF, -1)
        query = unruns(state.get("interactions"), n)
        self.query = np.zeros(n, bool) if query is None else query.astype(bool)
        query = unruns(state.get("protein_interactions"), n)
        self.protein_query = np.zeros(n, bool) if query is None else query.astype(bool)
        self.backbone_hbonds = state.get("backbone_hbonds") is True
        hidden = state.get("hidden_interactions")
        self.hidden_kinds = frozenset(
            k for k in (hidden if isinstance(hidden, list) else []) if k in contacts.NAMES
        )
        self.show_strength = state.get("interaction_strength", True) is True
        scheme = str(state.get("scheme", self.scheme))
        self.scheme = scheme if scheme in schemes.SCHEMES else schemes.ELEMENT
        self.colors = schemes.color(self.structure, self.scheme)
        own = unruns(state.get("custom_colours"), n)
        if own is not None:
            given = own >= 0
            self.colors[given, :3] = _unpacked(own[given] & 0xFFFFFF)
        self.touch("geometry", "cartoon", "interactions")


def _unpacked(rgb: np.ndarray) -> np.ndarray:
    """Colors as 0xRRGGBB, as rows of 0–1."""
    return np.stack([rgb >> 16, rgb >> 8 & 255, rgb & 255], 1) / 255


def _wanted(saved: object) -> tuple[str, int] | None:
    """The run a saved display was playing, and its frame; None for anything else."""
    if not isinstance(saved, Mapping):
        return None
    run, frame = saved.get("run"), saved.get("frame", 0)
    if not isinstance(run, str) or not run:
        return None
    whole = isinstance(frame, int) and not isinstance(frame, bool) and frame >= 0
    return run, frame if whole else 0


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
    pick_atoms: np.ndarray  # global atoms of the cartoon trace
    pick_centers: np.ndarray
    interactions: tuple[contacts.Interactions, ...] = ()  # per display
    lines: meshes.Mesh = field(default_factory=meshes.Mesh.empty)  # owners: global atoms
    lines_look: np.ndarray = field(default_factory=lambda: np.zeros((0, meshes.LOOK_FLOATS)))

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
    colors = _cat([d.colors for d in shown], np.float32, 4)
    flags = _cat([d.flags() for d in shown], np.float32)
    cartoon = meshes.join([_shifted(d.cartoon_mesh(), o) for d, o in
                           zip(shown, residue_offsets, strict=False)])  # fmt: skip
    looks = [d.residue_look() for d in shown]
    residue_colors = _cat([c for c, _ in looks], np.float32, 4)
    residue_flags = _cat([f for _, f in looks], np.float32)
    traces = [d.trace()[1] for d in shown]
    pick_atoms = _cat([t + o for t, o in zip(traces, atom_offsets, strict=False)], np.int64)
    pick_centers = _cat([d.xyz[t] for d, t in zip(shown, traces, strict=True)], np.float32, 3)
    found = tuple(d.interactions() for d in shown)
    lines, lines_look = interaction_lines(found, atom_offsets, [d.show_strength for d in shown])
    return Scene(
        displays=shown,
        atom_offsets=atom_offsets,
        residue_offsets=residue_offsets,
        geometry=geometry,
        sphere_look=scenes.sphere_look(geometry, colors, flags),
        cylinder_look=scenes.cylinder_look(geometry, colors, flags),
        cartoon=cartoon,
        cartoon_look=meshes.look(cartoon, residue_colors, residue_flags),
        pick_atoms=pick_atoms,
        pick_centers=pick_centers,
        interactions=found,
        lines=lines,
        lines_look=lines_look,
    )


def interaction_lines(found, atom_offsets, strengths=()) -> tuple[meshes.Mesh, np.ndarray]:
    """Dashed lines for the interactions, colored by kind, and where a display's
    *strengths* is on, a collar on each line as long as its strength (:func:`collars.
    strength_collars`); each line and collar is owned by its query atom, so hovering that atom
    lights them."""
    found = [f for f in found]
    if not any(len(f) for f in found):
        return meshes.Mesh.empty(), np.zeros((0, meshes.LOOK_FLOATS), np.float32)

    starts = np.concatenate([f.start for f in found])
    ends = np.concatenate([f.end for f in found])
    owners = np.concatenate([f.a + o for f, o in zip(found, atom_offsets, strict=False)])
    kinds = np.concatenate([f.kind for f in found])
    on = list(strengths) or [False] * len(found)
    worn = np.concatenate([np.full(len(f), bool(w)) for f, w in zip(found, on, strict=True)])
    lines = _dashes(starts, ends, kinds)
    line = lines.owner  # each vertex's interaction
    if worn.any():
        strength = np.concatenate([f.strength for f in found])
        picked = np.flatnonzero(worn)
        rings = collaring.cylinders(*collaring.strength_collars(
            starts[picked], ends[picked], strength[picked]))  # fmt: skip
        lines = meshes.join([lines, meshes.Mesh(rings.vertices, rings.triangles,
                                                picked[rings.owner])])  # fmt: skip
        line = lines.owner
    palette = np.array([(*contacts.COLORS[k], 1.0) for k in sorted(contacts.COLORS)],
                       np.float32)  # fmt: skip
    look = np.zeros((len(lines), meshes.LOOK_FLOATS), np.float32)
    look[:, :4] = palette[kinds[line]]
    return meshes.Mesh(lines.vertices, lines.triangles, owners[line]), look


#: a clash's dashes are wider than the rest: it is a warning, not a contact
CLASH_DASH_RADIUS = 0.09


def _dashes(starts: np.ndarray, ends: np.ndarray, kinds: np.ndarray) -> meshes.Mesh:
    """The interactions' dashes, a clash's wider than the rest; a vertex's owner is its
    interaction."""
    clash = kinds == contacts.CLASH
    parts = []
    for picked, radius in ((~clash, meshes.DASH_RADIUS), (clash, CLASH_DASH_RADIUS)):
        rows = np.flatnonzero(picked)
        if not len(rows):
            continue
        made = meshes.dashes(starts[rows], ends[rows], radius)
        parts.append(meshes.Mesh(made.vertices, made.triangles, rows[made.owner]))
    return meshes.join(parts)


def relook(scene: Scene) -> Scene:
    """The same scene with the displays' current colors and flags (nothing rebuilt)."""
    from dataclasses import replace

    colors = _cat([d.colors for d in scene.displays], np.float32, 4)
    flags = _cat([d.flags() for d in scene.displays], np.float32)
    looks = [d.residue_look() for d in scene.displays]
    return replace(
        scene,
        sphere_look=scenes.sphere_look(scene.geometry, colors, flags),
        cylinder_look=scenes.cylinder_look(scene.geometry, colors, flags),
        cartoon_look=meshes.look(
            scene.cartoon,
            _cat([c for c, _ in looks], np.float32, 4),
            _cat([f for _, f in looks], np.float32),
        ),
    )


def _shifted(mesh: meshes.Mesh, offset: int) -> meshes.Mesh:
    return meshes.Mesh(mesh.vertices, mesh.triangles, mesh.owner + int(offset))


def _cat(arrays: list[np.ndarray], dtype, width: int | None = None) -> np.ndarray:
    if arrays:
        return np.concatenate(arrays).astype(dtype, copy=False)
    return np.zeros((0, width) if width else 0, dtype)
