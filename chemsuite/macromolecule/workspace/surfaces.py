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
"""The surfaces a document keeps over its proteins, any number per protein.

A :class:`SurfaceRecord` says what a surface covers, how it is made and how it looks; the viewer
builds and draws it (``ui/surface_layers.py``). It covers a whole protein's chains, one chain,
or the atoms selected when it was made; a ligand pocket is the part of the whole protein's
surface near where the ligand was (``near``, in the protein's frame), so it shows the wall the
pocket has and stays there when another ligand or pose is looked at.

Atoms are named by uid, so a surface stays on them through edits, and ``near`` moves with the
protein on a superpose. The session keeps the surfaces and saves them with the rest of its state,
under ``surfaces``. A record keeps naming its protein while the protein is gone, so undoing a
removal brings its surfaces back; those of proteins that are gone are left out when saving.

Documents saved before 2026-12-21 had one surface and one pocket skin per protein, among each
protein's look; :func:`adopt` and :func:`adopt_pocket` make them surfaces here.
"""

from __future__ import annotations

import math
from collections.abc import Collection, Mapping
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any

import numpy as np
from scipy.spatial import cKDTree

from ..look import colours, skin
from ..look.display import Display, unruns
from ..look.legend import RGB
from ..look.surface import DEFAULT_OPTIONS, SurfaceOptions
from ..structure.model import AMINO, NUCLEIC
from ..structure.select import select
from .focus import FOCUS_SITE
from .md_runs import Records

if TYPE_CHECKING:
    from .session import WorkbenchSession

#: what a surface was made of
PROTEIN, CHAIN, SELECTION, POCKET = "protein", "chain", "selection", "pocket"
SOURCES = (PROTEIN, CHAIN, SELECTION, POCKET)
#: a new surface looks as the one last made or changed in these
LOOK = ("options", "scheme", "rgb", "style", "transparency", "palette")
Points = tuple[tuple[float, float, float], ...]


@dataclass(frozen=True)
class SurfaceRecord:
    key: str
    protein: str
    name: str
    source: str = SELECTION
    #: the uids of the atoms covered; none for the protein's chains as they are now
    atoms: tuple[int, ...] = ()
    near: Points = ()  # only the part within *reach* Å of these points is drawn
    reach: float = skin.REACH
    options: SurfaceOptions = DEFAULT_OPTIONS
    scheme: str = colours.HYDROPHOBICITY
    rgb: tuple[float, float, float] = skin.FLAT_RGB
    style: str = skin.SOLID
    transparency: float = skin.TRANSPARENCY
    visible: bool = True
    #: the colors chosen in place of the schemes' own: (scheme, key in its legend, color)
    palette: tuple[tuple[str, str, RGB], ...] = ()

    def own_colors(self) -> dict[str, RGB]:
        """The colors chosen in place of the scheme's, by their keys in its legend."""
        return {key: rgb for scheme, key, rgb in self.palette if scheme == self.scheme}

    def recolored(self, scheme: str, key: str, rgb: RGB) -> tuple[tuple[str, str, RGB], ...]:
        """The palette with *rgb* for *key* of *scheme*."""
        others = tuple(own for own in self.palette if own[:2] != (scheme, key))
        return (*others, (scheme, key, rgb))

    def mask(self, shown: Display) -> np.ndarray:
        """The atoms of *shown* the surface is of: drawn ones, without hydrogens."""
        s = shown.structure
        polymer = np.isin(s.atom_kind, (AMINO, NUCLEIC))
        of = np.isin(s.uid, self.atoms) if self.atoms else polymer
        return of & (s.element != 1) & shown.active

    def covers(self, shown: Display) -> np.ndarray:
        """The atoms of *shown* the surface is seen over: a pocket's, those lining it."""
        mask = self.mask(shown)
        if self.near and mask.any():
            index = np.flatnonzero(mask)
            away, _ = cKDTree(self.near).query(shown.xyz[index])
            mask[index[away > self.reach]] = False
        return mask

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "key": self.key,
            "protein": self.protein,
            "name": self.name,
            "source": self.source,
            "options": self.options.state(),
            "scheme": self.scheme,
            "rgb": list(self.rgb),
            "style": self.style,
            "transparency": self.transparency,
            "visible": self.visible,
        }
        if self.atoms:
            out["atoms"] = _spans(self.atoms)
        if self.near:
            out["near"] = [list(p) for p in self.near]
            out["reach"] = self.reach
        if self.palette:
            out["palette"] = [[scheme, key, list(rgb)] for scheme, key, rgb in self.palette]
        return out

    @classmethod
    def from_json(cls, saved: Any) -> SurfaceRecord:
        """The record *saved* holds; :exc:`ValueError` for anything that is not one. A look
        that is damaged falls back to its default."""
        if not isinstance(saved, dict):
            raise ValueError("a surface must be an object")
        key, protein = saved.get("key"), saved.get("protein")
        if not (isinstance(key, str) and key and isinstance(protein, str) and protein):
            raise ValueError("a surface must have its key and protein")
        source, atoms = saved.get("source"), _unspans(saved.get("atoms", []))
        near = _points(saved.get("near", []))
        if source not in SOURCES or atoms is None or near is None:
            raise ValueError("a surface must say what it covers")
        if source in (CHAIN, SELECTION) and not atoms:
            raise ValueError("a surface of chosen atoms must name them")
        name, scheme, style = saved.get("name"), saved.get("scheme"), saved.get("style")
        return cls(
            key,
            protein,
            name if isinstance(name, str) and name else "Surface",
            source,
            atoms,
            near,
            _reach(saved.get("reach")),
            SurfaceOptions.from_state(saved.get("options")),
            scheme if skin.valid_scheme(scheme) else colours.HYDROPHOBICITY,
            _rgb(saved.get("rgb")),
            style if style in skin.STYLES else skin.SOLID,
            _fraction(saved.get("transparency"), skin.TRANSPARENCY),
            saved.get("visible") is not False,
            _palette(saved.get("palette")),
        )


class Surfaces(Records[SurfaceRecord]):
    """A session's surfaces, in the order they were made."""

    def __init__(self) -> None:
        super().__init__(SurfaceRecord.from_json, "surface")
        self._last: dict[str, Any] = {}

    def make(self, protein: str, name: str, source: str, **what: Any) -> SurfaceRecord:
        """Keep a new surface, looking as the one last made or changed (or as *what* says)."""
        record = SurfaceRecord(self.free_key(), protein, self.free_name(protein, name), source,
                               **{**self._last, **what})  # fmt: skip
        return self.add(record)

    def change(self, key: str, **changes: Any) -> bool:
        """Change the surface *key*; False when there is none or nothing changed."""
        record = self.get(key)
        if record is None:
            return False
        self._last.update({k: v for k, v in changes.items() if k in LOOK})
        return self.put(replace(record, **changes))

    def duplicate(self, key: str) -> SurfaceRecord | None:
        record = self.get(key)
        if record is None:
            return None
        name = self.free_name(record.protein, record.name)
        return self.add(replace(record, key=self.free_key(), name=name))

    def follow(self, source: str, copy: str) -> None:
        """Give the protein *copy*, a copy of *source*, the surfaces *source* has, in place of
        any an undone copy of that name left."""
        self.drop({copy})
        for record in self.of(source):
            self.add(replace(record, key=self.free_key(), protein=copy))

    def move(self, protein: str, transform: np.ndarray) -> None:
        """Move what *protein*'s surfaces are cut around by *transform* (4×4, Å)."""
        for record in self.of(protein):
            if record.near:
                moved = np.asarray(record.near) @ transform[:3, :3].T + transform[:3, 3]
                self.put(replace(record, near=points_of(moved)))

    def forget_all(self) -> None:
        """Let every surface go before a saved state is read, telling no one: whoever reads it
        says what changed."""
        self._records.clear()

    def free_key(self) -> str:
        n = 1
        while self.get(f"s{n}") is not None:
            n += 1
        return f"s{n}"

    def free_name(self, protein: str, name: str) -> str:
        taken = {r.name for r in self.of(protein)}
        new, n = name, 2
        while new in taken:
            new, n = f"{name} {n}", n + 1
        return new

    def drop(self, proteins: Collection[str]) -> None:
        """Forget the surfaces kept for *proteins*."""
        for record in [r for r in self if r.protein in proteins]:
            self.forget(record.key)

    def adopt(self, record: SurfaceRecord) -> None:
        """Keep *record*, read from an older document, telling no one: opening a document is
        not a change to it, and whoever opens it says that its proteins arrived."""
        self._records[record.key] = record

    def take(self, saved: Any, proteins: Collection[str]) -> None:
        """Add the surfaces *saved* lists beside these, under keys free here. *proteins*, the
        structures that came with them, are new: what is kept for them is left from an undone
        opening, and goes."""
        self.drop(proteins)
        incoming = Surfaces()
        incoming.load(saved)
        for record in incoming:
            self.add(replace(record, key=self.free_key()))


# -- making them ----------------------------------------------------------------------------------
def of_protein(session: WorkbenchSession, protein: str) -> SurfaceRecord:
    return session.surfaces.make(protein, "Protein", PROTEIN)


def chains(shown: Display) -> list[int]:
    """The chains of *shown* a surface can be of: those with protein or nucleic acid."""
    s = shown.structure
    polymer = np.isin(s.res_kind, (AMINO, NUCLEIC))
    return np.unique(s.chain_of[polymer]).tolist()


def of_chain(session: WorkbenchSession, protein: str, chain: int) -> SurfaceRecord | None:
    """A surface of *protein*'s chain (its protein or nucleic acid)."""
    shown = session.display(protein)
    if shown is None:
        return None
    s = shown.structure
    mask = (s.atom_chain == chain) & np.isin(s.atom_kind, (AMINO, NUCLEIC)) & (s.element != 1)
    if not mask.any():
        return None
    name = f"Chain {s.chain_label(chain)}"
    return session.surfaces.make(protein, name, CHAIN, atoms=_uids(shown, mask))


def of_selection(session: WorkbenchSession) -> list[SurfaceRecord]:
    """A surface of the selected atoms of each visible protein; one that is of just those atoms
    already is shown instead."""
    out = []
    for shown in session.displays:
        mask = shown.selected & (shown.structure.element != 1) & shown.active
        if not shown.visible or not mask.any():
            continue
        same = next((r for r in session.surfaces.of(shown.id)
                     if not r.near and np.array_equal(r.mask(shown), mask)), None)  # fmt: skip
        if same is not None:
            session.surfaces.change(same.key, visible=True)
        else:
            same = session.surfaces.make(shown.id, "Selection", SELECTION,
                                         atoms=_uids(shown, mask))  # fmt: skip
        out.append(same)
    return out


def hide_selected(session: WorkbenchSession) -> None:
    """Hide the surfaces seen over any selected atom."""
    for shown in session.displays:
        if not shown.visible or not shown.selected.any():
            continue
        for record in session.surfaces.of(shown.id):
            if record.visible and (record.covers(shown) & shown.selected).any():
                session.surfaces.change(record.key, visible=False)


@dataclass(frozen=True)
class Site:
    """Where a pocket surface goes: a protein, the ligand's atoms there and its name."""

    protein: str
    near: Points
    name: str


def site_of(session: WorkbenchSession, protein: str, residue: int) -> Site | None:
    """The site of a ligand of *protein*."""
    shown = session.display(protein)
    if shown is None:
        return None
    s = shown.structure
    mask = (s.residue_of == residue) & shown.active & (s.element != 1)
    if not mask.any():
        return None
    return Site(protein, points_of(shown.xyz[mask]), str(s.res_name[residue]))


def site_of_pose(session: WorkbenchSession) -> Site | None:
    """The site of the pose shown, if one is."""
    found = session.focused_ligand() if session.pose is not None else None
    if found is None:
        return None
    shown, atoms = found
    mask = atoms & (shown.structure.element != 1)
    return Site(session.pose.name, points_of(shown.xyz[mask]), "Pose") if mask.any() else None


def of_pocket(session: WorkbenchSession, site: Site) -> SurfaceRecord:
    """The wall of the pocket at *site*."""
    return session.surfaces.make(site.protein, f"{site.name} Pocket", POCKET, near=site.near)


def near_selection(session: WorkbenchSession) -> list[SurfaceRecord]:
    """The part of each visible protein's surface near the selected atoms, whichever protein
    (or shown pose) they belong to."""
    shown = [d for d in session.all_displays() if d.visible]
    chosen = [d.xyz[d.selected & d.active & (d.structure.element != 1)] for d in shown]
    points = np.concatenate([np.zeros((0, 3)), *chosen])
    if not len(points):
        return []
    near, out = points_of(points), []
    for d in session.displays:
        if d.visible and SurfaceRecord("", d.id, "", POCKET, near=near).covers(d).any():
            out.append(session.surfaces.make(d.id, "Near Selection", POCKET, near=near))
    return out


# -- documents from before there were several ------------------------------------------------------
def adopt(surfaces: Surfaces, shown: Display, state: Mapping) -> None:
    """Keep the surface an older document's *state* of *shown* has, if any."""
    n = shown.structure.n_atoms
    of = unruns(state.get("surface"), n)
    if of is None or not of.any():
        return
    mask = of.astype(bool) & (shown.structure.element != 1)
    whole = SurfaceRecord("", shown.id, "", PROTEIN).mask(shown)
    near = _points([p for p in state.get("carve") or [] if _numbers(p)]) or ()
    scheme, style = state.get("surface_scheme"), state.get("surface_style")
    all_of_it = np.array_equal(mask & shown.active, whole)
    surfaces.adopt(
        SurfaceRecord(
            surfaces.free_key(),
            shown.id,
            surfaces.free_name(shown.id, "Protein" if all_of_it else "Selection"),
            PROTEIN if all_of_it else SELECTION,
            () if all_of_it else _uids(shown, mask),
            near,
            _reach(state.get("carve_distance")),
            SurfaceOptions.from_state(state.get("surface_options")),
            scheme if skin.valid_scheme(scheme) else colours.HYDROPHOBICITY,
            _rgb(state.get("surface_rgb")),
            style if style in skin.STYLES else skin.SOLID,
            _fraction(state.get("transparency"), skin.TRANSPARENCY),
        )
    )


def adopt_pocket(session: WorkbenchSession, state: Mapping) -> None:
    """Keep the skin an older document drew over the focused ligand's pocket (its session
    *state* says whether it did): the pocket's residues wrapped on their own, as they were."""
    focused = session.focused_residue()
    if state.get("pocket_surface") is not True or focused is None:
        return
    shown = session.display(focused[0])
    s = shown.structure
    ligand = (s.residue_of == focused[1]) & shown.active
    site = select(s, FOCUS_SITE, named={"focus": ligand}, model=shown.model) & shown.active
    if not site.any():
        return
    proteins = state.get("proteins")
    look = proteins.get(shown.id) if isinstance(proteins, Mapping) else None
    look = look if isinstance(look, Mapping) else {}
    style = look.get("pocket_style")
    transparency = _fraction(look.get("transparency"), skin.TRANSPARENCY)
    kept = session.surfaces
    kept.adopt(
        SurfaceRecord(
            kept.free_key(),
            shown.id,
            kept.free_name(shown.id, f"{s.res_name[focused[1]]} Pocket"),
            SELECTION,
            _uids(shown, site & (s.element != 1)),
            options=SurfaceOptions.from_state(look.get("surface_options")),
            style=style if style in skin.STYLES else skin.SOLID,
            transparency=_fraction(look.get("pocket_transparency"), transparency),
        )
    )


# -- reading and writing values --------------------------------------------------------------------
def points_of(xyz: np.ndarray) -> Points:
    return tuple((float(x), float(y), float(z)) for x, y, z in np.round(xyz, 3))


def _uids(shown: Display, mask: np.ndarray) -> tuple[int, ...]:
    return tuple(int(u) for u in np.sort(shown.structure.uid[mask]))


def _spans(uids: tuple[int, ...]) -> list[int]:
    """``[first, count, first, count, …]`` of sorted *uids*."""
    values = np.asarray(uids, np.int64)
    starts = np.flatnonzero(np.concatenate([[True], np.diff(values) != 1]))
    counts = np.diff(np.append(starts, len(values)))
    return np.stack([values[starts], counts], axis=1).ravel().tolist()


def _unspans(saved: Any) -> tuple[int, ...] | None:
    whole = isinstance(saved, list) and all(type(v) is int for v in saved)
    if not whole or len(saved) % 2 or any(not 0 < n <= 10_000_000 for n in saved[1::2]):
        return None
    return tuple(u for a, n in zip(saved[::2], saved[1::2], strict=True) for u in range(a, a + n))


def _numbers(value: Any) -> bool:
    return (isinstance(value, list) and len(value) == 3 and all(
        isinstance(v, int | float) and not isinstance(v, bool) and math.isfinite(v)
        for v in value))  # fmt: skip


def _points(saved: Any) -> Points | None:
    if not isinstance(saved, list) or not all(_numbers(p) for p in saved):
        return None
    return tuple((float(x), float(y), float(z)) for x, y, z in saved)


def _color(saved: Any) -> RGB | None:
    if _numbers(saved) and all(0 <= c <= 1 for c in saved):
        return float(saved[0]), float(saved[1]), float(saved[2])
    return None


def _rgb(saved: Any) -> RGB:
    return _color(saved) or skin.FLAT_RGB


def _palette(saved: Any) -> tuple[tuple[str, str, RGB], ...]:
    """The chosen colors *saved* lists, damaged ones left out."""
    out: dict[tuple[str, str], RGB] = {}
    for own in saved if isinstance(saved, list) else []:
        if not (isinstance(own, list) and len(own) == 3):
            continue
        scheme, key, rgb = own[0], own[1], _color(own[2])
        if isinstance(scheme, str) and skin.valid_scheme(scheme) and isinstance(key, str) and rgb:
            out[scheme, key] = rgb
    return tuple((scheme, key, rgb) for (scheme, key), rgb in out.items())


def _reach(saved: Any) -> float:
    valid = isinstance(saved, int | float) and not isinstance(saved, bool) and 0 < saved <= 50
    return float(saved) if valid else skin.REACH


def _fraction(saved: Any, default: float) -> float:
    """A saved transparency: a number from 0 to under 1, else *default*."""
    valid = isinstance(saved, int | float) and not isinstance(saved, bool) and 0 <= saved < 1
    return float(saved) if valid else default
