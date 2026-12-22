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
"""Residue groups: named sets of a protein's residues that the user makes, each with a color.

A :class:`ResidueGroup` belongs to one protein and names its residues by the uid of an atom of
each (:func:`.regions.anchor_uids`), so it stays on them through edits. The session keeps the
groups and saves them under ``residue_groups``. They are apart from the family regions
(:mod:`.regions`), which a new search replaces. A group keeps naming its protein while the
protein is gone, so undoing a removal brings it back.

Its color goes on the ribbon alone, as a region's does, and whether it shows is read from the
ribbon, never stored. What it covered (another group's color, or a region's) is kept in
``under``, to be given back when it is taken off. Group edits are not steps of the document's
undo, as groups of proteins and coloring are not.
"""

from __future__ import annotations

from collections.abc import Collection, Iterable, Mapping
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Any

import numpy as np

from ..look.display import Display
from ..structure.model import AMINO, NUCLEIC, Structure
from .md_runs import Records
from .regions import anchor_uids

if TYPE_CHECKING:
    from .session import WorkbenchSession

RGB = tuple[int, int, int]
#: how much of a group's color shows on the ribbon
NONE, SOME, ALL = 0, 1, 2
#: a new group takes the first of these its protein's groups do not have; none is a region's
PALETTE: tuple[RGB, ...] = (
    (0, 140, 130), (190, 80, 200), (160, 190, 40), (70, 110, 200),
    (200, 90, 60), (90, 170, 230), (150, 120, 40), (210, 60, 110),
)  # fmt: skip


@dataclass(frozen=True)
class ResidueGroup:
    key: str
    protein: str
    name: str
    rgb: RGB
    uids: tuple[int, ...]  # one atom per residue: its CA, else its first atom
    #: the ribbon's own color (0xRRGGBB) its color covers, by residue uid, where there was one
    under: Mapping[int, int] = field(default_factory=dict)

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {"key": self.key, "protein": self.protein, "name": self.name,
                               "rgb": list(self.rgb), "uids": list(self.uids)}  # fmt: skip
        if self.under:
            out["under"] = [[u, c] for u, c in self.under.items()]
        return out

    @classmethod
    def from_json(cls, saved: Any) -> ResidueGroup:
        """:exc:`ValueError` for anything that is not one."""
        if not isinstance(saved, dict):
            raise ValueError("a residue group must be an object")
        texts = [saved.get(k) for k in ("key", "protein", "name")]
        if not all(isinstance(t, str) and t for t in texts):
            raise ValueError("a residue group must have its key, protein and name")
        rgb, uids = saved.get("rgb"), saved.get("uids")
        if not (_ints(rgb) and len(rgb) == 3 and all(0 <= c <= 255 for c in rgb)):
            raise ValueError("a residue group's color is three bytes")
        if not (_ints(uids) and uids):
            raise ValueError("a residue group names its residues by uid")
        under = saved.get("under", [])
        if not (isinstance(under, list) and all(_ints(p) and len(p) == 2 and
                                                0 <= p[1] <= 0xFFFFFF for p in under)):  # fmt: skip
            raise ValueError("what a residue group covers is a color by uid")
        return cls(*texts, (rgb[0], rgb[1], rgb[2]), tuple(dict.fromkeys(uids)),
                   {u: c for u, c in under})  # fmt: skip


def _ints(values: Any) -> bool:
    return isinstance(values, list) and all(type(v) is int for v in values)


class ResidueGroups(Records[ResidueGroup]):
    """A session's residue groups, in the order they were made."""

    def __init__(self) -> None:
        super().__init__(ResidueGroup.from_json, "residue group")

    def free_key(self) -> str:
        n = 1
        while self.get(f"g{n}") is not None:
            n += 1
        return f"g{n}"

    def free_name(self, protein: str, name: str) -> str:
        taken = {r.name for r in self.of(protein)}
        new, n = name, 2
        while new in taken:
            new, n = f"{name} {n}", n + 1
        return new

    def free_color(self, protein: str) -> RGB:
        mine = self.of(protein)
        taken = {r.rgb for r in mine}
        return next((c for c in PALETTE if c not in taken), PALETTE[len(mine) % len(PALETTE)])

    def drop(self, proteins: Collection[str]) -> None:
        """Forget the groups kept for *proteins*."""
        for record in [r for r in self if r.protein in proteins]:
            self.forget(record.key)

    def follow(self, source: str, copy: str, *, colored: bool = True) -> None:
        """Give the protein *copy*, a copy of *source*, the groups *source* has, in place of any
        an undone copy of that name left; not *colored*, it does not look as *source* does."""
        self.drop({copy})
        for record in self.of(source):
            self.add(replace(record, key=self.free_key(), protein=copy,
                             under=record.under if colored else {}))  # fmt: skip

    def forget_all(self) -> None:
        """Let every group go before a saved state is read, telling no one: whoever reads it
        says what changed."""
        self._records.clear()

    def take(self, saved: Any, proteins: Collection[str]) -> None:
        """Add the groups *saved* lists beside these, under keys free here. *proteins*, the
        structures that came with them, are new: what is kept for them is left from an undone
        opening, and goes."""
        self.drop(proteins)
        incoming = ResidueGroups()
        incoming.load(saved)
        for record in incoming:
            self.add(replace(record, key=self.free_key()))


# -- reading -------------------------------------------------------------------------------------
def residues_of(structure: Structure, record: ResidueGroup) -> np.ndarray:
    """The residues of *record* still in *structure*."""
    index = structure.indices(np.array(record.uids, np.int64))
    return np.unique(structure.residue_of[index[index >= 0]])


def present(session: WorkbenchSession, protein: str) -> list[ResidueGroup]:
    """*protein*'s groups that have a residue left in it."""
    shown = session.display(protein)
    if shown is None:
        return []
    return [r for r in session.residue_groups.of(protein) if len(residues_of(shown.structure, r))]


def atoms_of(session: WorkbenchSession, record: ResidueGroup) -> np.ndarray:
    """The drawn atoms of *record*'s residues, a mask over its protein's."""
    shown = session.display(record.protein)
    if shown is None:
        return np.zeros(0, bool)
    s = shown.structure
    return np.isin(s.residue_of, residues_of(s, record)) & shown.active


def selected(session: WorkbenchSession) -> dict[str, np.ndarray]:
    """The residues with a selected atom, by protein, of the proteins shown."""
    return {d.id: np.unique(d.structure.residue_of[d.selected]) for d in session.displays
            if d.visible and d.selected.any()}  # fmt: skip


def ribboned(structure: Structure, residues: np.ndarray) -> np.ndarray:
    """Those of *residues* a ribbon can be drawn through: not a ligand, a water or an ion."""
    return residues[np.isin(structure.res_kind[residues], (AMINO, NUCLEIC))]


def showing(session: WorkbenchSession, record: ResidueGroup) -> int:
    """Whether *record*'s color is on the ribbon of ALL, SOME or NONE of its residues."""
    shown = session.display(record.protein)
    if shown is None:
        return NONE
    residues = ribboned(shown.structure, residues_of(shown.structure, record))
    on = shown.ribbon[residues] == _packed(record.rgb)
    return ALL if len(on) and on.all() else SOME if on.any() else NONE


# -- coloring ------------------------------------------------------------------------------------
def _packed(rgb: RGB) -> int:
    return rgb[0] << 16 | rgb[1] << 8 | rgb[2]


def show(session: WorkbenchSession, key: str, residues: np.ndarray | None = None) -> None:
    """Color the ribbon of the group *key* (of those of its *residues*, if given), over whatever
    color is there."""
    record, shown = _found(session, key)
    if record is None or shown is None:
        return
    s, rgb = shown.structure, _packed(record.rgb)
    mine = ribboned(s, residues_of(s, record))
    if residues is not None:
        mine = np.intersect1d(mine, residues)
    mine = mine[shown.ribbon[mine] != rgb]
    if not len(mine):
        return
    under = dict(record.under)
    for uid, color in zip(anchor_uids(s, mine.tolist()), shown.ribbon[mine].tolist(), strict=True):
        under.pop(uid, None)
        if color >= 0:
            under[uid] = color
    session.residue_groups.put(replace(record, under=under))
    session.paint_ribbon(record.protein, mine, rgb)


def hide(session: WorkbenchSession, key: str, residues: np.ndarray | None = None) -> None:
    """Take the group *key*'s color off its ribbon (off those of its *residues*, if given)
    where it still shows, giving back the color it covered."""
    record, shown = _found(session, key)
    if record is None or shown is None:
        return
    s, rgb = shown.structure, _packed(record.rgb)
    mine = residues_of(s, record)
    if residues is not None:
        mine = np.intersect1d(mine, residues)
    uids = anchor_uids(s, mine.tolist())
    back = np.array([record.under.get(u, -1) for u in uids], np.int64)
    _replace_under(session, record, dict(zip(uids, back.tolist(), strict=True)))
    under = {u: c for u, c in record.under.items() if u not in set(uids)}
    session.residue_groups.put(replace(record, under=under))
    on = shown.ribbon[mine] == rgb
    if on.any():
        session.paint_ribbon(record.protein, mine[on], back[on])


def _replace_under(session: WorkbenchSession, record: ResidueGroup, now: Mapping[int, int]) -> None:
    """Where another group covers *record*'s color, it covers the color *now* gives instead."""
    rgb = _packed(record.rgb)
    for other in session.residue_groups.of(record.protein):
        if other.key == record.key:
            continue
        under = {u: now[u] if c == rgb and u in now else c for u, c in other.under.items()}
        session.residue_groups.put(replace(other, under={u: c for u, c in under.items() if c >= 0}))


def recolor(session: WorkbenchSession, key: str, rgb: RGB) -> None:
    """Give the group *key* the color *rgb*, on its ribbon too where its color shows; one whose
    color is off is turned on."""
    record, shown = _found(session, key)
    if record is None or shown is None:
        return
    residues = residues_of(shown.structure, record)
    on = residues[shown.ribbon[residues] == _packed(record.rgb)]
    uids = anchor_uids(shown.structure, residues.tolist())
    _replace_under(session, record, dict.fromkeys(uids, _packed(rgb)))
    session.residue_groups.put(replace(record, rgb=rgb))
    if len(on):
        session.paint_ribbon(record.protein, on, _packed(rgb))
    else:
        show(session, key)


def lift(session: WorkbenchSession, protein: str) -> list[tuple[str, np.ndarray]]:
    """Take the colors of *protein*'s groups off, so what is under them can change; returns
    what :func:`lay` puts back."""
    shown = session.display(protein)
    if shown is None:
        return []
    out = []
    for record in session.residue_groups.of(protein):
        residues = residues_of(shown.structure, record)
        on = residues[shown.ribbon[residues] == _packed(record.rgb)]
        if len(on):
            out.append((record.key, on))
    for key, _ in out:
        hide(session, key)
    return out


def lay(session: WorkbenchSession, lifted: Iterable[tuple[str, np.ndarray]]) -> None:
    """Put back the colors :func:`lift` took off."""
    for key, residues in lifted:
        show(session, key, residues)


# -- changing ------------------------------------------------------------------------------------
def _found(session: WorkbenchSession, key: str) -> tuple[ResidueGroup | None, Display | None]:
    record = session.residue_groups.get(key)
    return record, session.display(record.protein) if record is not None else None


def make(
    session: WorkbenchSession, name: str, residues: Mapping[str, np.ndarray]
) -> list[ResidueGroup]:
    """A new group *name* (made free) of *residues* in each protein, its color off."""
    kept, made = session.residue_groups, []
    for protein, mine in residues.items():
        shown = session.display(protein)
        if shown is not None and len(mine):
            free = kept.free_name(protein, name.strip() or "Residue Group")
            uids = anchor_uids(shown.structure, mine.tolist())
            color = kept.free_color(protein)
            made.append(kept.add(ResidueGroup(kept.free_key(), protein, free, color, uids)))
    if made:
        session.proteinsChanged.emit()
    return made


def add(session: WorkbenchSession, key: str, residues: np.ndarray) -> int:
    """Add *residues* to the group *key*, colored if its color is on; returns how many are new."""
    record, shown = _found(session, key)
    if record is None or shown is None:
        return 0
    new = np.setdiff1d(residues, residues_of(shown.structure, record))
    if not len(new):
        return 0
    on = showing(session, record) != NONE
    uids = (*record.uids, *anchor_uids(shown.structure, new.tolist()))
    session.residue_groups.put(replace(record, uids=tuple(dict.fromkeys(uids))))
    if on:
        show(session, key, new)
    session.proteinsChanged.emit()
    return len(new)


def remove(session: WorkbenchSession, key: str, residues: np.ndarray) -> int:
    """Take *residues* out of the group *key*, and its color off them; returns how many went.
    A group left with none goes."""
    record, shown = _found(session, key)
    if record is None or shown is None:
        return 0
    here = residues_of(shown.structure, record)
    gone = np.intersect1d(here, residues)
    if not len(gone):
        return 0
    hide(session, key, gone)
    if len(gone) == len(here):
        session.residue_groups.forget(key)
    else:
        index = shown.structure.indices(np.array(record.uids, np.int64))
        out = {u for u, i in zip(record.uids, index.tolist(), strict=True)
               if i >= 0 and shown.structure.residue_of[i] in gone}  # fmt: skip
        left = session.residue_groups.get(key)
        assert left is not None
        session.residue_groups.put(replace(left, uids=tuple(u for u in left.uids if u not in out)))
    session.proteinsChanged.emit()
    return len(gone)


def rename(session: WorkbenchSession, key: str, name: str) -> bool:
    record = session.residue_groups.get(key)
    if record is None or not name.strip() or name.strip() == record.name:
        return False
    name = session.residue_groups.free_name(record.protein, name.strip())
    session.residue_groups.put(replace(record, name=name))
    session.proteinsChanged.emit()
    return True


def delete(session: WorkbenchSession, key: str) -> None:
    """Forget the group *key*, its color taken off; its residues stay as they are."""
    hide(session, key)
    if session.residue_groups.forget(key):
        session.proteinsChanged.emit()


def clear(session: WorkbenchSession) -> None:
    """Forget every group, their colors taken off."""
    for shown in session.displays:
        lift(session, shown.id)
    session.residue_groups.clear()
