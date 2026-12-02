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
"""A structure's issues, each with what can be done about it, and fixing them one at a time.

Inspect lists what :func:`issues` finds; each :class:`Problem` has the actions it can take
(``actions``, the usual one first and as ``default``), or none when it is only shown (a chain
break, a covalent link, a metal site). :func:`fix` applies the actions picked, by a
problem's ``key``, to the structure as it is now, in the order a model is repaired
(:data:`ORDER`): one location per atom first, since which location is kept decides which atoms
are missing, then the residues too incomplete to build on, then missing atoms, then gaps, then
the chain ends left open. The issues are found again between kinds, so a pick whose issue an
earlier fix removed is skipped.

Hydrogens, flips and protonation states are not here: they are solved together, on the
repaired model, by :func:`.pipeline.prepare`.

A key is ``kind:label`` (a gap's label names its two ends), without the atoms concerned, so a
decision kept with the document still names its problem after another location is chosen.
"""

from __future__ import annotations

from collections.abc import Collection, Mapping
from dataclasses import dataclass

import numpy as np

from chemsuite.core.jobs import CancelToken, check

from ..structure import edit
from ..structure.model import LIGAND, Structure
from . import inspect as inspection
from . import loops, repair
from .hydrogens import HYDROGEN
from .templates import Library

#: kinds found here and not by :func:`.inspect.inspect`
SHARED = "shared"  # two occupants of one site
STUB = "stub"  # an amino acid too incomplete to build on or cap
END = "end"  # a chain end the deposit cut short
#: the order fixes are made in, whatever order they were picked in
ORDER = (inspection.ALTLOCS, SHARED, inspection.UNKNOWN, STUB, inspection.MISSING,
         inspection.GAP, END)  # fmt: skip
#: actions
BUILD = "build"
CAP = "cap"
LEAVE = "leave"
REMOVE = "remove"
DELETE = "delete"
LETTER = "letter:"  # then the alternate location kept
ACTION_TITLES = {BUILD: "Build", CAP: "Cap the Ends", LEAVE: "Leave as in the File",
                 REMOVE: "Remove", DELETE: "Delete"}  # fmt: skip
#: a loop longer than this, or one this near a ligand (Å), is built only when asked for
LONG_LOOP = 4
NEAR_LIGAND = 8.0
LOOP_MAX = 8  # the longest gap built as a loop (:attr:`.pipeline.Options.loop_max`)


@dataclass(frozen=True)
class Problem:
    kind: str
    label: str  # the residue (or the two residues of a gap) as the viewer names them
    text: str
    warn: bool = False
    residue: int = -1  # in the structure it was found on
    actions: tuple[str, ...] = ()  # none: shown only
    default: str = ""

    @property
    def key(self) -> str:
        return key_of(self.kind, self.label)

    @property
    def fixable(self) -> bool:
        return bool(self.actions)


@dataclass(frozen=True)
class Done:
    key: str
    label: str
    text: str  # what was done, for the report
    done: bool = True  # False: it could not be done (a gap that would not close)


def key_of(kind: str, label: str) -> str:
    return f"{kind}:{label}"


def action_title(action: str) -> str:
    if action.startswith(LETTER):
        return f"Keep {action[len(LETTER) :]}"
    return ACTION_TITLES.get(action, action)


# -- finding -------------------------------------------------------------------------------
def issues(
    s: Structure,
    library: Library,
    cancel: CancelToken | None = None,
    loop_max: int = LOOP_MAX,
) -> list[Problem]:
    """Every issue of *s*, in :data:`ORDER` (the ones only shown last)."""
    found = inspection.inspect(s, library, cancel)
    out = _altlocs(s)
    out += _shared(s)
    stubs = set(repair.remove_stubs(s)[1])
    check(cancel)
    out += [Problem(STUB, label, "Too incomplete to build on or cap", warn=True,
                    residue=_residue(s, label), actions=(REMOVE, LEAVE), default=REMOVE)
            for label in sorted(stubs, key=lambda x: _residue(s, x))]  # fmt: skip
    buildable = _buildable_gaps(s, loop_max)
    shown: list[Problem] = []
    ends = inspection.ends(s)
    for f in found:
        if f.kind == inspection.ALTLOCS:
            continue  # one line per residue instead (:func:`_altlocs`)
        if f.kind == inspection.UNKNOWN:
            out.append(Problem(f.kind, f.label, f.text, f.warn, f.residue, (LEAVE, DELETE),
                               LEAVE))  # fmt: skip
        elif f.kind == inspection.MISSING:
            if f.label in stubs:
                continue  # removed, not built
            backbone = set(inspection.BACKBONE[int(s.res_kind[f.residue])]) & set(f.atoms)
            if backbone:
                shown.append(Problem(f.kind, f.label, f.text, f.warn, f.residue))
            else:
                text = f"Missing atoms: {', '.join(f.atoms)}"
                out.append(Problem(f.kind, f.label, text, f.warn, f.residue, (BUILD, LEAVE),
                                   BUILD))  # fmt: skip
        elif f.kind == inspection.GAP:
            out.append(_gap(s, f, buildable))
        elif f.kind == inspection.TRUNCATED:
            kind = repair.ACE if f.residue in ends.open_n else repair.NME
            out.append(Problem(END, f.label, f"{f.text}: {kind} cap", residue=f.residue,
                               actions=(CAP, LEAVE), default=CAP))  # fmt: skip
        else:
            shown.append(Problem(f.kind, f.label, f.text, f.warn, f.residue))
    rank = {kind: k for k, kind in enumerate(ORDER)}
    out.sort(key=lambda p: rank[p.kind])
    return out + shown


def _residue(s: Structure, label: str) -> int:
    return next((r for r in range(s.n_residues) if s.residue_label(r) == label), -1)


def _altlocs(s: Structure) -> list[Problem]:
    chosen = s.default_altlocs
    out = []
    for r in sorted(chosen):
        if s.altloc_group[r] != r:
            continue
        span = s.altloc_span(r)
        letters = s.altloc[span]
        occupancy = s.occupancy[span]
        kinds = sorted({str(x) for x in letters if x})
        mean = {x: float(occupancy[letters == x].mean()) for x in kinds}
        best = chosen[r]
        order = [best] + [x for x in kinds if x != best]
        text = "Alternate locations " + ", ".join(f"{x} ({mean[x]:.2f})" for x in order)
        out.append(Problem(inspection.ALTLOCS, s.residue_label(r), text, residue=r,
                           actions=tuple(LETTER + x for x in order),
                           default=LETTER + best))  # fmt: skip
    return out


def _shared(s: Structure) -> list[Problem]:
    return [Problem(SHARED, removed, f"Shares its site with {kept}: the less occupied",
                    residue=_residue(s, removed), actions=(REMOVE, LEAVE), default=REMOVE)
            for removed, kept in repair.shared_sites(s)[1]]  # fmt: skip


def _buildable_gaps(s: Structure, loop_max: int) -> dict[str, int]:
    """Gap label → how many residues building it puts in (lone residues and loops)."""
    out: dict[str, int] = {}
    found = inspection.ends(s)
    for a in sorted(found.open_c):
        b = a + 1
        if b in found.open_n and s.chain_of[a] == s.chain_of[b] and repair.one_missing(s, a, b):
            out[gap_label(s, a, b)] = 1
    for g in loops.gaps(s, loop_max):
        out[gap_label(s, g.before, g.after)] = len(g.names)
    return out


def gap_label(s: Structure, a: int, b: int) -> str:
    return f"{s.residue_label(a)}{inspection.SPAN}{s.residue_label(b)}"


def _gap(s: Structure, f: inspection.Finding, buildable: Mapping[str, int]) -> Problem:
    size = buildable.get(f.label)
    if size is None:
        return Problem(inspection.GAP, f.label, f"{f.text}: too long to build", f.warn,
                       f.residue, (CAP, LEAVE), CAP)  # fmt: skip
    near = _near_ligand(s, f.residue)
    risky = size > LONG_LOOP or near
    text = f.text + (": near a ligand" if near else "")
    return Problem(inspection.GAP, f.label, text, True, f.residue, (BUILD, CAP, LEAVE),
                   CAP if risky else BUILD)  # fmt: skip


def _near_ligand(s: Structure, r: int) -> bool:
    ligand = np.flatnonzero((s.atom_kind == LIGAND) & (s.element != HYDROGEN))
    if not len(ligand) or r < 0 or r + 1 >= s.n_residues:
        return False
    x = s.xyz()
    ends = np.r_[np.arange(*s.atoms_of(r).indices(s.n_atoms)),
                 np.arange(*s.atoms_of(r + 1).indices(s.n_atoms))]  # fmt: skip
    d = np.linalg.norm(x[ends][:, None] - x[ligand][None], axis=-1)
    return bool((d < NEAR_LIGAND).any())


# -- fixing --------------------------------------------------------------------------------
def fix(
    s: Structure,
    picks: Mapping[str, str],
    library: Library,
    cancel: CancelToken | None = None,
    loop_max: int = LOOP_MAX,
) -> tuple[Structure, list[Done]]:
    """*s* with the actions *picks* names (problem key → action) taken, kind by kind in
    :data:`ORDER`; ``LEAVE`` and a key no longer found do nothing. Returns what was done."""
    done: list[Done] = []
    for kind in ORDER:
        wanted = {k: a for k, a in picks.items() if k.startswith(f"{kind}:") and a != LEAVE}
        if not wanted:
            continue
        now = [p for p in issues(s, library, cancel, loop_max) if p.kind == kind]
        todo = [(p, wanted[p.key]) for p in now if p.key in wanted and wanted[p.key] in p.actions]
        if todo:
            s, made = _fix_kind(s, kind, todo, library, cancel, loop_max)
            done += made
    return s, done


def _fix_kind(s, kind, todo, library, cancel, loop_max) -> tuple[Structure, list[Done]]:
    done: list[Done] = []
    if kind == inspection.ALTLOCS:
        for p, action in todo:
            r = _residue(s, p.label)
            letter = action[len(LETTER) :]
            span = s.altloc_span(r)
            only = np.zeros(s.n_atoms, bool)
            only[span] = True
            s = repair.one_location(s, {r: letter}, only=only)
            done.append(Done(p.key, p.label, f"Alternate location {letter} kept"))
    elif kind == SHARED:
        labels = {p.label for p, _ in todo}
        s, removed = repair.shared_sites(s, only=labels)
        done += [Done(key_of(kind, gone), gone, f"Removed: shares its site with {kept}")
                 for gone, kept in removed]  # fmt: skip
    elif kind == inspection.UNKNOWN:
        gone = np.isin(s.residue_of, [_residue(s, p.label) for p, _ in todo])
        s = edit.delete(s, gone)
        done += [Done(p.key, p.label, "Deleted: no template") for p, _ in todo]
    elif kind == STUB:
        s, removed = repair.remove_stubs(s, only={p.label for p, _ in todo})
        done += [Done(key_of(kind, label), label, "Removed: too incomplete to build on")
                 for label in removed]  # fmt: skip
    elif kind == inspection.MISSING:
        only = frozenset(_residue(s, p.label) for p, _ in todo)
        s = repair.build_missing(s, library, cancel, only=only)
        done += [Done(p.key, p.label, f"Built {p.text[len('Missing atoms: '):]}")
                 for p, _ in todo]  # fmt: skip
    elif kind == inspection.GAP:
        for p, action in todo:
            s, one = _fix_gap(s, p, action, library, cancel, loop_max)
            done.append(one)
    elif kind == END:
        for p, _ in todo:
            r = _residue(s, p.label)
            found = inspection.ends(s)
            cap = repair.ACE if r in found.open_n else repair.NME
            made = repair.cap(s, r, cap)
            if made is None:
                done.append(Done(p.key, p.label, f"Not capped: no backbone for an {cap}", False))
            else:
                s = made
                done.append(Done(p.key, p.label, f"Capped with {cap}"))
    return s, done


def _fix_gap(s, p: Problem, action: str, library, cancel, loop_max) -> tuple[Structure, Done]:
    a = _residue(s, p.label.split(inspection.SPAN)[0])
    b = a + 1
    if action == CAP:
        capped = repair.cap(s, a, repair.NME)
        s = capped if capped is not None else s
        b = _residue(s, p.label.split(inspection.SPAN)[1])
        after = repair.cap(s, b, repair.ACE)
        s = after if after is not None else s
        if capped is None and after is None:
            return s, Done(p.key, p.label, "Not capped: no backbone for the caps", False)
        return s, Done(p.key, p.label, "Ends capped with NME and ACE")
    others = _other_gaps(s, p.label, loop_max)
    filled, built = repair.fill_single_gaps(s, skip=others)
    if built:
        new = frozenset(_residue(filled, x) for x in built)
        filled = repair.build_missing(filled, library, cancel, only=new)
        return filled, Done(p.key, p.label, f"Built {', '.join(built)}")
    closed_s, closed = loops.close_gaps(s, library, loop_max, cancel, skip=others)
    if closed:
        return closed_s, Done(p.key, p.label, f"Loop built: {', '.join(closed[0].residues)}")
    return s, Done(p.key, p.label, "Not built: no loop closed", False)


def _other_gaps(s: Structure, label: str, loop_max: int) -> Collection[str]:
    return [g for g in _buildable_gaps(s, loop_max) if g != label]
