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

"""The measures a chemist picked, run over a run's frames (MD_ANALYSIS_PLAN, T1).

:func:`resolve` reads each measure's atom sets on the structure: a selection's text through
:func:`chemsuite.macromolecule.structure.select.select` (with the session's named selections),
atoms named by uid through the structure's uids. :func:`analyse` then measures every frame:

* a **series** per RMSD, distance, angle or dihedral (a value per frame, with its summary: mean,
  SD, min, max and, with a cutoff, the share of frames on its side);
* a **profile** per RMSF (a value per residue or atom).

The frames are the structure's (one position per atom, fitted on its α-carbons onto the
structure as shown, as the player reads them), so "the structure" as a reference is its own
coordinates. The Overview (D4's analysis of a ligand) is not run here but by
:mod:`..frames_analysis`.

Qt-free: numpy and the structure.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass

import numpy as np

from chemsuite.core.jobs import CancelToken, check
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.structure.select import SelectionError, select
from chemsuite.macromolecule.workspace.md_measures import (
    ABOVE,
    ANGLE,
    AVERAGE,
    BY_ATOM,
    DIHEDRAL,
    DISTANCE,
    FIRST,
    GEOMETRY,
    OVERVIEW,
    RMSD,
    RMSF,
    TITLES,
    AtomSet,
    Measure,
)

from . import geometry
from . import rmsd as fits

FRAME, TIME = "Frame", "Time (ns)"
UNITS = {RMSD: "Å", RMSF: "Å", DISTANCE: "Å", ANGLE: "°", DIHEDRAL: "°"}


class MeasureError(ValueError):
    """A measure that cannot be run on this structure, in words."""


@dataclass(frozen=True)
class Resolved:
    """A measure with its atom sets read on the structure (atom indices)."""

    measure: Measure
    sets: tuple[np.ndarray, ...]


@dataclass(frozen=True)
class Series:
    """A value per frame."""

    name: str
    unit: str
    values: np.ndarray
    cutoff: float = 0.0  # 0: none
    side: str = ""
    circular: bool = False  # a dihedral: its mean and SD are circular

    @property
    def column(self) -> str:
        return f"{self.name} ({self.unit})"

    def share(self) -> float:
        """The share of frames on the cutoff's side of it (NaN without one)."""
        if self.cutoff <= 0 or not len(self.values):
            return float("nan")
        held = self.values >= self.cutoff if self.side == ABOVE else self.values <= self.cutoff
        return float(held.mean())

    def summary(self) -> dict[str, float]:
        v = self.values
        mean = geometry.circular_mean(v) if self.circular else float(v.mean())
        sd = geometry.circular_sd(v) if self.circular else float(v.std())
        return {"mean": mean, "sd": sd, "min": float(v.min()), "max": float(v.max()),
                "share": self.share()}  # fmt: skip


@dataclass(frozen=True)
class Profile:
    """A value per residue or atom: an RMSF."""

    name: str
    unit: str
    labels: tuple[str, ...]  # each residue's or atom's label
    residues: tuple[int, ...]  # each one's residue index
    values: np.ndarray
    colour: bool = False  # color the protein by it


@dataclass(frozen=True)
class Results:
    """The measures of a run's frames: ``frames[first::stride]`` of those read."""

    frame_ps: float
    first: int
    stride: int
    n_frames: int
    series: tuple[Series, ...] = ()
    profiles: tuple[Profile, ...] = ()

    def frame_number(self, index: int) -> int:
        """The number the player shows for frame *index* of those analyzed (from 1)."""
        return self.first + index * self.stride + 1

    def frame_columns(self) -> dict[str, list]:
        """Frame, Time and a column per series."""
        numbers = [self.frame_number(i) for i in range(self.n_frames)]
        out: dict[str, list] = {
            FRAME: numbers,
            TIME: [round(k * self.frame_ps / 1000.0, 6) for k in numbers],
        }
        for series in self.series:
            out[_unique(series.column, out)] = [float(v) for v in series.values]
        return out

    def profile_columns(self) -> dict[str, list]:
        """A row per residue (or atom) of each profile: Measure, Residue, the value."""
        out: dict[str, list] = {"Measure": [], "Residue": [], "RMSF (Å)": []}
        for profile in self.profiles:
            out["Measure"].extend([profile.name] * len(profile.labels))
            out["Residue"].extend(profile.labels)
            out["RMSF (Å)"].extend(float(v) for v in profile.values)
        return out

    def summary_columns(self) -> dict[str, list]:
        """A row per series: its mean, SD, min, max and share of frames past its cutoff."""
        out: dict[str, list] = {"Measure": [], "Unit": [], "Mean": [], "SD": [], "Min": [],
                                "Max": [], "Frames Within Cutoff (%)": []}  # fmt: skip
        for series in self.series:
            got = series.summary()
            out["Measure"].append(series.name)
            out["Unit"].append(series.unit)
            for name, key in (("Mean", "mean"), ("SD", "sd"), ("Min", "min"), ("Max", "max")):
                out[name].append(round(got[key], 4))
            share = got["share"]
            out["Frames Within Cutoff (%)"].append(
                None if np.isnan(share) else round(100.0 * share, 2)
            )
        return out


def _unique(name: str, taken: Mapping[str, object]) -> str:
    out, n = name, 2
    while out in taken:
        out, n = f"{name} {n}", n + 1
    return out


# -- reading the atoms ---------------------------------------------------------------------------
def atoms_of(
    s: Structure,
    atoms: AtomSet,
    active: np.ndarray,
    named: Mapping[str, np.ndarray] | None = None,
    model: int = 0,
) -> np.ndarray:
    """The active atoms *atoms* names, as indices. :exc:`MeasureError` when its text cannot
    be read or an atom it names is gone."""
    if atoms.uids:
        index = s.indices(np.asarray(atoms.uids, np.int64))
        if (index < 0).any():
            gone = int((index < 0).sum())
            raise MeasureError(f"{gone} of its atoms are no longer in the structure")
        return index[active[index]]
    try:
        mask = select(s, atoms.text, named=named, model=model)
    except SelectionError as err:
        raise MeasureError(f"“{atoms.text}”: {err}") from err
    return np.flatnonzero(mask & active)


def resolve(
    s: Structure,
    measure: Measure,
    active: np.ndarray,
    named: Mapping[str, np.ndarray] | None = None,
    model: int = 0,
) -> Resolved:
    """*measure*'s atom sets read on *s*. :exc:`MeasureError` for one a run cannot measure."""
    if measure.kind == OVERVIEW:
        return Resolved(measure, ())
    sets = tuple(atoms_of(s, a, active, named, model) for a in measure.atoms)
    for k, found in enumerate(sets):
        if not len(found):
            raise MeasureError(f"{measure.name}: {_set_title(measure.kind, k)} has no atom "
                               "in the run")  # fmt: skip
    if measure.kind in (RMSD, RMSF) and len(sets[1]) < 3:
        raise MeasureError(f"{measure.name}: fitting takes at least 3 atoms")
    return Resolved(measure, sets)


def _set_title(kind: str, k: int) -> str:
    if kind in (RMSD, RMSF):
        return ("the atoms measured", "the atoms fitted on")[k]
    return f"point {k + 1}"


# -- measuring -----------------------------------------------------------------------------------
def analyse(
    s: Structure,
    frames: np.ndarray,
    frame_ps: float,
    measures: Sequence[Resolved],
    *,
    reference: np.ndarray | None = None,
    first: int = 0,
    stride: int = 1,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> Results:
    """Run *measures* over *frames* ``(k, n, 3)`` of *s*, :data:`frame_ps` apart in the run
    (before *stride*). *reference* is the structure's coordinates (its own by default); *first*
    and *stride* say which frames of those read these are, so the numbers match the player's."""
    frames = np.asarray(frames)
    if frames.ndim != 3 or frames.shape[1:] != (s.n_atoms, 3) or not len(frames):
        raise ValueError(f"frames of {s.n_atoms} atoms are (k, n, 3), at least one")
    structure = s.xyz(0) if reference is None else np.asarray(reference)
    series: list[Series] = []
    profiles: list[Profile] = []
    work = [m for m in measures if m.measure.kind != OVERVIEW]
    for done, item in enumerate(work):
        check(cancel)
        if progress is not None:
            progress(done, len(work))
        m = item.measure
        if m.kind == RMSD:
            series.append(_rmsd(item, frames, structure))
        elif m.kind == RMSF:
            profiles.append(_rmsf(s, item, frames))
        elif m.kind in GEOMETRY:
            values = geometry.measure(frames, item.sets)
            series.append(Series(m.name, UNITS[m.kind], values, float(m.get("cutoff")),
                                 str(m.get("side")), circular=m.kind == DIHEDRAL))  # fmt: skip
    return Results(frame_ps, first, stride, len(frames), tuple(series), tuple(profiles))


def _rmsd(item: Resolved, frames: np.ndarray, structure: np.ndarray) -> Series:
    of, on = item.sets
    chosen = item.measure.get("reference")
    if chosen == FIRST:
        reference = np.asarray(frames[0], dtype=np.float64)
    elif chosen == AVERAGE:
        reference = fits.average(frames, on)
    else:
        reference = np.asarray(structure, dtype=np.float64)
    return Series(item.measure.name, UNITS[RMSD], fits.rmsd(frames, reference, of, on))


def _rmsf(s: Structure, item: Resolved, frames: np.ndarray) -> Profile:
    of, on = item.sets
    values = fits.rmsf(frames, of, on)
    m = item.measure
    colour = bool(m.get("colour"))
    if m.get("per") == BY_ATOM:
        labels = tuple(s.atom_label(int(a)) for a in of)
        return Profile(m.name, UNITS[RMSF], labels, tuple(int(r) for r in s.residue_of[of]),
                       values, colour)  # fmt: skip
    residues, means = fits.per_residue(values, s.residue_of[of])
    labels = tuple(s.residue_label(int(r)) for r in residues)
    return Profile(m.name, UNITS[RMSF], labels, tuple(int(r) for r in residues), means, colour)


def default_name(kind: str, labels: Sequence[str]) -> str:
    """A measure's name from its points' labels: ``Distance A/ASP 855 – A/LYS 745``."""
    title = TITLES[kind]
    if kind in GEOMETRY and labels:
        return f"{title} {' – '.join(labels)}"
    return title
