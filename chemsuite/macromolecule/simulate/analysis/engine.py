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
* a **profile** per RMSF (a value per residue or atom);
* **contacts** per Contacts measure (:mod:`.contacts`): which interactions between its two sets
  held in which frames, a series of how many held in each, and a 0/1 frames column for each
  held in at least :data:`MIN_OCCUPANCY` of them (the most held, at most
  :data:`MOST_CONTACT_COLUMNS`);
* T4's (:mod:`.pca`): a PCA's scores as series (not plotted over time), with its eigenvalues,
  each residue's share of each component and each component as a mode of the whole structure;
  a cross-correlation matrix of its atoms;
* T3's (:mod:`.structure_measures`): a radius of gyration and a ligand's torsions as series; a
  SASA and the secondary structure as series and tables per residue; the backbone torsions as
  tables. Every series' summary also gives where it settled, its standard error and its drift
  (:mod:`.stability`).

The frames are the structure's (one position per atom, fitted on its α-carbons onto the
structure as shown, as the player reads them), so "the structure" as a reference is its own
coordinates. The Overview (D4's analysis of a ligand) is not run here but by
:mod:`..frames_analysis`.

Qt-free: numpy and the structure.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace

import numpy as np

from chemsuite.core.jobs import CancelToken, check
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.structure.select import SelectionError, compile_selection, select
from chemsuite.macromolecule.structure.select import evaluate as evaluate_selection
from chemsuite.macromolecule.workspace.md_measures import (
    ABOVE,
    ANGLE,
    AVERAGE,
    BY_ATOM,
    CONTACTS,
    COUNT,
    DCCM,
    DIHEDRAL,
    DISTANCE,
    DYNAMIC_KINDS,
    FIRST,
    GEOMETRY,
    LIGAND_TORSIONS,
    MASS,
    NEAREST,
    OVERVIEW,
    PCA,
    RG,
    RMSD,
    RMSF,
    SASA,
    SECONDARY,
    TITLES,
    TORSIONS,
    AtomSet,
    Measure,
)

from . import contacts as contact
from . import dynamic, geometry, pca, stability
from . import ligand_torsions as rotors
from . import rmsd as fits
from . import structure_measures as t3

FRAME, TIME = "Frame", "Time (ns)"
UNITS = {RMSD: "Å", RMSF: "Å", DISTANCE: "Å", ANGLE: "°", DIHEDRAL: "°", CONTACTS: "count",
         RG: "Å", SASA: "Å²"}  # fmt: skip
#: a series with more than this share of frames empty (a dynamic set that held nothing) gets no
#: equilibration
MOST_EMPTY = 0.1
#: a contact held in fewer frames than this share has no frames column of its own
MIN_OCCUPANCY = 0.05
#: contact columns at most per measure, the most held kept
MOST_CONTACT_COLUMNS = 40
OCCUPANCY = "Occupancy (%)"
SETTLED, DRIFT = "Equilibrated At (ns)", "Drift (/ns)"
#: heavy atoms a ligand needs for its pose (and torsions) to be followed
LIGAND_ATOMS = 4


class MeasureError(ValueError):
    """A measure that cannot be run on this structure, in words."""


@dataclass(frozen=True)
class Resolved:
    """A measure with its atom sets read on the structure (atom indices); a dynamic set's
    indices are empty and its compiled selection is in :attr:`dynamic` instead."""

    measure: Measure
    sets: tuple[np.ndarray, ...]
    labels: tuple[str, ...] = ()  # a Ligand Torsions' torsions, a set (four atoms) each
    dynamic: tuple[Callable | None, ...] = ()  # per set: its compiled selection, if dynamic
    named: Mapping[str, np.ndarray] | None = None  # the saved selections a dynamic set reads

    def per_frame(self, k: int):
        """Set *k* as :mod:`.dynamic` takes it: its indices, or its compiled selection."""
        made = self.dynamic[k] if k < len(self.dynamic) else None
        return self.sets[k] if made is None else made

    @property
    def is_dynamic(self) -> bool:
        """Whether it is measured frame by frame: a set read on every frame, or the nearest
        atoms of two sets."""
        nearest = self.measure.kind == DISTANCE and self.measure.get("between") == NEAREST
        return nearest or any(d is not None for d in self.dynamic)


@dataclass(frozen=True)
class Series:
    """A value per frame."""

    name: str
    unit: str
    values: np.ndarray
    cutoff: float = 0.0  # 0: none
    side: str = ""
    circular: bool = False  # a dihedral: its mean and SD are circular
    plot: bool = True  # plotted over time (a PCA's scores are plotted against each other)

    @property
    def column(self) -> str:
        return f"{self.name} ({self.unit})"

    def share(self) -> float:
        """The share of frames on the cutoff's side of it, of those with a value (NaN without
        a cutoff)."""
        v = self.values[np.isfinite(self.values)]
        if self.cutoff <= 0 or not len(v):
            return float("nan")
        held = v >= self.cutoff if self.side == ABOVE else v <= self.cutoff
        return float(held.mean())

    def summary(self) -> dict[str, float]:
        """Mean, SD, min, max and share, over the frames with a value (a dynamic set may hold
        nothing in some: NaN)."""
        v = self.values[np.isfinite(self.values)]
        if not len(v):
            return dict.fromkeys(("mean", "sd", "min", "max", "share"), float("nan"))
        mean = geometry.circular_mean(v) if self.circular else float(v.mean())
        sd = geometry.circular_sd(v) if self.circular else float(v.std())
        return {"mean": mean, "sd": sd, "min": float(v.min()), "max": float(v.max()),
                "share": self.share()}  # fmt: skip

    @property
    def empty_share(self) -> float:
        """The share of frames without a value."""
        return float((~np.isfinite(self.values)).mean()) if len(self.values) else 0.0


@dataclass(frozen=True)
class Profile:
    """A value per residue or atom: an RMSF."""

    name: str
    unit: str
    labels: tuple[str, ...]  # each residue's or atom's label
    residues: tuple[int, ...]  # each one's residue index
    values: np.ndarray
    color: bool = False  # color the protein by it


@dataclass(frozen=True)
class Contacts:
    """A Contacts measure's interactions, frame by frame."""

    name: str
    held: contact.Held
    color: bool = False  # color each residue by its highest occupancy


@dataclass(frozen=True)
class Components:
    """A PCA measure's result: the analysis, and each residue's share of each component."""

    name: str
    unit: str  # of the scores: Å, or amu½ Å mass-weighted
    found: pca.Principal
    residues: tuple[int, ...]  # the measured atoms' residues
    labels: tuple[str, ...]  # their labels
    shares: np.ndarray  # (c, residues) %
    color: bool = False  # color the protein by the first component's shares
    on: tuple[int, ...] = ()  # the atoms it was fitted on

    def score_names(self) -> tuple[str, ...]:
        return tuple(f"{self.name} PC{j + 1}" for j in range(len(self.found.sigma)))

    def frames(self, component: int, onto: np.ndarray, count: int, amplitude: float):
        """*component*'s frames (:meth:`.pca.Principal.frames`) fitted on the fit atoms onto
        *onto* ``(n, 3)``, the structure as shown."""
        moving = self.found.frames(component, count, amplitude)
        on = np.asarray(self.on, dtype=np.int64)
        turn, shift = fits.transforms(self.found.base[None, on], np.asarray(onto)[on])
        k = len(moving)
        placed = fits.apply(moving, np.repeat(turn, k, axis=0), np.repeat(shift, k, axis=0))
        return placed.astype(np.float32)


@dataclass(frozen=True)
class Correlation:
    """A cross-correlation measure's matrix, labeled by its atoms (residues when one each)."""

    name: str
    labels: tuple[str, ...]
    matrix: np.ndarray  # (n, n), −1 to 1


@dataclass(frozen=True)
class Results:
    """The measures of a run's frames: ``frames[first::stride]`` of those read."""

    frame_ps: float
    first: int
    stride: int
    n_frames: int
    series: tuple[Series, ...] = ()
    profiles: tuple[Profile, ...] = ()
    contacts: tuple[Contacts, ...] = ()
    tables: tuple[t3.Table, ...] = ()
    colors: tuple[t3.Colors, ...] = ()
    components: tuple[Components, ...] = ()
    correlations: tuple[Correlation, ...] = ()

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
        for found in self.contacts:
            held = found.held
            kept = [r for r, share in enumerate(held.occupancy) if share >= MIN_OCCUPANCY]
            for row in kept[:MOST_CONTACT_COLUMNS]:
                out[_unique(held.pairs[row].title, out)] = [int(h) for h in held.frames[row]]
        return out

    def contact_columns(self) -> dict[str, list]:
        """A row per interaction that held, of each Contacts measure, the most held first:
        Measure, Kind, its two ends and its occupancy."""
        out: dict[str, list] = {"Measure": [], "Kind": [], "A": [], "B": [], "Pair": [],
                                OCCUPANCY: []}  # fmt: skip
        for found in self.contacts:
            for pair, share in zip(found.held.pairs, found.held.occupancy, strict=True):
                out["Measure"].append(found.name)
                out["Kind"].append(contact.found_in.NAMES[pair.kind])
                out["A"].append(pair.a)
                out["B"].append(pair.b)
                out["Pair"].append(pair.title)
                out[OCCUPANCY].append(round(100.0 * float(share), 2))
        return out

    def profile_columns(self) -> dict[str, list]:
        """A row per residue (or atom) of each profile: Measure, Residue, the value."""
        out: dict[str, list] = {"Measure": [], "Residue": [], "RMSF (Å)": []}
        for profile in self.profiles:
            out["Measure"].extend([profile.name] * len(profile.labels))
            out["Residue"].extend(profile.labels)
            out["RMSF (Å)"].extend(float(v) for v in profile.values)
        return out

    def table_columns(self) -> dict[str, dict[str, list]]:
        """Each title's tables (SASA, Secondary Structure, Torsions, Ramachandran), the rows of
        every measure of it joined."""
        out: dict[str, dict[str, list]] = {}
        for table in self.tables:
            joined = out.setdefault(table.title, {})
            for name, values in table.columns.items():
                joined.setdefault(name, []).extend(values)
        return out

    def summary_columns(self) -> dict[str, list]:
        """A row per series: its mean, SD, min, max, share of frames past its cutoff, and (not
        for an angle) where it settled, its effective samples, standard error and drift."""
        out: dict[str, list] = {"Measure": [], "Unit": [], "Mean": [], "SD": [], "Min": [],
                                "Max": [], "Frames Within Cutoff (%)": [], SETTLED: [],
                                "Effective Samples": [], "SE": [], DRIFT: []}  # fmt: skip
        step_ns = self.frame_ps * self.stride / 1000.0
        for series in self.series:
            if series.circular or series.empty_share > MOST_EMPTY:
                for name in (SETTLED, "Effective Samples", "SE", DRIFT):
                    out[name].append(None)
            else:  # the few empty frames left out
                found = stability.equilibration(series.values[np.isfinite(series.values)],
                                                step_ns)  # fmt: skip
                start = self.frame_number(found.start) * self.frame_ps / 1000.0
                out[SETTLED].append(round(start, 4))
                out["Effective Samples"].append(round(found.n_effective, 1))
                out["SE"].append(round(found.error, 4))
                out[DRIFT].append(round(found.drift, 4))
            got = series.summary()
            out["Measure"].append(series.name)
            out["Unit"].append(series.unit)
            for name, key in (("Mean", "mean"), ("SD", "sd"), ("Min", "min"), ("Max", "max")):
                out[name].append(None if np.isnan(got[key]) else round(got[key], 4))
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
    """*measure*'s atom sets read on *s*. :exc:`MeasureError` for one a run cannot measure.
    A Ligand Torsions' bond orders come from the structure and the built-in templates, never
    the online dictionary (this runs as the pane checks what it can analyze)."""
    if measure.kind == OVERVIEW:
        return Resolved(measure, ())
    if measure.kind == LIGAND_TORSIONS:
        return _ligand_torsions(s, measure, active)
    if any(a.dynamic for a in measure.atoms):
        return _dynamic(s, measure, active, named, model)
    sets = tuple(atoms_of(s, a, active, named, model) for a in measure.atoms)
    for k, found in enumerate(sets):
        if not len(found):
            raise MeasureError(f"{measure.name}: {_set_title(measure.kind, k)} has no atom "
                               "in the run")  # fmt: skip
    if measure.kind in (RMSD, RMSF, PCA, DCCM) and len(sets[1]) < 3:
        raise MeasureError(f"{measure.name}: fitting takes at least 3 atoms")
    if measure.kind == DCCM:
        try:
            pca.check_size(len(sets[0]), 1, correlated=True)
        except pca.TooLarge as err:
            raise MeasureError(f"{measure.name}: {err}") from err
    return Resolved(measure, sets)


def _dynamic(s: Structure, measure: Measure, active, named, model: int) -> Resolved:
    """*measure* with a set read on every frame: that set compiled (and read once on the
    structure, to find a text that cannot be read or names no saved selection), the others read
    now. A set may hold nothing on the structure: ``water within 3.5 of`` a ligand often does."""
    if measure.kind not in DYNAMIC_KINDS:
        raise MeasureError(f"{measure.name}: a {TITLES[measure.kind]} takes fixed atoms, not "
                           "a selection read on every frame")  # fmt: skip
    sets, compiled = [], []
    for k, atoms in enumerate(measure.atoms):
        if not atoms.dynamic:
            found = atoms_of(s, atoms, active, named, model)
            if not len(found):
                raise MeasureError(f"{measure.name}: {_set_title(measure.kind, k)} has no "
                                   "atom in the run")  # fmt: skip
            sets.append(found)
            compiled.append(None)
            continue
        try:
            made = compile_selection(atoms.text)
            evaluate_selection(made, s, s.xyz(model), named)
        except SelectionError as err:
            raise MeasureError(f"{measure.name}: “{atoms.text}”: {err}") from err
        sets.append(np.empty(0, np.int64))
        compiled.append(made)
    return Resolved(measure, tuple(sets), (), tuple(compiled), dict(named or {}))


def _ligand_torsions(s: Structure, measure: Measure, active: np.ndarray) -> Resolved:
    from chemsuite.macromolecule.chem import ligands

    label = str(measure.get("ligand"))
    residue = ligands.residue_named(s, label) if label else -1
    if residue < 0:
        heavy = [r for r in ligands.row_residues(s)
                 if ((s.residue_of == r) & (s.element != 1)).sum() >= LIGAND_ATOMS]  # fmt: skip
        if label or not heavy:
            raise MeasureError(f"{measure.name}: {label or 'the structure'} has no ligand to "
                               "follow")  # fmt: skip
        residue = heavy[0]
    found = rotors.rotatable(s, residue, active)
    if not found:
        raise MeasureError(f"{measure.name}: {s.residue_label(residue)} has no rotatable bond")
    names = tuple(name for name, _atoms in found)
    return Resolved(measure, tuple(np.array(atoms) for _n, atoms in found), names)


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
    active: np.ndarray | None = None,
    water: np.ndarray | None = None,
    first: int = 0,
    stride: int = 1,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
    joint: bool = True,
) -> Results:
    """Run *measures* over *frames* ``(k, n, 3)`` of *s*, :data:`frame_ps` apart in the run
    (before *stride*). *reference* is the structure's coordinates (its own by default), *active* its
    atoms in the run (its active atoms by default); *water*
    ``(k, m, 3)`` the oxygens of the run's own waters in each frame, for water bridges (None: the
    structure's own waters alone); *first* and *stride* say which frames of those read these
    are, so the numbers match the player's. With *joint* False, PCA and cross-correlation
    measures are left to :func:`ensemble`, which takes several runs' frames at once."""
    frames = np.asarray(frames)
    if frames.ndim != 3 or frames.shape[1:] != (s.n_atoms, 3) or not len(frames):
        raise ValueError(f"frames of {s.n_atoms} atoms are (k, n, 3), at least one")
    structure = s.xyz(0) if reference is None else np.asarray(reference)
    active = s.active() if active is None else np.asarray(active, dtype=bool)
    series: list[Series] = []
    profiles: list[Profile] = []
    found: list[Contacts] = []
    tables: list[t3.Table] = []
    colors: list[t3.Colors] = []
    components: list[Components] = []
    correlations: list[Correlation] = []
    left = (OVERVIEW,) if joint else (OVERVIEW, PCA, DCCM)
    work = [m for m in measures if m.measure.kind not in left]
    k = len(frames)
    for done, item in enumerate(work):
        check(cancel)
        if progress is not None:
            progress(done * k, len(work) * k)
        m = item.measure
        if m.kind == RMSD:
            series.append(_rmsd(item, frames, structure))
        elif m.kind == RMSF:
            profiles.append(_rmsf(s, item, frames))
        elif item.is_dynamic or m.kind == COUNT:
            series.append(_per_frame(s, item, frames, water, active, cancel))
        elif m.kind in GEOMETRY:
            values = geometry.measure(frames, item.sets)
            series.append(Series(m.name, UNITS[m.kind], values, float(m.get("cutoff")),
                                 str(m.get("side")), circular=m.kind == DIHEDRAL))  # fmt: skip
        elif m.kind == PCA:
            within = None if progress is None else _within(progress, done * k, len(work) * k)
            made = components_of(s, item, [frames], within, cancel)
            components.append(made)
            series.extend(Series(name, made.unit, made.found.projections[0][:, j], plot=False)
                          for j, name in enumerate(made.score_names()))  # fmt: skip
        elif m.kind == DCCM:
            correlations.append(correlation_of(s, item, [frames], cancel))
        elif m.kind == CONTACTS:
            held = contact.held(
                s, frames, *item.sets, active, contact.kinds_of(str(m.get("kinds"))),
                by_atom=m.get("per") == BY_ATOM, water=water, cancel=cancel,
                progress=None if progress is None else _within(progress, done * k, len(work) * k),
            )  # fmt: skip
            found.append(Contacts(m.name, held, bool(m.get("color"))))
            series.append(Series(m.name, UNITS[CONTACTS], held.count()))
        else:
            within = None if progress is None else _within(progress, done * k, len(work) * k)
            measured = _structural(s, item, frames, active, first, stride, within, cancel)
            series.extend(Series(v.name, v.unit, v.values, circular=v.circular)
                          for v in measured.values)  # fmt: skip
            tables.extend(measured.tables)
            colors.extend(measured.colors)
    return Results(frame_ps, first, stride, len(frames), tuple(series), tuple(profiles),
                   tuple(found), tuple(tables), tuple(colors), tuple(components),
                   tuple(correlations))  # fmt: skip


def _per_frame(s, item: Resolved, frames, water, active, cancel) -> Series:
    """A measure read frame by frame (:mod:`.dynamic`): a Count, a geometry or radius of
    gyration of a set read on every frame, or a distance between nearest atoms."""
    m = item.measure
    view = dynamic.Frames.of(s, frames, water, item.named, active)
    if m.kind == COUNT:
        what = str(m.get("count"))
        return Series(m.name, what, dynamic.count(view, item.per_frame(0), what, cancel))
    if m.kind == RG:
        found = dynamic.radius_of_gyration(view, item.per_frame(0), m.get("weight") == MASS,
                                           cancel)  # fmt: skip
        return Series(m.name, UNITS[RG], found)
    sets = [item.per_frame(k) for k in range(len(item.sets))]
    if m.kind == DISTANCE and m.get("between") == NEAREST:
        values = dynamic.nearest(view, sets[0], sets[1], cancel)
    else:
        values = dynamic.between(view, sets, cancel)
    return Series(m.name, UNITS[m.kind], values, float(m.get("cutoff")), str(m.get("side")),
                  circular=m.kind == DIHEDRAL)  # fmt: skip


def _structural(s, item: Resolved, frames, active, first: int, stride: int, progress, cancel):
    """T3's measure *item* over *frames*."""
    m = item.measure
    if m.kind == RG:
        return t3.radius_of_gyration(s, m, frames, item.sets[0])
    if m.kind == SASA:
        return t3.surface(s, m, frames, item.sets[0], active, progress, cancel)
    if m.kind == SECONDARY:
        return t3.secondary_structure(s, m, frames, item.sets[0])
    if m.kind == TORSIONS:
        numbers = first + np.arange(len(frames)) * stride + 1
        return t3.backbone_torsions(s, m, frames, item.sets[0], numbers)
    if m.kind == LIGAND_TORSIONS:
        return t3.ligand_torsions(item.labels, item.sets, frames)
    raise ValueError(f"no measure of kind {m.kind!r}")


def ensemble(
    s: Structure,
    runs: Sequence[np.ndarray],
    measures: Sequence[Resolved],
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> tuple[tuple[Components, ...], tuple[Correlation, ...]]:
    """The PCA and cross-correlation *measures* over every frame of several *runs* of *s* at
    once (T4b): one average and one set of components for all of them, each run's scores kept
    apart (:attr:`.pca.Principal.projections`)."""
    components: list[Components] = []
    correlations: list[Correlation] = []
    work = [m for m in measures if m.measure.kind in (PCA, DCCM)]
    for done, item in enumerate(work):
        check(cancel)
        if progress is not None:
            progress(done, len(work))
        if item.measure.kind == PCA:
            components.append(components_of(s, item, runs, cancel=cancel))
        else:
            correlations.append(correlation_of(s, item, runs, cancel))
    return tuple(components), tuple(correlations)


def with_scores(results: Results, components: Sequence[Components], run: int) -> Results:
    """*results* of one of several runs with the joint *components* and the run's scores on
    them, as series (not plotted over time) after its own."""
    scores = [Series(name, made.unit, made.found.projections[run][:, j], plot=False)
              for made in components for j, name in enumerate(made.score_names())]  # fmt: skip
    return replace(results, series=(*results.series, *scores), components=tuple(components))


def components_of(
    s: Structure, item: Resolved, runs: Sequence[np.ndarray], progress=None, cancel=None
) -> Components:
    """A PCA measure *item* over every frame of *runs*. :exc:`MeasureError` when it has too
    many atoms for the frames."""
    of, on = item.sets
    m = item.measure
    masses = stability.masses(s.element[of]) if m.get("weight") == MASS else None
    try:
        found = pca.principal(runs, of, on, components=int(m.get("components")), masses=masses,
                              progress=progress, cancel=cancel)  # fmt: skip
    except pca.TooLarge as err:
        raise MeasureError(f"{m.name}: {err}") from err
    residues, shares = pca.residue_shares(found.vectors, s.residue_of[of])
    labels = tuple(s.residue_label(int(r)) for r in residues)
    unit = "amu½ Å" if masses is not None else "Å"
    return Components(m.name, unit, found, tuple(int(r) for r in residues), labels, shares,
                      bool(m.get("color")), tuple(int(a) for a in on))  # fmt: skip


def correlation_of(s: Structure, item: Resolved, runs: Sequence[np.ndarray], cancel=None):
    """A cross-correlation measure *item* over every frame of *runs*, labeled by residue when
    its atoms are one per residue, else by atom."""
    of, on = item.sets
    matrix = pca.correlation(runs, of, on, cancel)
    residues = s.residue_of[of]
    if len(np.unique(residues)) == len(of):
        labels = tuple(s.residue_label(int(r)) for r in residues)
    else:
        labels = tuple(s.atom_label(int(a)) for a in of)
    return Correlation(item.measure.name, labels, matrix)


def _within(progress: Callable[[int, int], None], start: int, total: int):
    """A measure's own progress over its frames, as a part of the whole from *start*."""
    return lambda f, _k: progress(start + f, total)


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
    color = bool(m.get("color"))
    if m.get("per") == BY_ATOM:
        labels = tuple(s.atom_label(int(a)) for a in of)
        return Profile(m.name, UNITS[RMSF], labels, tuple(int(r) for r in s.residue_of[of]),
                       values, color)  # fmt: skip
    residues, means = fits.per_residue(values, s.residue_of[of])
    labels = tuple(s.residue_label(int(r)) for r in residues)
    return Profile(m.name, UNITS[RMSF], labels, tuple(int(r) for r in residues), means, color)


def default_name(kind: str, labels: Sequence[str]) -> str:
    """A measure's name from its points' labels: ``Distance A/ASP 855 – A/LYS 745``."""
    title = TITLES[kind]
    if kind in GEOMETRY and labels:
        return f"{title} {' – '.join(labels)}"
    return title
