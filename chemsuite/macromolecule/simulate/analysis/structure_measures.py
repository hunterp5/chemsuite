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

"""T3's measures of a run (MD_ANALYSIS_PLAN): radius of gyration, SASA, secondary structure,
backbone torsions and a ligand's torsions, each as the values per frame (:class:`Values`), the
tables per residue (:class:`Table`) and the residue colors (:class:`Colors`) it gives.
:mod:`.engine` runs them beside T1's and T2's.

Qt-free: numpy and the structure.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np

from chemsuite.macromolecule.structure.model import AMINO, COIL, HELIX, STRAND, WATER, Structure
from chemsuite.macromolecule.workspace.md_measures import ALONE, BY_ATOM, NO_WEIGHT, Measure

from . import geometry, sasa, stability
from . import structure_time as over_time

SASA_MEAN = "Mean SASA (Å²)"
#: the residue-by-frame torsions table's rows at most: past it, frames are strided
MOST_RAMACHANDRAN_ROWS = 200_000


@dataclass(frozen=True)
class Values:
    """A value per frame."""

    name: str
    unit: str
    values: np.ndarray
    circular: bool = False


@dataclass(frozen=True)
class Table:
    """Rows of one measure, for the window of tables of its *title*."""

    title: str  # "SASA", "Secondary Structure", "Torsions", "Ramachandran"
    columns: dict[str, list]


@dataclass(frozen=True)
class Colors:
    """A value per residue to color the protein by, graded as its *kind* says."""

    name: str
    kind: str  # the measure's kind
    residues: tuple[int, ...]
    values: tuple[float, ...]


@dataclass(frozen=True)
class Measured:
    values: list[Values] = field(default_factory=list)
    tables: list[Table] = field(default_factory=list)
    colors: list[Colors] = field(default_factory=list)


def radius_of_gyration(s: Structure, m: Measure, frames: np.ndarray, atoms: np.ndarray):
    weights = None if m.get("weight") == NO_WEIGHT else stability.masses(s.element[atoms])
    found = stability.radius_of_gyration(frames[:, atoms], weights)
    return Measured([Values(m.name, "Å", found)])


def surface(
    s: Structure,
    m: Measure,
    frames: np.ndarray,
    atoms: np.ndarray,
    active: np.ndarray,
    progress: Callable[[int, int], None] | None = None,
    cancel=None,
) -> Measured:
    """A SASA: the set's total per frame, and its mean per residue (or atom)."""
    if m.get("context") == ALONE:
        around = atoms
    else:  # everything in the complex but water, which is solvent
        around = np.flatnonzero(active & (s.res_kind[s.residue_of] != WATER))
    each = sasa.areas_over(frames, s.element, atoms, around, progress, cancel)  # (k, m)
    out = Measured([Values(m.name, "Å²", each.sum(axis=1))])
    if m.get("per") == BY_ATOM:
        labels = [s.atom_label(int(a)) for a in atoms]
        residues = s.residue_of[atoms]
        means, sds = each.mean(axis=0), each.std(axis=0)
    else:
        residues, inverse = np.unique(s.residue_of[atoms], return_inverse=True)
        per = np.zeros((len(frames), len(residues)))
        np.add.at(per.T, inverse, each.T)
        labels = [s.residue_label(int(r)) for r in residues]
        means, sds = per.mean(axis=0), per.std(axis=0)
    out.tables.append(Table("SASA", {
        "Measure": [m.name] * len(labels), "Residue": labels,
        SASA_MEAN: [round(float(v), 2) for v in means],
        "SD (Å²)": [round(float(v), 2) for v in sds]}))  # fmt: skip
    if m.get("color") and m.get("per") != BY_ATOM:
        out.colors.append(Colors(m.name, m.kind, tuple(int(r) for r in residues),
                                 tuple(float(v) for v in means)))  # fmt: skip
    return out


def _amino(s: Structure, atoms: np.ndarray) -> np.ndarray:
    residues = np.unique(s.residue_of[atoms])
    return residues[s.res_kind[residues] == AMINO]


def secondary_structure(s: Structure, m: Measure, frames: np.ndarray, atoms: np.ndarray):
    """How many of the set's residues are helix, strand and coil per frame, and each residue's
    shares."""
    residues = _amino(s, atoms)
    states = over_time.secondary_frames(s, frames, residues)  # (k, r)
    out = Measured()
    for code, title in over_time.STATES.items():
        out.values.append(Values(f"{m.name} {title}", "residues", (states == code).sum(1) * 1.0))
    shares = {code: (states == code).mean(axis=0) for code in over_time.STATES}
    most = np.argmax(np.stack([shares[c] for c in (COIL, HELIX, STRAND)]), axis=0)
    codes = np.array([COIL, HELIX, STRAND])[most]
    columns: dict[str, list] = {
        "Measure": [m.name] * len(residues),
        "Residue": [s.residue_label(int(r)) for r in residues],
    }
    for code, title in over_time.STATES.items():
        columns[f"{title} (%)"] = [round(100.0 * float(v), 2) for v in shares[code]]
    columns["Most Often"] = [over_time.STATES[int(c)] for c in codes]
    out.tables.append(Table("Secondary Structure", columns))
    if m.get("color"):
        out.colors.append(Colors(m.name, m.kind, tuple(int(r) for r in residues),
                                 tuple(float(c) for c in codes)))  # fmt: skip
    return out


def _angle(values: np.ndarray, how) -> float | str:
    held = values[~np.isnan(values)]
    return round(how(held), 2) if len(held) else ""


def backbone_torsions(
    s: Structure, m: Measure, frames: np.ndarray, atoms: np.ndarray, numbers: np.ndarray
) -> Measured:
    """φ, ψ and χ1 per residue (circular means and SDs, χ1's wells), and the residue-by-frame
    φ and ψ for a Ramachandran plot. *numbers* are the frames' numbers as the player shows
    them."""
    residues = _amino(s, atoms)
    found = over_time.torsions(s, frames, residues)
    labels = [s.residue_label(int(r)) for r in residues]
    columns: dict[str, list] = {"Measure": [m.name] * len(residues), "Residue": labels}
    for title, values in (("φ", found.phi), ("ψ", found.psi), ("χ1", found.chi1)):
        columns[f"{title} Mean (°)"] = [_angle(values[:, k], geometry.circular_mean)
                                       for k in range(len(residues))]  # fmt: skip
        columns[f"{title} SD (°)"] = [_angle(values[:, k], geometry.circular_sd)
                                     for k in range(len(residues))]  # fmt: skip
    wells = [over_time.wells(found.chi1[:, k]) for k in range(len(residues))]
    for name, _center in over_time.WELLS:
        columns[f"χ1 {name} (%)"] = ["" if np.isnan(w[name]) else round(100.0 * w[name], 2)
                                     for w in wells]  # fmt: skip
    out = Measured(tables=[Table("Torsions", columns)])
    both = np.flatnonzero(~np.isnan(found.phi).any(0) & ~np.isnan(found.psi).any(0))
    step = max(1, -(-len(frames) * len(both) // MOST_RAMACHANDRAN_ROWS))
    kept = np.arange(0, len(frames), step)
    rows: dict[str, list] = {"Measure": [], "Residue": [], "Frame": [], "φ (°)": [], "ψ (°)": []}
    for k in both:
        rows["Measure"].extend([m.name] * len(kept))
        rows["Residue"].extend([labels[k]] * len(kept))
        rows["Frame"].extend(int(numbers[f]) for f in kept)
        rows["φ (°)"].extend(round(float(v), 2) for v in found.phi[kept, k])
        rows["ψ (°)"].extend(round(float(v), 2) for v in found.psi[kept, k])
    if rows["Residue"]:
        out.tables.append(Table("Ramachandran", rows))
    return out


def ligand_torsions(names: tuple[str, ...], quartets, frames: np.ndarray) -> Measured:
    """A dihedral per frame for each of a ligand's rotatable bonds."""
    out = Measured()
    for name, atoms in zip(names, quartets, strict=True):
        points = [np.asarray(frames[:, int(a)], np.float64) for a in atoms]
        out.values.append(Values(name, "°", geometry.dihedral(*points), circular=True))
    return out
