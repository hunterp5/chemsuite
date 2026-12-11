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

"""MM/GBSA: the end-point binding energy of a complex, in GBn2 (``docs/GBSA_PLAN.md``, G1).

One geometry, three systems. The complex is split into a receptor and a ligand
(:meth:`~.spec.SystemSpec.subset`), each is evaluated where it already stands, and the binding
energy is the difference:

    ΔE = E(complex) − E(receptor) − E(ligand)

Because every part keeps the complex's own coordinates, each bonded term appears identically on
both sides of that subtraction and cancels exactly — measured at 10⁻¹¹ kcal/mol in G0, not
assumed. What is left is what MM/GBSA is:

    ΔE = ΔE_vdW + ΔE_elec + ΔE_GB + ΔE_SA

**This is not a ΔG.** There is no entropy term and no standard state: it ranks poses of one
series, and :data:`LABEL` is what the app shows so that it cannot be read as an absolute
affinity.

The first three terms come from the worker (:mod:`.worker_gbsa`), which has OpenMM. The fourth
is computed here, because the worker's interpreter has neither numba nor chemsuite:
:func:`nonpolar` is the Shrake–Rupley surface T3 already built and gated against MDTraj
(:mod:`.analysis.sasa`), times :data:`SURFACE_TENSION`. That is Amber's convention and the
comparator's; OpenMM's own ACE term uses 0.0054 kcal/mol/Å² and a different surface, and G0
measured the two 2.16 kcal/mol apart, so the GB force the worker builds carries **no** nonpolar
term (:mod:`.worker_gbsa` says how).

Qt-free: numpy, scipy and numba, through :mod:`.analysis.sasa`.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from chemsuite.macromolecule.simulate.analysis import sasa
from chemsuite.macromolecule.simulate.spec import CAP, MOLECULE, PROTEIN, Subset, SystemSpec

#: kcal/mol/Å² of buried surface: Amber's `surften`, which `MMPBSA.py` uses with no offset
#: (`MMPBSA_mods/input_parser.py`) and which G0 gated our areas against
SURFACE_TENSION = 0.0072
#: what the app calls the number, everywhere a chemist sees it. Never "ΔG": there is no entropy
#: term in it (``docs/GBSA_PLAN.md``).
LABEL = "MM/GBSA ΔE"
#: the terms of the energy, in the order they are reported
TERMS = ("vdw", "elec", "gb", "sa")
#: the elements GBn2 was fitted for: its α, β and γ and its screening parameters are given per
#: element, and these are the ones it has (plus phosphorus for nucleic acids). Every other
#: element — a halogen above fluorine above all — falls on OpenMM's defaults (1.0, 0.8, 4.851
#: and screen 0.5), which is a guess, not a parameter. Amber does the same thing, so the two
#: still agree; the chemist is told instead of the number quietly meaning less
#: (``docs/gbsa/g0-review.md``, gate 5).
PARAMETERIZED = frozenset([1, 6, 7, 8, 15, 16])
#: atomic numbers to symbols, for the note :func:`fallbacks` writes (the elements that reach it
#: are a ligand's, so this covers what a drug-like molecule carries)
SYMBOLS = {5: "B", 9: "F", 11: "Na", 12: "Mg", 14: "Si", 17: "Cl", 19: "K", 20: "Ca", 26: "Fe",
           30: "Zn", 33: "As", 34: "Se", 35: "Br", 53: "I"}  # fmt: skip


class GbsaError(ValueError):
    """A complex MM/GBSA cannot be asked for; the message says why."""


@dataclass(frozen=True)
class GbsaSpec:
    """How to score: the surface tension, and whether the complex is minimized first.

    *minimize* is off by default. G0 could not measure whether it helps the ranking (the engine
    did not exist), so the honest default is to score the pose as it was docked and to let the
    chemist ask for the minimization, which costs far more than the scoring does.
    """

    surface_tension: float = SURFACE_TENSION
    minimize: bool = False

    def __post_init__(self) -> None:
        if not np.isfinite(self.surface_tension):
            raise GbsaError("The surface tension must be a number")

    def to_json(self) -> dict[str, Any]:
        return {"surface_tension": self.surface_tension, "minimize": self.minimize}

    @classmethod
    def from_json(cls, saved: Any) -> GbsaSpec:
        if not isinstance(saved, dict):
            raise GbsaError("An MM/GBSA spec is a JSON object")
        tension = saved.get("surface_tension", SURFACE_TENSION)
        if not isinstance(tension, (int, float)) or isinstance(tension, bool):
            raise GbsaError("The surface tension must be a number")
        return cls(float(tension), bool(saved.get("minimize", False)))


@dataclass(frozen=True)
class Energy:
    """One system's energy, in kcal/mol, term by term."""

    vdw: float = 0.0
    elec: float = 0.0
    gb: float = 0.0
    sa: float = 0.0
    #: every bonded term together, kept only so that its cancellation can be shown (gate 3)
    bonded: float = 0.0

    @property
    def total(self) -> float:
        return self.vdw + self.elec + self.gb + self.sa

    def to_json(self) -> dict[str, float]:
        return {"vdw": self.vdw, "elec": self.elec, "gb": self.gb, "sa": self.sa,
                "bonded": self.bonded}  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> Energy:
        if not isinstance(saved, dict):
            raise GbsaError("An energy is a JSON object")
        return cls(*(float(saved.get(k, 0.0)) for k in (*TERMS, "bonded")))


def difference(complexed: Energy, receptor: Energy, ligand: Energy) -> Energy:
    """*complexed* − *receptor* − *ligand*, term by term."""
    return Energy(
        vdw=complexed.vdw - receptor.vdw - ligand.vdw,
        elec=complexed.elec - receptor.elec - ligand.elec,
        gb=complexed.gb - receptor.gb - ligand.gb,
        sa=complexed.sa - receptor.sa - ligand.sa,
        bonded=complexed.bonded - receptor.bonded - ligand.bonded,
    )


@dataclass(frozen=True)
class GbsaResult:
    """What one complex scored: the difference, the three parts it came from, and the caveats."""

    delta: Energy
    complexed: Energy
    receptor: Energy
    ligand: Energy
    #: element symbols in the ligand that GBn2 has no parameters for (:func:`fallbacks`)
    fallbacks: tuple[str, ...] = ()

    @property
    def total(self) -> float:
        """The number the app shows, kcal/mol. Not a ΔG: see :data:`LABEL`."""
        return self.delta.total

    @property
    def note(self) -> str:
        """What to say beside the number, or "" when there is nothing to say."""
        if not self.fallbacks:
            return ""
        which = ", ".join(self.fallbacks)
        return f"GBn2 has no parameters for {which}; its solvation is approximated"

    def to_json(self) -> dict[str, Any]:
        return {"delta": self.delta.to_json(), "complex": self.complexed.to_json(),
                "receptor": self.receptor.to_json(), "ligand": self.ligand.to_json(),
                "fallbacks": list(self.fallbacks)}  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> GbsaResult:
        if not isinstance(saved, dict):
            raise GbsaError("An MM/GBSA result is a JSON object")
        parts = [Energy.from_json(saved.get(k)) for k in ("complex", "receptor", "ligand")]
        fallbacks = saved.get("fallbacks") or []
        if not isinstance(fallbacks, list):
            raise GbsaError("The fallbacks are a list of element symbols")
        return cls(Energy.from_json(saved.get("delta")), *parts,
                   tuple(str(s) for s in fallbacks))  # fmt: skip


def split(system: SystemSpec, ligand: int) -> tuple[Subset, Subset, Subset]:
    """*system* as (complex, receptor, ligand), the ligand being residue *ligand*.

    The receptor is everything else the force field parameterizes. **Water and ions are left
    out of both parts**: a crystal water in the interface would otherwise be scored as part of
    the receptor, where it contributes a large and arbitrary desolvation term that no MM/GBSA
    convention includes. Implicit solvent is the whole point — the water is the continuum.
    """
    if not 0 <= ligand < len(system.residues):
        raise GbsaError(f"No residue {ligand} to score")
    if system.residues[ligand].kind != MOLECULE:
        raise GbsaError(f"{system.residues[ligand].label} is not a small molecule")
    keep = [r for r, row in enumerate(system.residues) if row.kind in (MOLECULE, PROTEIN, CAP)]
    receptor = [r for r in keep if r != ligand]
    if not receptor:
        raise GbsaError("The complex has no receptor to bind to")
    return system.subset(keep), system.subset(receptor), system.subset([ligand])


def fallbacks(spec: SystemSpec) -> tuple[str, ...]:
    """The element symbols in *spec* that GBn2 has no parameters for, in atomic-number order."""
    found = sorted({int(z) for z in spec.element} - PARAMETERIZED)
    return tuple(SYMBOLS.get(z, f"element {z}") for z in found)


def nonpolar(
    xyz: np.ndarray,
    parts: tuple[Subset, Subset, Subset],
    tension: float = SURFACE_TENSION,
) -> tuple[float, float, float]:
    """The nonpolar term (kcal/mol) of the complex, the receptor and the ligand at *xyz*.

    *xyz* is the whole system's coordinates (Å, its own order), and each part's atoms index into
    it. Every atom of a part is measured against that part alone, which is what makes the
    difference the buried area: in the complex the receptor shields the ligand, apart it does
    not.
    """
    xyz = np.asarray(xyz, np.float64)
    out = []
    for part in parts:
        atoms = np.asarray(part.atoms, np.int64)
        if not len(atoms):
            out.append(0.0)
            continue
        here = xyz[atoms]
        elements = np.asarray(part.spec.element, np.int64)
        areas = sasa.areas(here, elements, np.arange(len(atoms)))
        out.append(float(tension * areas.sum()))
    return out[0], out[1], out[2]


def assemble(
    mm: tuple[Energy, Energy, Energy],
    surface: tuple[float, float, float],
    ligand: SystemSpec,
) -> GbsaResult:
    """One result from the worker's MM and GB terms *mm* and the *surface* terms measured here."""
    parts = tuple(replace(energy, sa=area) for energy, area in zip(mm, surface, strict=True))
    return GbsaResult(difference(*parts), *parts, fallbacks(ligand))
