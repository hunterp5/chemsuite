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
"""A kinase domain's conformation: DFG in, out or intermediate, the Modi & Dunbrack dihedral
cluster, and αC in or out (FAMILY_PLAN, F3).

Implemented from the paper, no code read: V. Modi and R. L. Dunbrack Jr., "Defining a new
nomenclature for the structures of active and inactive kinases", PNAS 116 (2019) 6818–6827.

- **Spatial group.** D1 is the distance from the αC-Glu(+4) Cα (the fourth residue after the
  conserved αC Glu) to the DFG-Phe Cζ, and D2 the distance from the β3-Lys Cα to it. The paper
  made its three groups by clustering and publishes no cutoffs, so :data:`SPATIAL`'s were set
  on the tune half of its own labels (``docs/families/f3-review.md``) and frozen before the
  test half was scored.
- **Dihedral cluster.** φ and ψ of X, Asp and Phe in X-DFG and the Phe χ1, compared with the
  centroids of the chain's own spatial group (the paper's SI Table S2) by
  D = (1/7) Σ 2(1 − cos Δθ). A chain within :data:`NOISE` (the paper's 0.3, about 21° on
  average) of its nearest centroid takes that cluster; any other is noise.
- **αC.** In when the β3-Lys Cβ and αC-Glu Cβ are within :data:`AC_IN` (10 Å), as the paper
  defines it.

The coordinates are passed in, so the conformation is the one shown: a model, an MD frame, a
minimized structure.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .model import DomainHit

#: SI Table S2 of Modi & Dunbrack 2019 (degrees): each cluster's spatial group and its centroid
#: (φX, ψX, φD, ψD, φF, ψF, χ1F)
CENTROIDS: dict[str, tuple[str, tuple[float, ...]]] = {
    "BLAminus": ("DFGin", (-129, 179, 61, 81, -97, 20, -71)),
    "BLAplus": ("DFGin", (-119, 168, 59, 34, -89, -8, 56)),
    "ABAminus": ("DFGin", (-112, -8, -141, 148, -128, 23, -64)),
    "BLBminus": ("DFGin", (-135, 175, 60, 65, -79, 145, -73)),
    "BLBplus": ("DFGin", (-125, 172, 60, 33, -85, 145, 49)),
    "BLBtrans": ("DFGin", (-106, 157, 69, 21, -62, 134, -145)),
    "BBAminus": ("DFGout", (-138, -176, -144, 104, -82, -9, -70)),
    "BABtrans": ("DFGinter", (-80, 128, -117, 24, -85, 133, -179)),
}
#: the largest distance from a centroid that still takes its cluster (the paper's)
NOISE = 0.3
#: β3-Lys Cβ to αC-Glu Cβ, in Å, at most which αC is in (the paper's)
AC_IN = 10.0
#: the spatial groups' cutoffs on D1 and D2 (Å): DFGout when D1 > ``d1_out``; else DFGin when
#: D2 >= ``d2_in``; else DFGinter. Set on the tune half (docs/families/f3-review.md).
SPATIAL = {"d1_out": 11.5, "d2_in": 10.75}  # the middle of each gap seen on the tune half
#: the PKA numbers of the residues the conformation is read from
NUMBERS = {"x": 183, "asp": 184, "phe": 185, "lys": 72, "glu": 91}
#: the αC-Glu(+4): this many chain positions after the αC Glu
GLU_PLUS = 4
ACTIVE = "BLAminus"


@dataclass(frozen=True)
class Conformation:
    spatial: str  # DFGin, DFGout or DFGinter; "" when it cannot be decided
    cluster: str  # a Table S2 cluster, "noise", or "" when it cannot be decided
    ac: str  # "αC-in", "αC-out", or ""
    d1: float  # Å, NaN when not measured
    d2: float
    distance: float  # to the nearest centroid of the spatial group, NaN when none
    ac_distance: float
    note: str  # what could not be measured, "" when all could

    @property
    def label(self) -> str:
        """``DFGin · BLAminus · αC-in``; the parts that could not be decided are left out."""
        return " · ".join(part for part in (self.spatial, self.cluster, self.ac) if part)

    @property
    def active(self) -> bool:
        """BLAminus with αC in: the paper's active conformation."""
        return self.cluster == ACTIVE and self.ac == "αC-in"


def anchors(hit: DomainHit, residue_at: np.ndarray) -> dict[str, int]:
    """The residues (indices into the structure) the conformation is read from: ``x``,
    ``asp``, ``phe``, ``lys``, ``glu`` and ``glu4``. One that is unaligned or not modeled is
    left out."""
    numbering = hit.numbering
    out: dict[str, int] = {}
    for key, number in NUMBERS.items():
        at = np.flatnonzero(numbering == number)
        if len(at) and residue_at[at[0]] >= 0:
            out[key] = int(residue_at[at[0]])
        if key == "glu" and len(at) and at[0] + GLU_PLUS < len(residue_at):
            plus = int(residue_at[at[0] + GLU_PLUS])
            if plus >= 0:
                out["glu4"] = plus
    return out


def _atom(structure, residue: int, name: str, active: np.ndarray | None) -> int:
    """The atom *name* of *residue* (the drawn location when *active* is given), or -1."""
    span = structure.atoms_of(residue)
    hits = np.flatnonzero(structure.name[span] == name) + span.start
    if active is not None:
        hits = hits[active[hits]]
    return int(hits[0]) if len(hits) else -1


def _dihedral(p: np.ndarray) -> float:
    """The dihedral angle (degrees) of four points."""
    b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def distance(angles: np.ndarray, centroid: np.ndarray) -> float:
    """The paper's dihedral distance: the mean of 2(1 − cos Δθ) over the angles."""
    delta = np.radians(np.asarray(angles, float) - np.asarray(centroid, float))
    return float(np.mean(2.0 * (1.0 - np.cos(delta))))


def nearest(angles: np.ndarray, spatial: str) -> tuple[str, float]:
    """The cluster of *spatial*'s centroids nearest *angles*, and how near (the cluster is
    ``noise`` past :data:`NOISE`)."""
    best, near = "", np.inf
    for name, (group, centroid) in CENTROIDS.items():
        if group == spatial and (d := distance(angles, np.array(centroid))) < near:
            best, near = name, d
    if not best:
        return "", float("nan")
    return (best if near <= NOISE else "noise"), near


def spatial_group(d1: float, d2: float) -> str:
    if d1 > SPATIAL["d1_out"]:
        return "DFGout"
    return "DFGin" if d2 >= SPATIAL["d2_in"] else "DFGinter"


def classify(structure, found: dict[str, int], xyz: np.ndarray,
             active: np.ndarray | None = None) -> Conformation:  # fmt: skip
    """The conformation of the domain whose :func:`anchors` are *found*, at *xyz* (an atom's
    position each, as shown); *active* picks the drawn location of an atom with several."""
    nan = float("nan")
    missing: list[str] = []

    def at(key: str, name: str) -> np.ndarray | None:
        residue = found.get(key, -1)
        atom = _atom(structure, residue, name, active) if residue >= 0 else -1
        return xyz[atom].astype(float) if atom >= 0 else None

    # αC: Lys Cβ – Glu Cβ
    lys_cb, glu_cb = at("lys", "CB"), at("glu", "CB")
    ac_distance = nan
    ac = ""
    if lys_cb is not None and glu_cb is not None:
        ac_distance = float(np.linalg.norm(lys_cb - glu_cb))
        ac = "αC-in" if ac_distance <= AC_IN else "αC-out"
    else:
        missing.append("β3 Lys or αC Glu not modeled")

    # the spatial group: the Phe Cζ against the Glu(+4) and Lys Cα
    phe = found.get("phe", -1)
    cz, glu4_ca, lys_ca = at("phe", "CZ"), at("glu4", "CA"), at("lys", "CA")
    if phe >= 0 and cz is None and str(structure.res_name[phe]) not in ("PHE", "TYR"):
        # a DLG or DWG kinase: no Cζ to place (a DYG's Tyr has one where the Phe's would be)
        missing.append(f"DFG has {str(structure.res_name[phe]).title()}, no Cζ")
    d1 = d2 = nan
    spatial = ""
    if cz is not None and glu4_ca is not None and lys_ca is not None:
        d1 = float(np.linalg.norm(glu4_ca - cz))
        d2 = float(np.linalg.norm(lys_ca - cz))
        spatial = spatial_group(d1, d2)
    elif not missing or not missing[-1].startswith("DFG has"):
        missing.append("DFG Phe, αC Glu(+4) or β3 Lys not modeled")

    # the dihedrals: φ/ψ of X, Asp and Phe, the Phe χ1
    cluster, near = "", nan
    if spatial:
        angles = _angles(structure, found, xyz, active)
        if angles is None:
            missing.append("X-DFG backbone not modeled")
        else:
            cluster, near = nearest(angles, spatial)
    return Conformation(spatial, cluster, ac, d1, d2, near, ac_distance, "; ".join(missing))


def _angles(structure, found: dict[str, int], xyz: np.ndarray,
            active: np.ndarray | None) -> np.ndarray | None:  # fmt: skip
    """φX, ψX, φD, ψD, φF, ψF, χ1F in degrees, or None when an atom is missing."""
    x, asp, phe = found.get("x", -1), found.get("asp", -1), found.get("phe", -1)
    if min(x, asp, phe) < 0 or not (asp == x + 1 and phe == asp + 1):
        return None
    before, after = x - 1, phe + 1
    if before < 0 or after >= structure.n_residues:
        return None
    if structure.chain_of[before] != structure.chain_of[phe] or (
            structure.chain_of[after] != structure.chain_of[phe]):  # fmt: skip
        return None
    wanted = [(before, "C"), (x, "N"), (x, "CA"), (x, "C"), (asp, "N"), (asp, "CA"),
              (asp, "C"), (phe, "N"), (phe, "CA"), (phe, "C"), (after, "N"),
              (phe, "CB"), (phe, "CG")]  # fmt: skip
    atoms = [_atom(structure, residue, name, active) for residue, name in wanted]
    if min(atoms) < 0:
        return None
    p = xyz[np.array(atoms)].astype(float)
    c0, nx, cax, cx, nd, cad, cd, nf, caf, cf, n1, cbf, cgf = range(13)
    quads = [(c0, nx, cax, cx), (nx, cax, cx, nd), (cx, nd, cad, cd), (nd, cad, cd, nf),
             (cd, nf, caf, cf), (nf, caf, cf, n1), (nf, caf, cbf, cgf)]  # fmt: skip
    return np.array([_dihedral(p[list(q)]) for q in quads])
