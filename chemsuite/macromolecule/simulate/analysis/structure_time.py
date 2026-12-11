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

"""What a protein's structure does over a run: secondary structure and backbone torsions
(MD_ANALYSIS_PLAN, T3).

- **Secondary structure**: :func:`chemsuite.macromolecule.structure.secondary.assign_frames`,
  the cartoon's reduced DSSP (Kabsch & Sander 1983), per frame: helix (α), strand (a ladder of
  bridges) or coil (3-10 and π helices, turns, bends and lone bridges included).
- **φ, ψ, χ1** (IUPAC-IUB 1970): φ is C(i−1)–N–CA–C, ψ is N–CA–C–N(i+1), χ1 is N–CA–CB–XG
  (CG, or OG, OG1, SG, CG1 by residue). φ needs the previous residue joined by its peptide
  bond (C–N under :data:`PEPTIDE` Å), ψ the next. χ1's three wells are those of Lovell et
  al. (Proteins 2000, 40, 389): p (+60°), t (180°) and m (−60°), each 120° wide.

Qt-free: numpy and the structure.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.macromolecule.structure import secondary
from chemsuite.macromolecule.structure.model import AMINO, COIL, HELIX, STRAND, Structure

from . import geometry

PEPTIDE = 2.0
#: the atom that closes χ1, by residue (CG otherwise)
GAMMA = {"SER": "OG", "THR": "OG1", "CYS": "SG", "VAL": "CG1", "ILE": "CG1"}
NO_CHI1 = ("GLY", "ALA")
STATES = {HELIX: "Helix", STRAND: "Strand", COIL: "Coil"}
#: χ1's wells: name and center (degrees)
WELLS = (("p", 60.0), ("t", 180.0), ("m", -60.0))


def secondary_frames(s: Structure, frames: np.ndarray, residues: np.ndarray) -> np.ndarray:
    """The state (HELIX, STRAND, COIL) of each of *residues* in each frame: ``(k, r)``."""
    return secondary.assign_frames(s, frames)[:, residues]


@dataclass(frozen=True)
class Torsions:
    """φ, ψ and χ1 of residues over frames (degrees; NaN where a residue has none)."""

    residues: np.ndarray  # residue indices
    phi: np.ndarray  # (k, r)
    psi: np.ndarray
    chi1: np.ndarray


def _atom(s: Structure, residue: int, name: str) -> int:
    span = s.atoms_of(residue)
    hits = np.flatnonzero(s.name[span.start : span.stop] == name)
    return span.start + int(hits[0]) if len(hits) else -1


def quartets(s: Structure, residues: np.ndarray) -> dict[str, np.ndarray]:
    """For each of *residues*, the four atoms of φ, ψ and χ1 (``(r, 4)`` each, −1 rows where
    the angle is not defined)."""
    xyz = s.xyz(0)
    out = {name: np.full((len(residues), 4), -1, np.int64) for name in ("phi", "psi", "chi1")}
    for k, r in enumerate(int(r) for r in residues):
        if s.res_kind[r] != AMINO:
            continue
        n, ca, c = (_atom(s, r, name) for name in ("N", "CA", "C"))
        if min(n, ca, c) < 0:
            continue
        chain = s.chain_of[r]
        if r > 0 and s.chain_of[r - 1] == chain:
            before = _atom(s, r - 1, "C")
            if before >= 0 and np.linalg.norm(xyz[before] - xyz[n]) < PEPTIDE:
                out["phi"][k] = (before, n, ca, c)
        if r + 1 < s.n_residues and s.chain_of[r + 1] == chain:
            after = _atom(s, r + 1, "N")
            if after >= 0 and np.linalg.norm(xyz[c] - xyz[after]) < PEPTIDE:
                out["psi"][k] = (n, ca, c, after)
        name = str(s.res_name[r])
        if name not in NO_CHI1:
            cb, gamma = _atom(s, r, "CB"), _atom(s, r, GAMMA.get(name, "CG"))
            if min(cb, gamma) >= 0:
                out["chi1"][k] = (n, ca, cb, gamma)
    return out


def torsions(s: Structure, frames: np.ndarray, residues: np.ndarray) -> Torsions:
    """φ, ψ and χ1 of each of *residues* (amino acids) in each of *frames* ``(k, n, 3)``."""
    found = quartets(s, residues)
    frames = np.asarray(frames, np.float64)
    values = {}
    for name, atoms in found.items():
        out = np.full((len(frames), len(residues)), np.nan)
        ok = np.flatnonzero(atoms[:, 0] >= 0)
        if len(ok):
            a, b, c, d = (frames[:, atoms[ok, j]].reshape(-1, 3) for j in range(4))
            out[:, ok] = geometry.dihedral(a, b, c, d).reshape(len(frames), len(ok))
        values[name] = out
    return Torsions(np.asarray(residues), values["phi"], values["psi"], values["chi1"])


def wells(chi1: np.ndarray) -> dict[str, float]:
    """The share of the frames (where χ1 is defined) in each of :data:`WELLS`."""
    held = chi1[~np.isnan(chi1)]
    out = {}
    for name, center in WELLS:
        off = (held - center + 180.0) % 360.0 - 180.0
        out[name] = float((np.abs(off) < 60.0).mean()) if len(held) else float("nan")
    return out
