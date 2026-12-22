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
"""One bond's strain profile: the molecule's own energy as the bond is turned around the
circle (docs/TORSION_PLAN.md Q6).

Where the crystal histogram says how often this *kind* of bond is seen at an angle, the
profile says what turning *this* molecule's bond there costs it, so a common angle that this
molecule cannot reach shows up as a disagreement between the two.

The scan is relaxed: at each angle the torsion is held with a constraint and the rest of the
molecule is minimized, as :mod:`chemsuite.chem.torsions.fix` relaxes a turn, so the clash a turn
makes is taken up by the rest of the molecule rather than left in the profile. It is walked
both ways around the circle from the pose and the lower energy kept at each angle: one sweep
drags a trapped neighbor around with it and leaves a step behind.

The energy is MMFF94 (UFF where MMFF has no parameters), the molecule on its own: gas phase,
no solvent, and for a ligand in a protein no protein.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from . import histogram
from .bonds import Torsion, dihedrals
from .graded import signed
from .library import Library
from .rotate import turned
from .score import RT

MAX_ITERS = 2000  # most minimization steps at each angle of the scan
PASS = 200  # steps per call to the minimizer, which is asked again until it says it is done
SETTLE = 4000  # steps relaxing the pose before the scan starts
#: turns from the pose that a walk sets out from, each walked both ways and the lowest energy
#: kept at every angle. More starts cost more and can only lower the profile; two of them put
#: the walk's dependence on where it began inside the Q6 gate (docs/torsions/q6-review.md).
STARTS = (0.0, 90.0)
#: angles scanned, spread evenly around the circle and interpolated between. 36 follows a scan
#: of all 72 bins to 0.59 kcal/mol at the median and costs half as much
#: (docs/torsions/q6-review.md).
POINTS = 36
#: how far either side of the angle the held torsion may move while the rest of the molecule does
TOLERANCE = 0.1
FORCE = 1000.0  # kcal/mol/rad² on the held torsion: enough that it does not drift
MMFF94, UFF = "MMFF94", "UFF"
#: energies above this are drawn flat: past it the Boltzmann weight is already far below the
#: plot's floor, and a single bad clash would otherwise squash the rest of the curve
CEILING = 20.0


@dataclass(frozen=True)
class Profile:
    """One bond's relaxed scan: *energies* is :data:`histogram.BINS` values in kcal/mol above
    the scan's lowest point, at the same bin centers the crystal histogram uses. *force_field*
    is "" when neither MMFF94 nor UFF has parameters for the molecule, and *energies* is then
    empty: there is no profile to show."""

    bond: tuple[int, int]
    energies: np.ndarray
    force_field: str

    def __bool__(self) -> bool:
        return bool(self.force_field)

    def at(self, angle: float) -> float:
        """The profile read at one angle, interpolated between bin centers as the histogram is."""
        if not self.force_field:
            return float("nan")
        return float(histogram.at(self.energies, np.asarray([angle]))[0])


def weights(energies: np.ndarray) -> np.ndarray:
    """*energies* as Boltzmann weights, 1 at the lowest point: the same 0-1 scale the crystal
    histogram is read on, so the two curves share an axis."""
    return np.exp(-np.asarray(energies, np.float64) / RT)


def prepared(mol: Chem.Mol, conf_id: int) -> tuple[Chem.Mol, int]:
    """*mol* with explicit hydrogens and only conformer *conf_id*, and that conformer's id.
    Hydrogens are added at the end, so the heavy atoms keep their indices and the quadruples
    the score reads still name the same atoms."""
    work = Chem.Mol(mol)
    keep = work.GetConformer(conf_id).GetId()
    for conf in list(work.GetConformers()):
        if conf.GetId() != keep:
            work.RemoveConformer(conf.GetId())
    return Chem.AddHs(work, addCoords=True), keep


def _parameters(mol: Chem.Mol):
    """The molecule's MMFF94 properties and the name of the field to use, or (None, "") when
    neither MMFF94 nor UFF has parameters for it."""
    properties = AllChem.MMFFGetMoleculeProperties(mol)
    if properties is not None and AllChem.MMFFHasAllMoleculeParams(mol):
        return properties, MMFF94
    return None, UFF if AllChem.UFFHasAllMoleculeParams(mol) else ""


def _field(mol: Chem.Mol, properties, name: str, conf_id: int):
    if name == MMFF94:
        return AllChem.MMFFGetMoleculeForceField(mol, properties, confId=conf_id)
    return AllChem.UFFGetMoleculeForceField(mol, confId=conf_id)


def _hold(field, name: str, quad, angle: float) -> None:
    """Hold *quad* at *angle* while the rest of the molecule moves."""
    a, b, c, d = (int(i) for i in quad)
    # RDKit reads a constraint on (-180, 180); an angle at the far side of the circle is
    # written as the negative one, which is the same dihedral.
    degrees = signed(angle)
    degrees = degrees + 360.0 if degrees <= -180.0 + TOLERANCE else degrees
    degrees = degrees - 360.0 if degrees >= 180.0 - TOLERANCE else degrees
    constrain = field.MMFFAddTorsionConstraint if name == MMFF94 else field.UFFAddTorsionConstraint
    constrain(a, b, c, d, False, degrees - TOLERANCE, degrees + TOLERANCE, FORCE)


def _minimize(mol: Chem.Mol, conf_id: int, properties, name: str, quad, angle: float, iters: int):
    """Relax *mol* in place with the torsion held at *angle*, to convergence or *iters* steps,
    and return its energy there. The energy is read from a fresh field, so the constraint's own
    penalty is not in it: an unconverged minimization is the main thing that puts a step into a
    profile, so the loop keeps going until the minimizer says it is done."""
    done = 0
    while done < iters:
        field = _field(mol, properties, name, conf_id)
        _hold(field, name, quad, angle)
        step = min(PASS, iters - done)
        if field.Minimize(maxIts=step) == 0:
            break
        done += step
    return float(_field(mol, properties, name, conf_id).CalcEnergy())


def _step(mol: Chem.Mol, conf_id: int, properties, name: str, quad, angle: float, max_iters: int):
    """*mol* turned to *angle* and relaxed around the held torsion, and its energy there."""
    work = turned(mol, conf_id, quad, angle)
    return work, _minimize(work, conf_id, properties, name, quad, angle, max_iters)


def _sweep(
    mol: Chem.Mol,
    conf_id: int,
    properties,
    name: str,
    quad,
    bins: list[int],
    max_iters: int,
    continuous: bool,
) -> dict[int, float]:
    """The bins of one sweep, in the order given: each angle relaxed from the geometry the
    angle before it reached, or (*continuous* False) from the pose every time."""
    out: dict[int, float] = {}
    work = mol
    for bin_ in bins:
        turn, out[bin_] = _step(
            work, conf_id, properties, name, quad, float(histogram.CENTERS[bin_]), max_iters
        )
        if continuous:
            work = turn
    return out


def _around(start: int, step: int, stride: int) -> list[int]:
    """The bins one sweep visits, from *start* and *stride* bins apart, once around the circle."""
    return [(start + n * stride * step) % histogram.BINS for n in range(histogram.BINS // stride)]


def _filled(scanned: dict[int, float], stride: int) -> np.ndarray:
    """The scanned bins spread over all of them, interpolated around the circle between those
    actually visited (*stride* 1: nothing to fill)."""
    bins = np.array(sorted(scanned), np.float64)
    values = np.array([scanned[int(b)] for b in bins], np.float64)
    if stride == 1:
        out = np.empty(histogram.BINS)
        out[bins.astype(np.int64)] = values
        return out
    wrapped = np.concatenate([bins - histogram.BINS, bins, bins + histogram.BINS])
    return np.interp(np.arange(histogram.BINS), wrapped, np.tile(values, 3))


def scan(
    mol: Chem.Mol,
    quad,
    conf_id: int = -1,
    *,
    bond: tuple[int, int] | None = None,
    max_iters: int = MAX_ITERS,
    both_ways: bool = True,
    points: int = POINTS,
    continuous: bool = True,
    starts: tuple[float, ...] | None = None,
) -> Profile:
    """The relaxed scan of the dihedral *quad* (a, b, c, d) of one conformer of *mol*. The
    molecule handed in is never changed. *points* angles are scanned, spread evenly around the
    circle and interpolated between (it must divide :data:`histogram.BINS`); *starts* are the
    angles the walks set out from, each walked both ways, and default to :data:`STARTS` turns
    from the pose. *continuous* False starts every angle from the pose instead of the angle
    before: that is how the walk is measured, not how it is used."""
    a, b, c, d = (int(i) for i in quad)
    if histogram.BINS % points:
        raise ValueError(f"points must divide {histogram.BINS}")
    work, conf_id = prepared(mol, conf_id)
    properties, name = _parameters(work)
    if not name:
        return Profile(bond or (b, c), np.empty(0), "")
    xyz = np.asarray(work.GetConformer(conf_id).GetPositions(), np.float64)
    angle = float(dihedrals(xyz, [(a, b, c, d)])[0])
    # The pose is relaxed at its own angle first: a crystal or embedded geometry sits well
    # above the field's minimum, and without this the scan spends the walk relaxing the rest
    # of the molecule and reads that as the bond's profile.
    _minimize(work, conf_id, properties, name, quad, angle, SETTLE)
    stride = histogram.BINS // points
    from_pose = STARTS if starts is None else tuple(a - angle for a in starts)
    sweeps = []
    for turn in from_pose:
        first = int(histogram.bin_of(np.asarray([angle + turn]))[0]) // stride * stride
        sweeps.append(_around(first, 1, stride))
        if both_ways:
            sweeps.append(_around(first, -1, stride))
    rows = [
        _filled(_sweep(work, conf_id, properties, name, quad, bins, max_iters, continuous), stride)
        for bins in sweeps
    ]
    energies = np.min(np.stack(rows), axis=0)
    return Profile(bond or (b, c), np.minimum(energies - energies.min(), CEILING), name)


def for_torsion(
    mol: Chem.Mol,
    torsion: Torsion,
    library: Library | None = None,
    conf_id: int = -1,
    **options,
) -> Profile:
    """The profile of one rotatable bond, scanned on the quadruple its score is read from, so
    the profile and the crystal histogram are drawn against the same angle."""
    match = library.match(torsion) if library is not None else None
    position = match.position if match is not None else len(torsion.quads) - 1
    return scan(mol, torsion.quads[position][0], conf_id, bond=torsion.bond, **options)
