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
"""One bond's strain profile worked out with GFN2-xTB instead of MMFF94 (docs/QM_PLAN.md X4).

The question is the same one :mod:`.energy` answers — what turning *this* molecule's bond to each
angle costs it — and the answer is read on the same circle, at the same bin centers, into the same
:class:`~.energy.Profile`. What changes is the method: a semi-empirical Hamiltonian in place of a
force field, which is the point. A force field's torsion term is a fitted parameter for a bond
*type*; GFN2 works the barrier out from the electrons of the molecule in front of it, so a
conjugation or a hyperconjugation MMFF94 has no parameter for is in the profile rather than
missing from it.

**chemsuite walks the circle itself, one constrained optimization per angle.** xtb has a
``$scan`` block that says it does exactly this, and on 6.7.1 it **silently does nothing**: it
writes a frame per step to ``xtbscan.log``, every frame is the geometry it started from at the
energy it started at, the bias energy rises step by step while the unbiased energy never moves,
and it exits 0 with no warning (measured 2026-12-24, ``docs/qm/x4-review.md``). A caller that
trusted it would show a chemist a flat profile and call it a measurement. It is not used.

**Every point is checked against the angle it was asked for.** xtb's dihedral constraint is a
harmonic bias, not an exact restraint, so the optimizer can settle short of the angle the scan
asked for while reporting the energy of wherever it stopped. A point that lands further out than
:data:`TOLERANCE` is a refusal by name, not a number: it is the same decision
:mod:`chemsuite.chem.qm.run` makes about a constraint list xtb would not read.

**Anything xtb cannot do honestly raises** :class:`~chemsuite.chem.qm.errors.QmError`, where
:func:`.energy.scan` returns an empty profile when MMFF94 and UFF both have no parameters. The
difference is deliberate: a force field with no parameters is an ordinary thing that happens to
ordinary molecules and the pane says "no data", while every way this can fail is something the
chemist has to be told by name.

The cost is what makes this a choice and not the default: about a second per point against
MMFF94's milliseconds, so one bond is a minute rather than a second or two.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from chemsuite.chem.qm import run
from chemsuite.chem.qm.errors import QmError
from chemsuite.chem.qm.program import Program
from chemsuite.core.jobs import Canceled, CancelToken

from . import histogram, walk
from .bonds import Torsion, dihedrals
from .energy import CEILING, Profile, prepared
from .library import Library
from .rotate import side, turned

#: what a GFN2 profile is labeled with, the same name :mod:`chemsuite.chem.qm.ensemble` writes
#: onto a ranked ensemble, so one method has one name everywhere a chemist reads it
GFN2 = "GFN2-xTB"
#: the solvents a pane offers a scan in, as xtb spells them, and what each is called there. Gas
#: phase comes first: it is what MMFF94's curve and every other GFN2 number in chemsuite are.
WATER = run.WATER
SOLVENTS = {run.GAS: "In Gas Phase", WATER: "In Water"}

#: angles scanned, as :data:`.energy.POINTS` is for MMFF94. It must divide
#: :data:`.histogram.BINS`.
POINTS = 36
#: turns from the pose that a walk sets out from, each walked both ways.
#: **One, where MMFF94 affords two** (:data:`.energy.STARTS`): a second start doubles a scan that
#: already costs about a second a point, and what it buys is measured in ``docs/qm/x4-review.md``.
STARTS = (0.0,)
#: how hard the dihedral is held (Eh/rad²). **2.0, not xtb's own 0.5**: measured on a drug-sized
#: ligand, 0.5 lets a point settle 2.5° away from the angle it was asked for and 2.0 holds every
#: point within 0.6°, at no cost in time (``docs/qm/x4-review.md``).
FORCE_CONSTANT = 2.0
#: how far, in degrees, a point may end from the angle it was asked for before the profile is
#: refused. The constraint is a bias and not a restraint, so some give is expected; this is the
#: line past which the energy reported is no longer the energy of the angle it is reported at.
TOLERANCE = 5.0


@dataclass(frozen=True)
class Point:
    """One angle of the scan, as it actually came out.

    *asked* is the angle the scan constrained the dihedral to and *held* is where the optimizer
    left it, both in degrees on [0, 360); *energy* is in Hartree, as xtb printed it.
    """

    asked: float
    held: float
    energy: float
    seconds: float

    @property
    def drift(self) -> float:
        """How far *held* is from *asked*, in degrees, the short way around the circle."""
        return abs((self.held - self.asked + 180.0) % 360.0 - 180.0)


def scan(mol: Chem.Mol, quad, program: Program, conf_id: int = -1, **options) -> Profile:
    """The GFN2-xTB relaxed scan of the dihedral *quad* (a, b, c, d) of one conformer of *mol*.

    The molecule handed in is never changed. The arguments that shape the walk mean what they
    mean in :func:`.energy.scan`, so the two can be measured against each other: *points* angles
    spread evenly around the circle and interpolated between, *starts* the turns from the pose
    each walk sets out from, each walked both ways unless *both_ways* is false.

    Raises :class:`~chemsuite.chem.qm.errors.QmError` for every molecule and bond this cannot
    answer for honestly, and :class:`~chemsuite.core.jobs.Canceled` when *cancel* is set.
    *progress*, where it is given, is called after each point with the points done and the total.
    """
    return walked(mol, quad, program, conf_id, **options)[0]


def walked(
    mol: Chem.Mol,
    quad,
    program: Program,
    conf_id: int = -1,
    *,
    bond: tuple[int, int] | None = None,
    options: run.Options | None = None,
    cancel: CancelToken | None = None,
    points: int = POINTS,
    both_ways: bool = True,
    starts: tuple[float, ...] | None = None,
    force_constant: float = FORCE_CONSTANT,
    tolerance: float = TOLERANCE,
    progress: Callable[[int, int], None] | None = None,
) -> tuple[Profile, list[Point]]:
    """:func:`scan`, and every point of it as it actually came out.

    The points are what the benchmark measures and what gate 1 is read from — how far the
    optimizer let each angle drift, and what each one cost — and are of no use to a pane, which
    is why :func:`scan` drops them.

    *progress* is called after each point with the points done and the total, so a pane can show
    a scan it is waiting on: a GFN2 bond is 24 s at the median and up to nearly four minutes
    (``docs/qm/x4-review.md``), which is long enough to be owed a count.
    """
    a, b, c, d = (int(i) for i in quad)
    stride = walk.stride_for(points)
    work, conf_id = prepared(mol, conf_id)
    _turnable(work, (a, b, c, d))
    settings = options or run.Options()
    # The pose is relaxed at its own angle first, with nothing held, exactly as :data:`.energy
    # .SETTLE` relaxes it and for the same reason: a crystal or docked geometry sits well above
    # GFN2's own minimum, and without this the walk spends its first points relaxing the rest of
    # the molecule and reads that as the bond's profile.
    _, base = run.optimize(work, program, settings, cancel, conf_id)
    angle = float(dihedrals(_xyz(base, conf_id), [(a, b, c, d)])[0])
    from_pose = STARTS if starts is None else tuple(start - angle for start in starts)
    sweeps = walk.sweeps_for(angle, from_pose, stride, both_ways)
    total = sum(len(bins) for bins in sweeps)
    rows, seen = [], []
    for bins in sweeps:
        points_of = _sweep(base, conf_id, (a, b, c, d), program, settings, cancel,
                           bins, force_constant, tolerance,
                           progress, len(seen), total)  # fmt: skip
        seen.extend(points_of.values())
        rows.append(walk.filled({k: p.energy * run.HARTREE_KCAL for k, p in points_of.items()},
                                stride))  # fmt: skip
    return Profile(bond or (b, c), walk.lowest(rows, CEILING), labeled(settings.solvent)), seen


def labeled(solvent: str) -> str:
    """What a profile scanned in *solvent* is labeled with: a gas-phase curve and one in water
    are different numbers, and the label is all that tells them apart once they are drawn."""
    return f"{GFN2} in {solvent} (ALPB)" if solvent else GFN2


def quad_of(torsion: Torsion, library: Library | None = None):
    """The quadruple a bond's profile is scanned on: the one its score is read from, so that the
    profile and the crystal histogram are drawn against the same angle."""
    match = library.match(torsion) if library is not None else None
    position = match.position if match is not None else len(torsion.quads) - 1
    return torsion.quads[position][0]


def for_torsion(
    mol: Chem.Mol,
    torsion: Torsion,
    program: Program,
    library: Library | None = None,
    conf_id: int = -1,
    **options,
) -> Profile:
    """The GFN2 profile of one rotatable bond, scanned on the quadruple its score is read from,
    as :func:`.energy.for_torsion` scans the MMFF94 one."""
    quad = quad_of(torsion, library)
    return scan(mol, quad, program, conf_id, bond=torsion.bond, **options)


def _sweep(
    base: Chem.Mol,
    conf_id: int,
    quad: tuple[int, int, int, int],
    program: Program,
    settings: run.Options,
    cancel: CancelToken | None,
    bins: list[int],
    force_constant: float,
    tolerance: float,
    progress: Callable[[int, int], None] | None = None,
    done: int = 0,
    total: int = 0,
) -> dict[int, Point]:
    """One walk around the circle: each angle turned to from the geometry the angle before it
    reached, then relaxed with the dihedral held there.

    Each point is checked as it comes, rather than the whole scan at the end, so that a bond xtb
    will not hold costs a chemist one point of the walk and not all of it.

    *done* is how many points the scan's earlier sweeps already finished, so that *progress*
    counts the whole scan and not this sweep of it.
    """
    out: dict[int, Point] = {}
    current = base
    for bin_ in bins:
        if cancel is not None and cancel.canceled:
            raise Canceled
        asked = float(histogram.CENTERS[bin_])
        current, out[bin_] = _point(current, conf_id, quad, program, settings, cancel,
                                    asked, force_constant)  # fmt: skip
        _held(out[bin_], tolerance, quad[1:3])
        if progress is not None:
            progress(done + len(out), total)
    return out


def _point(
    mol: Chem.Mol,
    conf_id: int,
    quad: tuple[int, int, int, int],
    program: Program,
    settings: run.Options,
    cancel: CancelToken | None,
    asked: float,
    force_constant: float,
) -> tuple[Chem.Mol, Point]:
    """*mol* turned to *asked* and relaxed with the dihedral held there: the geometry the
    optimizer left, and what the point came out as."""
    held = run.Constraints(dihedrals=(run.Dihedral(quad, asked),), force_constant=force_constant)
    result, moved = run.optimize(
        turned(mol, conf_id, quad, asked), program, settings, cancel, conf_id, held
    )
    got = float(dihedrals(_xyz(moved, conf_id), [quad])[0])
    return moved, Point(asked, got, result.energy, result.seconds)


def _turnable(mol: Chem.Mol, quad: tuple[int, int, int, int]) -> None:
    """Refuse a bond :func:`.rotate.turned` cannot turn.

    The b–c bond of a ring is one: turning it moves nothing, so every point of the scan would
    start from the same geometry and the constraint would be asking xtb to pull the ring apart
    rather than to turn a bond. The profile that came of it would be the cost of tearing the
    ring open, reported as a torsion. :func:`.bonds.torsions` never offers a ring bond, so this
    only catches a quadruple handed in directly.
    """
    _, b, c, _ = quad
    if b in side(mol, b, c):
        raise QmError(
            f"The bond between atoms {b} and {c} is in a ring, so there is no way to turn it "
            "and no torsion profile to measure."
        )


def _held(point: Point, tolerance: float, bond: tuple[int, int]) -> None:
    """Refuse a point that ended too far from the angle it was asked for.

    The whole profile goes, not just the point: a curve with one angle missing from it would be
    interpolated across the gap, and a chemist reading the barrier would never know.
    """
    if point.drift > tolerance:
        raise QmError(
            f"xtb would not hold the bond between atoms {bond[0]} and {bond[1]} at "
            f"{point.asked:.0f}°: it settled at {point.held:.0f}°, {point.drift:.0f}° away, so "
            "the energy there is not the energy of the angle it would be reported at."
        )


def _xyz(mol: Chem.Mol, conf_id: int) -> np.ndarray:
    return np.asarray(mol.GetConformer(conf_id).GetPositions(), np.float64)
