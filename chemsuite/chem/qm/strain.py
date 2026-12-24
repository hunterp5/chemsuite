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

"""What a bound geometry costs the ligand: local strain energy.

    strain = E(the pose, as it stands) − E(the pose relaxed to its nearest local minimum)

Both energies are GFN2-xTB on the same molecule with the same settings, so everything that is
constant about the molecule cancels and what is left is the cost of its **geometry**. The answer
is in kcal/mol and is never negative: downhill is the only direction the optimizer walks.

**Local, deliberately.** The other thing people call ligand strain is measured against the global
minimum of a conformer search, and it answers a different question. A global number mixes two
things a chemist would want to separate — how bad this geometry is, and whether a better
conformer exists elsewhere — and it moves when the conformer generator changes, which makes it a
property of the search as much as of the pose. The local number needs no search, cannot be moved
by one, and answers the question actually being asked of a docked pose: *is this geometry
physically reasonable, or has it been bent into the site?* Global strain against
:mod:`chemsuite.chem.conformers`' ensemble is a second, separately labeled column in a later
phase, never folded into this one.

**No solvent and no entropy in the first number**, which is why it is a strain *energy* and is
labeled as one — the same care :doc:`MM/GBSA <GBSA_PLAN>` takes in calling its number ΔE rather
than ΔG. The pose and its relaxed form are so nearly the same molecule that a continuum solvent
mostly cancels between them; whether it cancels well enough to leave out is what gate 1 measures.
"""

from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem

from chemsuite.core.jobs import CancelToken

from . import run
from .errors import QmError
from .program import Program

#: kcal/mol of apparent negative strain put down to arithmetic rather than to anything physical.
#: Within this the number is reported as zero; beyond it the run is refused, because an
#: optimization that ended *above* where it started did not do what it says it did.
NOISE_KCAL = 0.1

#: What is done to the pose before its energy is taken. **Saved names**: they are written into
#: documents beside the number they produced, so they keep their spelling.
#:
#: - :data:`AS_IS` — nothing. A single point where the pose stands, which charges the pose for
#:   whatever placed its hydrogens and set its bond lengths as well as for its shape.
#: - :data:`HYDROGENS` — an optimization with every heavy atom **fixed**, so the hydrogens settle
#:   where GFN2 would put them and the shape a chemist is looking at does not move.
#: - :data:`RESTRAINED` — an optimization with the heavy atoms **restrained** by a force constant,
#:   so bond lengths and angles settle too while the shape is held approximately.
#:
#: **:data:`RESTRAINED` is what chemsuite does**, measured on real docked poses rather than
#: argued (``docs/qm/x1-review.md``). :data:`AS_IS` charges a pose 60 kcal/mol for hydrogens
#: meeko placed; :data:`HYDROGENS` is worse and xtb fails to converge on two poses in five with
#: every heavy atom fixed.
AS_IS, HYDROGENS, RESTRAINED = "", "hydrogens", "restrained"
PREPARATIONS = (AS_IS, HYDROGENS, RESTRAINED)
#: the harmonic force constant :data:`RESTRAINED` holds the heavy atoms with (Eh/Bohr²).
#: **0.1, not xtb's own 0.5**: the constant sets the scale of the number and barely touches how
#: it ranks poses (Spearman 0.91 between 0.1 and 0.02), so what chooses it is how far it lets
#: the pose move. At 0.1 the heavy atoms of every ligand measured stayed within 0.147 Å of where
#: the chemist put them; at 0.02 one moved 0.29 Å, which is far enough to be another pose.
FORCE_CONSTANT = 0.1


@dataclass(frozen=True)
class Strain:
    """One pose's local strain, with the two energies it came from.

    *kcal* is the number a chemist is shown. *pose* and *relaxed* are in Hartree, as xtb printed
    them, so a review can check the subtraction. *moved* is the heavy-atom RMSD between the pose
    and its relaxed form (Å): a large strain shed by a small movement is a clash, and a small
    strain shed by a large one is a floppy molecule, and the two are worth telling apart.
    """

    kcal: float
    pose: float
    relaxed: float
    moved: float
    #: how far the preparation itself moved the heavy atoms before the energy was taken (Å).
    #: Zero for :data:`AS_IS`, which moves nothing. The honest check on a restraint: a
    #: preparation that lets the pose drift has relaxed away the strain it was meant to measure.
    settled: float
    seconds: float
    method: str
    solvent: str
    #: what was done to the pose before its energy was taken (:data:`AS_IS` and the rest)
    prepared: str = AS_IS
    #: how hard :data:`RESTRAINED` held the heavy atoms (Eh/Bohr²); 0 for the others
    force_constant: float = 0.0

    @property
    def hartree(self) -> float:
        """The same difference, unconverted."""
        return self.pose - self.relaxed


def local(
    mol: Chem.Mol,
    program: Program,
    options: run.Options | None = None,
    cancel: CancelToken | None = None,
    conformer: int = -1,
    prepare: str = AS_IS,
    force_constant: float = FORCE_CONSTANT,
) -> tuple[Strain, Chem.Mol]:
    """*mol*'s local strain, and the molecule relaxed into its nearest minimum.

    Two xtb runs: the pose's own energy, then an optimization from there. Both are refused for
    the reasons :func:`.molecule.prepared` refuses anything — no conformer, implicit hydrogens,
    an element without parameters, unpaired electrons — before a process starts.

    *prepare* says what is done to the pose before its energy is taken (:data:`AS_IS`,
    :data:`HYDROGENS`, :data:`RESTRAINED`). The relaxed minimum is the same whichever is chosen,
    since it is found by walking downhill from the pose with nothing held; what changes is which
    geometry the strain is counted from. *force_constant* is how hard :data:`RESTRAINED` holds the
    heavy atoms (Eh/Bohr²), and is measured rather than guessed: too stiff and the method's own
    disagreement with the pose is counted as strain, too slack and the pose drifts far enough
    that real strain is relaxed away with it (``docs/qm/x1-review.md``).
    """
    if prepare not in PREPARATIONS:
        raise QmError(f"Unknown preparation {prepare!r}.")
    settings = options or run.Options()
    standing, from_here = _standing(
        mol, program, settings, cancel, conformer, prepare, force_constant
    )
    relaxed_energy, relaxed_mol = run.optimize(from_here, program, settings, cancel, conformer)
    difference = (standing.energy - relaxed_energy.energy) * run.HARTREE_KCAL
    if difference < -NOISE_KCAL:
        raise QmError(
            f"xtb's optimization ended {abs(difference):.2f} kcal/mol above the pose it started "
            "from, so chemsuite has no strain to report for it."
        )
    found = Strain(
        kcal=max(0.0, difference),
        pose=standing.energy,
        relaxed=relaxed_energy.energy,
        moved=moved(mol, relaxed_mol, conformer),
        settled=moved(mol, from_here, conformer) if prepare else 0.0,
        seconds=standing.seconds + relaxed_energy.seconds,
        method=settings.method,
        solvent=settings.solvent,
        prepared=prepare,
        force_constant=force_constant if prepare == RESTRAINED else 0.0,
    )
    return found, relaxed_mol


def _standing(
    mol: Chem.Mol,
    program: Program,
    settings: run.Options,
    cancel: CancelToken | None,
    conformer: int,
    prepare: str,
    force_constant: float = FORCE_CONSTANT,
) -> tuple[run.Result, Chem.Mol]:
    """The pose's own energy, and the geometry the relaxation then starts from.

    With :data:`AS_IS` that is a single point and the pose itself. Otherwise it is a constrained
    optimization: the energy of the pose once the part that was free to move has settled, and the
    geometry it settled into. A molecule of hydrogens alone has no heavy atom to hold, so there
    is nothing to prepare and it is measured as it stands.
    """
    heavy = tuple(atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1)
    if prepare == AS_IS or not heavy:
        return run.single_point(mol, program, settings, cancel, conformer), mol
    held = (
        run.Constraints(fixed=heavy)
        if prepare == HYDROGENS
        else run.Constraints(restrained=heavy, force_constant=force_constant)
    )
    return run.optimize(mol, program, settings, cancel, conformer, held)


def moved(before: Chem.Mol, after: Chem.Mol, conformer: int = -1) -> float:
    """Heavy-atom RMSD between the two geometries (Å), after putting one on top of the other.

    The atom order is the same in both — *after* is a copy of *before* with new coordinates
    (:func:`.molecule.from_xyz`) — so the atoms are matched one to one rather than searched for,
    and only the hydrogens are left out, as a chemist comparing two poses would leave them out.
    """
    from rdkit.Chem import rdMolAlign

    heavy = [a.GetIdx() for a in before.GetAtoms() if a.GetAtomicNum() > 1]
    if len(heavy) < 2:
        return 0.0
    probe = Chem.Mol(after)
    return rdMolAlign.AlignMol(
        probe,
        before,
        prbCid=conformer,
        refCid=conformer,
        atomMap=[(index, index) for index in heavy],
    )
