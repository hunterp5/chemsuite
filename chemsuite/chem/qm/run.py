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

"""One xtb calculation: a single-point energy, or a geometry optimization.

**Every run gets a temporary folder of its own**, as
:func:`chemsuite.apps.viewer.dock.vina._vina` gives every docking one. This is not tidiness: xtb
writes ``xtbopt.xyz``, ``xtbrestart``, ``charges``, ``wbo``, ``xtbtopo.mol`` and ``.xtboptok``
into the working directory whether they were asked for or not, and two calculations sharing a
folder read each other's ``xtbrestart`` and answer differently for it. A folder each is what makes
the same input give the same number twice (``docs/QM_PLAN.md``, gate 4), which is also why
``--norestart`` is passed and why the threads are pinned in :meth:`.Program.environment`.

The process starts through :func:`chemsuite.core.jobs.children.start`, so it belongs to the
process group or Job Object that chemsuite ends when it quits, and a :class:`CancelToken` stops
it between polls as docking's runner does.

Energies come back in **Hartree**, exactly as xtb prints them, and are converted once at the edge
where a chemist sees them (:mod:`.strain`). Nothing here rounds.

An optimization may be given :class:`Constraints` — atoms xtb is to hold still or pull back, and
dihedrals it is to hold at an angle — as the detailed-input file it reads with ``--input``. That
is how a pose's hydrogens are let settle without its heavy atoms moving (:mod:`.strain`), and how
a relaxed scan holds one torsion while the rest of the molecule takes up the turn
(:mod:`chemsuite.chem.torsions.gfn2`).
"""

from __future__ import annotations

import logging
import re
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem

from chemsuite.core.jobs import CancelToken

from . import intact, molecule
from .errors import QmError
from .program import Program

log = logging.getLogger(__name__)

#: kcal/mol in one Hartree (CODATA 2018)
HARTREE_KCAL = 627.5094740631

#: the methods offered, as ``--gfn`` and ``--gfnff`` spell them. GFN2 is the default everywhere:
#: it is the one measured in ``docs/qm/x0-review.md``.
GFN2, GFN1, GFN0, GFNFF = "gfn2", "gfn1", "gfn0", "gfnff"
METHODS = (GFN2, GFN1, GFN0, GFNFF)
_FLAGS = {GFN2: ["--gfn", "2"], GFN1: ["--gfn", "1"], GFN0: ["--gfn", "0"], GFNFF: ["--gfnff"]}

#: how hard the optimizer is asked to converge, as ``--opt`` spells the levels
CRUDE, SLOPPY, LOOSE, NORMAL, TIGHT, VERY_TIGHT = (
    "crude", "sloppy", "loose", "normal", "tight", "vtight",
)  # fmt: skip
LEVELS = (CRUDE, SLOPPY, LOOSE, NORMAL, TIGHT, VERY_TIGHT)

#: the implicit-solvent model. ALPB is GFN2's own and the one xtb recommends; "" is gas phase.
GAS = ""
#: the one ALPB solvent chemsuite asks for, as xtb spells it. A **saved name**: it is written
#: into documents beside the numbers it produced.
WATER = "water"
#: seconds one calculation may take before it is given up on. A drug-sized optimization measured
#: in single-digit seconds, so this is generous on purpose, as gnina's is.
TIMEOUT_S = 1800
#: xtb's own name for the geometry its optimizer wrote
OPTIMIZED = "xtbopt.xyz"
#: what the detailed-input file is called in a run's own folder (:class:`Constraints`)
INPUT = "constraints.inp"

_ENERGY = re.compile(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s*Eh", re.IGNORECASE)
_VERSION = re.compile(r"xtb\s+version\s+(\S+)", re.IGNORECASE)
#: what xtb prints when it gave up rather than failed outright; it does not always exit non-zero,
#: and when it does exit non-zero these phrases still say more than the exit did (see ``_check``)
_GAVE_UP = (
    "convergence criteria cannot be satisfied",
    "failed to converge geometry optimization",
    "geometry optimization failed",
    "geometry optimization did not converge",
    "scf not converged",
    "could not relax/optimize structure",
)
#: the lines of xtb's own fatal-error block, outermost first: ``-8- Geometry optimization failed``
#: down to the library call that actually failed. The outermost line is the one a chemist can act
#: on, and it is on **stdout**, which is why stdout is read before stderr.
_FATAL = re.compile(r"^-\d+-\s+(.+)$")
#: what a crashing xtb puts on stderr. Every line of it carries the word "error" and none of it
#: says anything: a chemist handed "Error termination. Backtrace:" has learned nothing, and the
#: reason is in the block on stdout. Measured against xtb 6.8.0 (``docs/qm/x0-review.md``).
#: what xtb prints, as a *warning* and nothing more, when it cannot read the constraint file it
#: was given: ``-1- userdata_fix: something is wrong in the fixing list`` for an atom list, and
#: ``userdata_constr: not enough arguments to constrain a dihedral`` or ``... Atomic index is out
#: of bounds for dihedral constraint`` for a dihedral, each with ``userdata_rdblock: handler
#: could not process input`` beside it (measured on 6.7.1). It then optimizes with nothing held
#: at all, so every one of them is read as a refusal (see ``_check``).
_USERDATA = re.compile(r"^-\d+-\s+(userdata_\w+:.+)$", re.IGNORECASE | re.MULTILINE)
_BACKTRACE = re.compile(
    r"^(#\d+\s+0x|error termination|error stop|abnormal termination|note: the following)",
    re.IGNORECASE,
)


@dataclass(frozen=True)
class Options:
    """What to ask of xtb."""

    method: str = GFN2
    #: an ALPB solvent name as xtb spells it (``water``), or :data:`GAS` for no solvent
    solvent: str = GAS
    #: how hard an optimization is asked to converge; ignored by a single point
    level: str = NORMAL
    #: the electronic temperature (K); xtb's own default, named so a run records it
    electronic_temperature: float = 300.0

    def arguments(self) -> list[str]:
        """The flags these options add, common to every kind of run."""
        if self.method not in METHODS:
            raise QmError(f"Unknown method {self.method!r}.")
        if self.level not in LEVELS:
            raise QmError(f"Unknown convergence level {self.level!r}.")
        found = list(_FLAGS[self.method])
        if self.solvent:
            found += ["--alpb", self.solvent]
        found += ["--etemp", f"{self.electronic_temperature:g}"]
        return found


@dataclass(frozen=True)
class Dihedral:
    """Four atoms and the angle, in degrees, the optimizer is to hold them at.

    The atoms are **zero-based**, as :class:`Constraints` numbers everything, and in the order
    the dihedral is read along: a-b-c-d around the b-c bond. The angle may be given on any
    convention RDKit uses, (-180, 180] or [0, 360): xtb reads either, and the same dihedral is
    the same constraint written as 240 or as -120.
    """

    atoms: tuple[int, int, int, int]
    angle: float

    def line(self) -> str:
        """The ``dihedral:`` line of the detailed-input file, one-based as xtb numbers atoms."""
        if len(self.atoms) != 4:
            raise QmError("A dihedral constraint names four atoms.")
        if any(int(atom) < 0 for atom in self.atoms):
            raise QmError("An atom index below zero cannot be constrained.")
        named = ",".join(str(int(atom) + 1) for atom in self.atoms)
        return f"  dihedral: {named},{self.angle:g}\n"


@dataclass(frozen=True)
class Constraints:
    """What the optimizer may not move freely, as xtb's ``--input`` file states it.

    *fixed* atoms are taken out of the optimization altogether; *restrained* atoms are pulled
    back towards where they started by a harmonic potential of *force_constant* (Eh/Bohr², xtb's
    own default is 0.5), so bond lengths and angles may settle while the shape stays put.
    *dihedrals* are held at an angle by the same kind of potential, in Eh/rad², so that the rest
    of the molecule takes up what turning one bond costs it. All atom indices are **zero-based**,
    as chemsuite numbers atoms everywhere a chemist sees them; the file xtb reads is one-based,
    and :meth:`text` and :meth:`Dihedral.line` are the only places that difference exists.

    **One force constant, for everything in the ``$constrain`` block.** xtb reads ``force
    constant=`` once per block and applies it to every constraint in it, and its units differ by
    what is being held (Eh/Bohr² for an atom, Eh/rad² for an angle). chemsuite does not pretend
    otherwise by writing a second block xtb may or may not parse: strain restrains atoms, a
    relaxed scan constrains a dihedral, and nothing asks for both at once.

    A single point moves nothing, so only :func:`optimize` takes one.
    """

    fixed: tuple[int, ...] = ()
    restrained: tuple[int, ...] = ()
    force_constant: float = 0.5
    dihedrals: tuple[Dihedral, ...] = ()

    def __bool__(self) -> bool:
        return bool(self.fixed or self.restrained or self.dihedrals)

    def text(self) -> str:
        """The detailed-input file, or "" when nothing is constrained."""
        blocks = []
        if self.fixed:
            blocks.append(f"$fix\n  atoms: {ranges(self.fixed)}\n")
        if self.restrained or self.dihedrals:
            held = f"  atoms: {ranges(self.restrained)}\n" if self.restrained else ""
            turned = "".join(dihedral.line() for dihedral in self.dihedrals)
            blocks.append(f"$constrain\n  force constant={self.force_constant:g}\n{held}{turned}")
        return ("".join(blocks) + "$end\n") if blocks else ""


def ranges(atoms: tuple[int, ...] | list[int]) -> str:
    """Zero-based atom indices as xtb lists them: one-based, sorted, runs joined (``1-5,8``).

    Runs rather than every index on its own because xtb's parser has a line-length limit that a
    drug-sized molecule's heavy atoms would run past one by one.
    """
    wanted = sorted({int(index) + 1 for index in atoms})
    if not wanted:
        return ""
    if wanted[0] < 1:
        raise QmError("An atom index below zero cannot be constrained.")
    parts, start, last = [], wanted[0], wanted[0]
    for index in wanted[1:] + [0]:
        if index == last + 1:
            last = index
            continue
        parts.append(str(start) if start == last else f"{start}-{last}")
        start = last = index
    return ",".join(parts)


@dataclass(frozen=True)
class Result:
    """What one calculation came back with.

    *energy* is in Hartree as xtb printed it. *geometry* is the XYZ text the optimizer wrote, and
    is "" for a single point, which moves nothing.
    """

    energy: float
    geometry: str = ""
    seconds: float = 0.0

    @property
    def kcal(self) -> float:
        """The energy in kcal/mol. An absolute GFN energy in kcal/mol is a huge number and
        means little on its own: what a chemist is shown is always a difference."""
        return self.energy * HARTREE_KCAL


def version(program: Program, cancel: CancelToken | None = None) -> str:
    """What the configured xtb says it is (``6.7.1``), or "" if it said nothing recognizable.

    Raises :class:`~.errors.QmError` when it would not start at all, so Settings ▸ External can
    show why — most often a downloaded copy whose parameter folder is not where ``XTBPATH``
    says.
    """
    with tempfile.TemporaryDirectory(prefix="chemsuite-xtb-") as folder:
        done = _run(program, ["--version"], cancel, Path(folder))
    found = _VERSION.search(done.stdout or "")
    if found:
        return found.group(1)
    if done.returncode != 0:
        raise QmError(_failed(done))
    return ""


#: builds chemsuite has measured and found unable to do what this layer exists for, by
#: ``(sys.platform, version)``. **Named, not refused** (decided 2026-12-24): chemsuite does not
#: turn down a third-party build on one platform's evidence, and the pinned download gives 6.7.1
#: to anyone who does not bring their own.
BROKEN = {
    ("darwin", "6.8.0"): (
        "this build fails every drug-sized geometry optimization on macOS, so strain will not "
        "work; 6.7.1 does them all"
    ),
}


def known_broken(found: str, platform: str = "") -> str:
    """What is wrong with the build *found* on *platform* (this machine's by default), or "".

    Measured, not guessed: the one entry comes from ``docs/qm/x0-review.md``, where xtb 6.8.0's
    conda-forge macOS build failed all 25 drug-sized optimizations tried and 6.7.1 finished every
    one. Single points succeed on both, so nothing but a real optimization catches it.
    """
    return BROKEN.get(((platform or sys.platform), found.strip()), "")


def single_point(
    mol: Chem.Mol,
    program: Program,
    options: Options | None = None,
    cancel: CancelToken | None = None,
    conformer: int = -1,
) -> Result:
    """*mol*'s energy exactly where it is, without moving an atom."""
    settings = options or Options()
    prepared = molecule.prepared(mol, conformer)
    arguments = [prepared.name, "--sp", *_shared(prepared, settings)]
    done, elapsed = _calculate(program, arguments, prepared, cancel)
    return Result(_energy(done), seconds=elapsed)


def optimize(
    mol: Chem.Mol,
    program: Program,
    options: Options | None = None,
    cancel: CancelToken | None = None,
    conformer: int = -1,
    constraints: Constraints | None = None,
) -> tuple[Result, Chem.Mol]:
    """Relax *mol* to its nearest local minimum: the energy there, and the molecule moved to it.

    The molecule comes back as a copy of the one that went in with new coordinates, so its bond
    orders, charges, properties and atom order are the caller's own
    (:func:`.molecule.from_xyz`). The optimizer starts from the given geometry and walks downhill,
    so what it finds is the **nearest** minimum, not the global one — which is exactly what
    :mod:`.strain` wants of it.

    A molecule whose bonds are not the ones that went in is refused (:mod:`.intact`): xtb follows
    the energy downhill through a reaction as readily as through a rotation, and says nothing.

    With *constraints* some atoms are held: a relaxation that is not meant to find a minimum at
    all but to let part of the molecule settle (:mod:`.strain`'s preparation, and X4's scans).
    """
    settings = options or Options()
    prepared = molecule.prepared(mol, conformer)
    arguments = [prepared.name, "--opt", settings.level, *_shared(prepared, settings)]
    files = {}
    if constraints and (text := constraints.text()):
        files[INPUT] = text
        arguments += ["--input", INPUT]
    done, elapsed = _calculate(program, arguments, prepared, cancel, OPTIMIZED, files)
    geometry = done.geometry
    if not geometry.strip():
        raise QmError("xtb finished the optimization and wrote no geometry.")
    moved = molecule.from_xyz(geometry, mol, conformer)
    if change := intact.changed(moved, conformer):
        where = "" if settings.solvent else " in the gas phase, where opposite charges often react"
        raise QmError(
            f"xtb changed this molecule while relaxing it{where} ({change}), so the energy it "
            "found is another molecule's."
        )
    return Result(_energy(done), geometry, elapsed), moved


def _shared(prepared: molecule.Input, settings: Options) -> list[str]:
    """The flags every run passes: the molecule's charge and spin, then the options.

    ``--norestart`` is not optional: without it xtb reads a wavefunction left in the folder by an
    earlier run, and the folder is only empty because :func:`_calculate` makes a new one.
    """
    return [
        "--chrg", str(prepared.charge),
        "--uhf", str(prepared.unpaired),
        *settings.arguments(),
        "--norestart",
    ]  # fmt: skip


@dataclass(frozen=True)
class _Done:
    """A finished process, with whatever file the run was waiting for already read."""

    returncode: int
    stdout: str
    stderr: str
    geometry: str = ""


def _calculate(
    program: Program,
    arguments: list[str],
    prepared: molecule.Input,
    cancel: CancelToken | None,
    wants: str = "",
    files: dict[str, str] | None = None,
) -> tuple[_Done, float]:
    """Run xtb on *prepared* in a folder of its own, and read *wants* from it before it goes.

    *files* are written into that folder beside the geometry, by name: the detailed input a
    constrained optimization is given, and nothing else so far.
    """
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="chemsuite-xtb-") as folder:
        work = Path(folder)
        (work / prepared.name).write_text(prepared.xyz, encoding="utf-8")
        for name, text in (files or {}).items():
            (work / name).write_text(text, encoding="utf-8")
        finished = _run(program, arguments, cancel, work)
        written = work / wants if wants else None
        geometry = ""
        if written is not None and written.is_file():
            geometry = written.read_text(encoding="utf-8", errors="replace")
    done = _Done(finished.returncode, finished.stdout or "", finished.stderr or "", geometry)
    _check(done, prepared, constrained=INPUT in (files or {}))
    return done, time.monotonic() - started


def _check(done: _Done, prepared: molecule.Input, constrained: bool = False) -> None:
    """Refuse a run that failed, or that gave up and kept going.

    **What it printed is read before the code it returned.** xtb does not reliably exit non-zero
    when its SCF or its optimizer gives up — and when it *does*, it exits through a Fortran
    ``ERROR STOP`` whose stderr is a backtrace, so the exit code is the least informative thing
    about the failure. A molecule xtb could not converge is told so by name either way
    (``docs/QM_PLAN.md``, gate 3), and only a failure that is about something else falls through
    to the exit code.

    A constrained run is held to one thing more: **xtb only warns when it cannot read a
    constraint list, and then optimizes as if nothing had been asked of it** — exit code 0, a
    geometry written, and a number that is not the number requested. Measured on xtb 6.7.1, which
    answers a nonsense ``atoms:`` line with ``-1- userdata_fix: something is wrong in the fixing
    list``, and a ``dihedral:`` line of the wrong length or naming an atom the molecule has not
    got with ``-1- userdata_constr: ...``, and goes on in every case. chemsuite refuses those runs
    rather than report what came of them.
    """
    printed = f"{done.stdout}\n{done.stderr}".lower()
    if constrained and (bad := _USERDATA.findall(done.stdout or "")):
        said = "; ".join(dict.fromkeys(line.strip() for line in bad))
        raise QmError(f"xtb would not hold what chemsuite asked it to hold ({said}).")
    for phrase in _GAVE_UP:
        if phrase in printed:
            raise QmError(
                f"xtb did not converge on this molecule ({prepared.atoms} atoms), "
                "so chemsuite has no energy to report for it."
            )
    if done.returncode != 0:
        raise QmError(_failed(done))


def _energy(done: _Done) -> float:
    """The last total energy xtb printed, in Hartree.

    The last, not the first: an optimization prints one per cycle and then a final single point,
    and the final one is the energy of the geometry it wrote.
    """
    found = _ENERGY.findall(done.stdout or "")
    if not found:
        raise QmError(_message(done) or "xtb printed no total energy.")
    try:
        return float(found[-1])
    except ValueError as err:  # pragma: no cover - the pattern only matches numbers
        raise QmError("xtb printed a total energy chemsuite cannot read.") from err


def _message(done: _Done | subprocess.CompletedProcess[str]) -> str:
    """The most useful line xtb printed, or "" when it printed nothing worth repeating.

    Empty rather than a stand-in sentence, so that each caller can say what *it* was waiting for:
    a run that failed reports the exit code, while a run that exited happily and printed no
    energy has no code worth reporting and says that instead.

    xtb's own fatal-error block comes first, then any other line that mentions an error, and the
    backtrace it prints on stderr is passed over in both passes — it names addresses, not causes.
    """
    streams = [(done.stdout or ""), (done.stderr or "")]
    for text in streams:
        fatal = [_FATAL.match(line.strip()) for line in text.splitlines()]
        named = [found.group(1).strip() for found in fatal if found]
        if named:
            return named[0]
    for text in streams:
        lines = [line.strip() for line in text.splitlines() if line.strip()]
        bad = [
            line
            for line in lines
            if ("error" in line.lower() or "abnormal" in line.lower())
            and not _BACKTRACE.match(line)
        ]
        if bad:
            return bad[-1].strip("[] ")
    return ""


def _failed(done: _Done | subprocess.CompletedProcess[str]) -> str:
    """Why a run that returned a non-zero code failed."""
    return _message(done) or f"xtb stopped with code {done.returncode}."


def _run(
    program: Program, arguments: list[str], cancel: CancelToken | None, cwd: Path
) -> subprocess.CompletedProcess[str]:
    """Start xtb in *cwd* and wait for it, watching for cancel and the timeout."""
    from chemsuite.core.jobs import Canceled, children

    command = program.command(arguments)
    try:
        process = children.start(
            command,
            cwd=str(cwd),
            env=program.environment(),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as err:
        raise QmError(f"Could not start xtb: {err}") from err
    start = time.monotonic()
    try:
        while True:
            try:
                stdout, stderr = process.communicate(timeout=0.2)
                break
            except subprocess.TimeoutExpired:
                if cancel is not None and cancel.canceled:
                    raise Canceled from None
                if time.monotonic() - start > TIMEOUT_S:
                    raise QmError(
                        f"xtb took longer than {TIMEOUT_S // 60} minutes on one molecule."
                    ) from None
    finally:
        children.stop(process)  # on cancel or timeout; done, it only forgets the program
    return subprocess.CompletedProcess(command, process.returncode, stdout, stderr)
