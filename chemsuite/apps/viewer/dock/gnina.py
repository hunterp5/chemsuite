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
"""Gnina: AutoDock Vina's search with a convolutional network scoring the poses.

**Nothing of gnina ships.** Its releases are one Linux-only CUDA file of about 2 GB, so it is
an optional external program the chemist installs and points chemsuite at, as OpenMM and
REINVENT are: :class:`Program` is where it lives and how to launch it, and
:mod:`chemsuite.core.external_tools` is where that comes from. There is no Windows build and
none for Apple silicon, so on Windows the Linux binary runs through WSL and on macOS the engine
is simply not offered.

A path to the binary is often not enough to start it: a build linked against a conda env's CUDA
dies on a missing ``libcudnn.so.9`` until that env's ``lib`` is on ``LD_LIBRARY_PATH``
(``docs/dock/g0-review.md``), which is what :attr:`Program.libraries` is for.

The receptor is Meeko's PDBQT, the same file :mod:`.vina` is handed, which is what lets the two
engines be compared; the ligand goes in as SDF and the poses come back as SDF, so gnina's own
bond orders are kept and nothing is read back through Meeko. Each pose carries gnina's three
numbers: ``CNNscore`` and ``CNNaffinity`` (higher is better) and ``minimizedAffinity``, a Vina
score (lower is better), which is the :attr:`~.vina.Pose.affinity` every engine reports.

Gnina also docks a ligand that **bonds to the receptor**, which Vina 1.2.x cannot do at all
(:class:`Covalent`): the chemist names the receptor atom and a SMARTS for the ligand atom that
bonds to it, and gnina searches the merged residue-and-ligand's torsions. The network is out of
its domain there — gnina itself recommends ``--cnn_scoring none`` for a covalent run.
"""

from __future__ import annotations

import logging
import re
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem

from chemsuite.core.jobs import CancelToken
from chemsuite.core.wsl import windows_to_wsl

from .box import Box
from .pdbqt import Receptor
from .vina import Pose, Written

log = logging.getLogger(__name__)

#: how much of the search the network sees. Only the first two are offered: ``refinement`` and
#: ``all`` put the network inside the search and are unmeasured (``docs/dock/g0-review.md``).
RESCORE, NO_CNN = "rescore", "none"
CNN_SCORING = (RESCORE, NO_CNN)
#: what the poses are sorted by, as ``--pose_sort_order`` spells them
BY_CNN_SCORE, BY_CNN_AFFINITY, BY_ENERGY = "CNNscore", "CNNaffinity", "Energy"
SORT_ORDERS = (BY_CNN_SCORE, BY_CNN_AFFINITY, BY_ENERGY)
#: the SD tags gnina writes on every pose
CNN_SCORE_TAG, CNN_AFFINITY_TAG, AFFINITY_TAG = "CNNscore", "CNNaffinity", "minimizedAffinity"
#: seconds a single ligand may take before it is given up on. One ligand measured at 70 s on a
#: GPU and 92 s without one, so this is generous on purpose.
TIMEOUT_S = 1800
_VERSION = re.compile(r"gnina\s+v?(\S+)")
#: ``--covalent_rec_atom`` takes ``chain:resnum[icode]:atom_name`` (a residue name may sit
#: before the atom name), or three coordinates. Gnina's own parser takes a **one-character
#: chain** and nothing wider, so a label it would refuse is refused here instead.
_REC_ATOM = re.compile(r"^(?P<chain>[^:]+):-?\d+\w?:[^:]+(?::[^:]+)?$")
#: what a covalent bond may be worth (``--covalent_bond_order``)
BOND_ORDERS = (1, 2, 3)


class GninaError(Exception):
    """Gnina could not be run, or would not dock this ligand."""


@dataclass(frozen=True)
class Program:
    """Where gnina is, and how this machine has to launch it.

    *path* is the binary; on Windows it is a path inside WSL (``/usr/local/bin/gnina``) and
    *through_wsl* is set, so the command goes through *launcher* (the wsl.exe set in
    Settings ▸ External) and chemsuite's own files cross the boundary as ``/mnt/c/…``.
    *libraries* is a folder prepended to ``LD_LIBRARY_PATH``, without which a conda-linked
    build does not start.
    """

    path: str
    libraries: str = ""
    through_wsl: bool = False
    launcher: str = "wsl.exe"

    def command(self, arguments: list[str], cwd: Path) -> list[str]:
        """The argument list to start, running in *cwd*."""
        if not self.through_wsl:
            return [self.path, *arguments]
        exported = ""
        if self.libraries:
            exported = f"export LD_LIBRARY_PATH={self.libraries}:$LD_LIBRARY_PATH; "
        quoted = " ".join(_quote(argument) for argument in arguments)
        shell = f"{exported}cd {_quote(windows_to_wsl(cwd))} && {_quote(self.path)} {quoted}"
        return [self.launcher or "wsl.exe", "-e", "bash", "-lc", shell]

    def environment(self) -> dict[str, str] | None:
        """``LD_LIBRARY_PATH`` for a native run; None when there is nothing to add."""
        import os

        if self.through_wsl or not self.libraries:
            return None
        current = os.environ.get("LD_LIBRARY_PATH", "")
        named = f"{self.libraries}:{current}" if current else self.libraries
        return {**os.environ, "LD_LIBRARY_PATH": named}

    def file(self, path: Path) -> str:
        """One of chemsuite's own files as gnina must open it."""
        return windows_to_wsl(path) if self.through_wsl else str(path)


def _quote(value: str) -> str:
    """*value* for the ``bash -lc`` line WSL runs: single quotes, nothing expanded."""
    return "'" + str(value).replace("'", "'\\''") + "'"


@dataclass(frozen=True)
class Covalent:
    """Docking a ligand that bonds to the receptor (gnina's ``--covalent_*``).

    Gnina cuts the named atom's **whole residue** out of the rigid receptor, takes a hydrogen
    off each attachment atom, moves the ligand so its matched atom sits at bonding distance,
    and then docks residue and ligand **merged, as one flexible residue**: torsions are
    searched, the ligand is not moved as a body. The pose written back is the ligand alone.
    The ligand must already be in its **bound form** — gnina applies no reaction chemistry,
    so a warhead's leaving group is the chemist's to remove (``docs/dock/g0-review.md``).

    *rec_atom* is ``chain:resnum:atom_name`` (``A:797:SG``), a residue name may sit before the
    atom name, or three coordinates. *pattern* is a SMARTS whose **first atom** is the one that
    bonds. *position* seeds that atom's place, and *fix_position* pins it there rather than
    only starting from it. *optimize_ligand* runs UFF over the merged construct and so
    **changes the ligand's bond lengths and angles**, which is why it is off.
    """

    rec_atom: str
    pattern: str
    position: tuple[float, float, float] | None = None
    fix_position: bool = False
    bond_order: int = 1
    optimize_ligand: bool = False

    def arguments(self) -> list[str]:
        """These settings as gnina's own flags."""
        found = [
            f"--covalent_rec_atom={self.rec_atom}",
            f"--covalent_lig_atom_pattern={self.pattern}",
            f"--covalent_bond_order={self.bond_order}",
        ]
        if self.position is not None:
            x, y, z = self.position
            found.append(f"--covalent_lig_atom_position={x},{y},{z}")
            if self.fix_position:
                found.append("--covalent_fix_lig_atom_position")
        if self.optimize_ligand:
            found.append("--covalent_optimize_lig")
        return found


@dataclass(frozen=True)
class Options:
    """What to ask of gnina. The search settings are Vina's, which gnina inherits."""

    cnn_scoring: str = RESCORE
    pose_sort_order: str = BY_CNN_SCORE
    exhaustiveness: int = 8
    poses: int = 9
    #: gnina has **no** ``--energy_range``, which is how Vina thins its poses; it filters by
    #: how far apart they are instead (``--min_rmsd_filter``, Å, its own default)
    min_rmsd: float = 1.0
    seed: int = 42
    #: a GPU run costs what Vina costs; without one it is about a third more
    #: (``docs/dock/g0-review.md`` gate 3)
    gpu: bool = True
    device: int = 0
    #: the ligand bonds to the receptor (:class:`Covalent`); None for an ordinary run. **The
    #: network is out of its domain here**: gnina warns that CNN scoring is not calibrated for
    #: covalent docking, so :data:`NO_CNN` is what such a run should ask for.
    covalent: Covalent | None = None


def version(program: Program, cancel: CancelToken | None = None) -> str:
    """What the configured gnina says it is (``1.3.3 master:6fe1ce2``), or "" if it started and
    said nothing recognizable.

    Raises :class:`GninaError` when it would not start at all, so that Settings ▸ External can
    show why: a build linked against a conda environment's CUDA dies here on a missing
    ``libcudnn.so.9`` until its libraries folder is set (``docs/dock/g0-review.md``).
    """
    with tempfile.TemporaryDirectory(prefix="chemsuite-gnina-") as folder:
        done = _run(program, ["--version"], cancel, Path(folder))
    found = _VERSION.search(done.stdout or "")
    if found:
        return found.group(1)
    if done.returncode != 0:
        raise GninaError(_message(done))
    return ""


def dock_one(
    receptor: Receptor,
    mol: Chem.Mol,
    box: Box,
    options: Options | None = None,
    cancel: CancelToken | None = None,
    program: Program | None = None,
    files: Written | None = None,
) -> list[Pose]:
    """Dock *mol* into *receptor* inside *box*: its poses, best first as gnina sorted them.

    *files* is the receptor a run has already written (:func:`~.vina.written`), so a library
    does not write the whole protein again for every ligand.
    """
    settings = _checked(options)
    if program is None:
        raise GninaError("No gnina program is configured.")
    _warhead(mol, settings.covalent)
    arguments = [
        *(settings.covalent.arguments() if settings.covalent is not None else []),
        *box.arguments(),
        f"--cnn_scoring={settings.cnn_scoring}",
        f"--pose_sort_order={settings.pose_sort_order}",
        f"--exhaustiveness={settings.exhaustiveness}",
        f"--num_modes={settings.poses}",
        f"--min_rmsd_filter={settings.min_rmsd}",
        f"--seed={settings.seed}",
    ]
    return _gnina(program, receptor, mol, arguments, settings, cancel, files)


def score_only(
    receptor: Receptor,
    mol: Chem.Mol,
    box: Box | None = None,
    options: Options | None = None,
    cancel: CancelToken | None = None,
    program: Program | None = None,
    files: Written | None = None,
) -> Pose:
    """What gnina makes of *mol* exactly where it is: one pose, with all three numbers.

    Scoring is cheap — about 1.5 s a pose against a minute to dock one — so rescoring a set of
    poses the chemist already has is the affordable way to use the network. *box* is accepted
    for the engines to look alike and is not needed: ``--score_only`` scores where the pose is.
    """
    settings = _checked(options)
    if program is None:
        raise GninaError("No gnina program is configured.")
    _warhead(mol, settings.covalent)
    # under ``--score_only`` gnina bonds the ligand where it already stands and tries one
    # orientation, so a covalent pose is scored where the chemist put it
    arguments = [
        *(settings.covalent.arguments() if settings.covalent is not None else []),
        "--score_only",
        f"--cnn_scoring={settings.cnn_scoring}",
    ]
    poses = _gnina(program, receptor, mol, arguments, settings, cancel, files)
    if not poses:
        raise GninaError("Gnina reported no score for this pose.")
    return poses[0]


def _checked(options: Options | None) -> Options:
    settings = options or Options()
    if settings.cnn_scoring not in CNN_SCORING:
        raise GninaError(f"Unknown CNN scoring {settings.cnn_scoring!r}.")
    if settings.pose_sort_order not in SORT_ORDERS:
        raise GninaError(f"Unknown pose order {settings.pose_sort_order!r}.")
    if settings.covalent is not None:
        _checked_covalent(settings.covalent)
    return settings


def _checked_covalent(covalent: Covalent) -> None:
    """Refuse a covalent run gnina would refuse — by name, and before a process is started."""
    if not covalent.rec_atom.strip():
        raise GninaError("Covalent docking needs the receptor atom the ligand bonds to.")
    if not covalent.pattern.strip():
        raise GninaError("Covalent docking needs a SMARTS for the ligand atom that bonds.")
    if covalent.bond_order not in BOND_ORDERS:
        raise GninaError(f"A covalent bond cannot be of order {covalent.bond_order}.")
    if Chem.MolFromSmarts(covalent.pattern) is None:
        raise GninaError(f"{covalent.pattern!r} is not a SMARTS pattern.")
    found = _REC_ATOM.match(covalent.rec_atom.strip())
    if found is None:
        if _coordinates(covalent.rec_atom) is None:
            raise GninaError(
                f"{covalent.rec_atom!r} is not a receptor atom: name it chain:resnum:atom "
                "(A:797:SG) or as three coordinates."
            )
        return
    if len(found.group("chain")) != 1:  # gnina's own limit, and it fails late and loudly
        raise GninaError("Gnina takes a one-letter chain for the atom a ligand bonds to.")


def _coordinates(text: str) -> tuple[float, float, float] | None:
    """*text* as the ``x,y,z`` gnina also takes, or None when it is not three numbers."""
    parts = text.split(",")
    if len(parts) != 3:
        return None
    try:
        x, y, z = (float(part) for part in parts)
    except ValueError:
        return None
    return x, y, z


def _warhead(mol: Chem.Mol, covalent: Covalent | None) -> None:
    """Refuse a ligand with no atom for the warhead pattern to match.

    Gnina skips such a ligand, writes nothing and **exits happily**, which would reach the
    chemist as "Gnina wrote no poses" with no hint of why.
    """
    if covalent is None:
        return
    pattern = Chem.MolFromSmarts(covalent.pattern)
    if pattern is not None and not mol.GetSubstructMatches(pattern):
        raise GninaError("This ligand has no atom matching the warhead pattern.")


# -- running the program ------------------------------------------------------------------------
def _gnina(
    program: Program,
    receptor: Receptor,
    mol: Chem.Mol,
    arguments: list[str],
    options: Options,
    cancel: CancelToken | None,
    files: Written | None,
) -> list[Pose]:
    """Run gnina in a folder of its own and read the poses it wrote.

    A covalent run cannot carry flexible side chains: gnina refuses ``--flex`` outright
    ("Cannot mix -flex option with covalent docking"), because the residue the ligand bonds to
    is itself what it makes flexible. That is refused here by name rather than by quietly
    dropping the side chains the chemist asked for.
    """
    if options.covalent is not None and _has_flexible(receptor, files):
        raise GninaError(
            "Gnina cannot dock covalently with flexible side chains: leave them rigid."
        )
    with tempfile.TemporaryDirectory(prefix="chemsuite-gnina-") as folder:
        work = Path(folder)
        ligand = work / "ligand.sdf"
        _write_ligand(mol, ligand)
        if files is None:  # a single call: the receptor goes in this ligand's own folder
            rigid = work / "receptor.pdbqt"
            rigid.write_text(receptor.pdbqt, encoding="utf-8")
            flexible = None
            if receptor.flexible.strip():
                flexible = work / "flex.pdbqt"
                flexible.write_text(receptor.flexible, encoding="utf-8")
            files = Written(rigid, flexible)
        out = work / "out.sdf"
        command = [
            f"--receptor={program.file(files.receptor)}",
            *([f"--flex={program.file(files.flexible)}"] if files.flexible is not None else []),
            f"--ligand={program.file(ligand)}",
            *arguments,
            f"--out={program.file(out)}",
            "--cpu=1",
            *([f"--device={options.device}"] if options.gpu else ["--no_gpu"]),
        ]
        done = _run(program, command, cancel, work)
        if done.returncode != 0:
            raise GninaError(_message(done))
        if not out.exists():  # it exited happily and wrote nothing: say that, not its code
            raise GninaError("Gnina wrote no poses.")
        return _poses(out)


def _has_flexible(receptor: Receptor, files: Written | None) -> bool:
    """Whether this run would send ``--flex``: the receptor a run already wrote, or the
    flexible part of the receptor it is about to write for one ligand."""
    if files is not None:
        return files.flexible is not None
    return bool(receptor.flexible.strip())


def _write_ligand(mol: Chem.Mol, path: Path) -> None:
    if not mol.GetNumConformers():
        raise GninaError("This ligand has no 3D conformer to dock.")
    with Chem.SDWriter(str(path)) as writer:
        writer.write(mol)


def _run(
    program: Program, arguments: list[str], cancel: CancelToken | None, cwd: Path
) -> subprocess.CompletedProcess[str]:
    from chemsuite.core.jobs import Canceled, children

    command = program.command(arguments, cwd)
    try:
        process = children.start(
            command,
            cwd=None if program.through_wsl else str(cwd),
            env=program.environment(),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as err:
        raise GninaError(f"Could not start gnina: {err}") from err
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
                    raise GninaError(
                        f"Gnina took longer than {TIMEOUT_S // 60} minutes on one ligand."
                    ) from None
    finally:
        children.stop(process)  # on cancel or timeout; done, it only forgets the program
    return subprocess.CompletedProcess(command, process.returncode, stdout, stderr)


def _message(done: subprocess.CompletedProcess[str]) -> str:
    for text in (done.stderr, done.stdout):
        lines = [line.strip() for line in (text or "").splitlines() if line.strip()]
        bad = [line for line in lines if "error" in line.lower() or "usage" in line.lower()]
        if bad:
            return bad[-1]
    return f"Gnina stopped with code {done.returncode}."


def _poses(path: Path) -> list[Pose]:
    """The poses gnina wrote, in the order it sorted them, with its three numbers.

    Gnina tags its SDF as 2D even though the coordinates are 3D, which RDKit warns about once a
    pose; the molblock is read with the warning turned off and the molecule marked 3D here.
    """
    found: list[Pose] = []
    supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
    for rank, mol in enumerate(supplier, 1):
        if mol is None:
            continue
        if mol.GetNumConformers():
            mol.GetConformer().Set3D(True)
        found.append(
            Pose(
                mol,
                rank,
                _tag(mol, AFFINITY_TAG, 0.0),
                cnn_score=_tag(mol, CNN_SCORE_TAG, None),
                cnn_affinity=_tag(mol, CNN_AFFINITY_TAG, None),
            )
        )
    if not found:
        raise GninaError("Gnina's output has no poses in it.")
    return found


def _tag(mol: Chem.Mol, name: str, fallback: float | None) -> float | None:
    if not mol.HasProp(name):
        return fallback
    try:
        return float(mol.GetProp(name))
    except ValueError:
        return fallback
