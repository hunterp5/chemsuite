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
"""Gnina, the optional external docking engine.

Gnina is never bundled, so none of these tests runs it: the program is a :class:`Program`
pointed at a path, and what would have been launched is caught instead. The one check that
needs the real thing is the bench script (``scripts/review/gnina_bench.py``), whose numbers are
in ``docs/dock/g0-review.md``.
"""

from __future__ import annotations

import dataclasses
import subprocess
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.dock import gnina


def _mol() -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    return mol


def _sdf(path: Path, scores: list[tuple[float, float, float]]) -> None:
    """An output SDF as gnina writes one: a pose a line, with its three tags."""
    with Chem.SDWriter(str(path)) as writer:
        for affinity, cnn_score, cnn_affinity in scores:
            mol = _mol()
            mol.SetProp(gnina.AFFINITY_TAG, str(affinity))
            mol.SetProp(gnina.CNN_SCORE_TAG, str(cnn_score))
            mol.SetProp(gnina.CNN_AFFINITY_TAG, str(cnn_affinity))
            writer.write(mol)


def test_nothing_of_gnina_ships_in_the_app() -> None:
    """The releases are one Linux-only file of about 2 GB: it is never bundled."""
    package = Path(gnina.__file__).resolve().parent
    assert not list(package.rglob("gnina"))
    assert not list(package.rglob("gnina.exe"))


# -- how a machine launches it ------------------------------------------------------------------
def test_a_native_program_is_run_directly() -> None:
    program = gnina.Program("/usr/local/bin/gnina")
    assert program.command(["--version"], Path("/tmp/work")) == [
        "/usr/local/bin/gnina",
        "--version",
    ]


def test_a_wsl_program_runs_through_bash_with_its_libraries_named() -> None:
    program = gnina.Program("/usr/local/bin/gnina", "/home/hp/envs/gnina/lib", through_wsl=True)
    command = program.command(["--score_only"], Path("C:/Users/me/work"))
    assert command[:4] == ["wsl.exe", "-e", "bash", "-lc"]
    shell = command[4]
    assert "export LD_LIBRARY_PATH=/home/hp/envs/gnina/lib:$LD_LIBRARY_PATH;" in shell
    assert "cd '/mnt/c/Users/me/work'" in shell  # chemsuite's own folder, as WSL opens it
    assert "'--score_only'" in shell


def test_a_wsl_program_without_libraries_exports_nothing() -> None:
    program = gnina.Program("/usr/local/bin/gnina", through_wsl=True)
    assert "LD_LIBRARY_PATH" not in program.command(["--version"], Path("C:/work"))[4]


def test_the_wsl_that_runs_it_can_be_the_configured_one() -> None:
    """Settings ▸ External ▸ WSL, as the OpenMM side honors it too."""
    program = gnina.Program("/usr/local/bin/gnina", through_wsl=True, launcher="D:/wsl.exe")
    assert program.command(["--version"], Path("C:/work"))[0] == "D:/wsl.exe"
    assert gnina.Program("/x", through_wsl=True).command([], Path("C:/w"))[0] == "wsl.exe"


def test_a_native_program_puts_its_libraries_in_the_environment() -> None:
    program = gnina.Program("/usr/local/bin/gnina", "/opt/cuda/lib")
    environment = program.environment()
    assert environment is not None
    assert environment["LD_LIBRARY_PATH"].startswith("/opt/cuda/lib")
    assert gnina.Program("/usr/local/bin/gnina").environment() is None


def test_a_wsl_program_turns_chemsuites_own_files_into_linux_paths() -> None:
    program = gnina.Program("/usr/local/bin/gnina", through_wsl=True)
    assert program.file(Path("C:/Users/me/out.sdf")) == "/mnt/c/Users/me/out.sdf"
    # a native run hands the path over as it stands, in this machine's own spelling
    native = Path("/tmp/out.sdf")
    assert gnina.Program("/usr/local/bin/gnina").file(native) == str(native)


def test_a_quote_in_a_path_cannot_break_out_of_the_shell_line() -> None:
    program = gnina.Program("/usr/local/bin/gnina", through_wsl=True)
    shell = program.command(["--ligand=/tmp/it's.sdf"], Path("C:/work"))[4]
    assert "'--ligand=/tmp/it'\\''s.sdf'" in shell


# -- the options --------------------------------------------------------------------------------
def test_an_unmeasured_cnn_mode_is_refused() -> None:
    """``refinement`` and ``all`` put the network inside the search and are not measured."""
    mol = _mol()
    with pytest.raises(gnina.GninaError, match="CNN scoring"):
        gnina.dock_one(None, mol, None, gnina.Options(cnn_scoring="all"))
    with pytest.raises(gnina.GninaError, match="pose order"):
        gnina.dock_one(None, mol, None, gnina.Options(pose_sort_order="Affinity"))


def test_docking_without_a_configured_program_says_so() -> None:
    with pytest.raises(gnina.GninaError, match="No gnina program is configured"):
        gnina.dock_one(None, _mol(), None)


# -- what it says it is -------------------------------------------------------------------------
def _says(monkeypatch, stdout: str, stderr: str = "", code: int = 0) -> None:
    monkeypatch.setattr(
        gnina,
        "_run",
        lambda program, arguments, cancel, cwd: subprocess.CompletedProcess(
            arguments, code, stdout, stderr
        ),
    )


def test_the_version_is_read_from_what_it_prints(monkeypatch) -> None:
    _says(monkeypatch, "gnina v1.3.3 master:6fe1ce2   Built Jun 30 2026.\n")
    assert gnina.version(gnina.Program("/usr/local/bin/gnina")) == "1.3.3"


def test_a_build_that_cannot_start_says_why_rather_than_nothing(monkeypatch) -> None:
    """The conda-linked build dies here until its libraries folder is set, and Settings ▸
    External has to show that, not an empty version (``docs/dock/g0-review.md``)."""
    _says(
        monkeypatch,
        "",
        "gnina: error while loading shared libraries: libcudnn.so.9: cannot open shared "
        "object file\n",
        code=127,
    )
    with pytest.raises(gnina.GninaError, match="libcudnn"):
        gnina.version(gnina.Program("/usr/local/bin/gnina"))


def test_a_program_that_starts_but_says_nothing_known_gives_no_version(monkeypatch) -> None:
    _says(monkeypatch, "something else entirely\n")
    assert gnina.version(gnina.Program("/usr/local/bin/gnina")) == ""


# -- what it is asked, and what comes back --------------------------------------------------------
def _watched(monkeypatch, out: list[tuple[float, float, float]] | None = None):
    """Catch the command instead of running it; optionally write *out* as gnina's poses."""
    seen: list[list[str]] = []

    def watch(program, arguments, cancel, cwd):
        seen.append(arguments)
        if out is not None:
            _sdf(cwd / "out.sdf", out)
        return subprocess.CompletedProcess(arguments, 0, "", "")

    monkeypatch.setattr(gnina, "_run", watch)
    return seen


def test_a_gpu_run_names_the_device_and_a_cpu_run_turns_the_gpu_off(monkeypatch, pocket) -> None:
    seen = _watched(monkeypatch, [(-9.1, 0.9, 7.2)])
    program = gnina.Program("/usr/local/bin/gnina")
    gnina.dock_one(pocket.receptor, pocket.mol, pocket.box, gnina.Options(), program=program)
    assert "--device=0" in seen[0]
    assert "--no_gpu" not in seen[0]
    gnina.dock_one(
        pocket.receptor, pocket.mol, pocket.box, gnina.Options(gpu=False), program=program
    )
    assert "--no_gpu" in seen[1]
    assert not any(argument.startswith("--device") for argument in seen[1])


def test_the_poses_come_back_with_gninas_three_numbers(monkeypatch, pocket) -> None:
    seen = _watched(monkeypatch, [(-11.17, 0.976, 9.30), (-9.4, 0.51, 6.1)])
    poses = gnina.dock_one(
        pocket.receptor,
        pocket.mol,
        pocket.box,
        program=gnina.Program("/usr/local/bin/gnina"),
    )
    assert [pose.rank for pose in poses] == [1, 2]
    assert poses[0].affinity == pytest.approx(-11.17)  # minimizedAffinity: lower is better
    assert poses[0].cnn_score == pytest.approx(0.976)  # higher is better
    assert poses[0].cnn_affinity == pytest.approx(9.30)
    assert poses[0].mol.GetConformer().Is3D()  # gnina tags its SDF 2D; the engine fixes that
    assert f"--cnn_scoring={gnina.RESCORE}" in seen[0]
    assert f"--pose_sort_order={gnina.BY_CNN_SCORE}" in seen[0]


def test_gnina_is_never_asked_for_vinas_energy_range(monkeypatch, pocket) -> None:
    """Gnina has no ``--energy_range``: asking for it is a command line parse error, and the
    run dies with gnina's usage instead of a pose. It thins its poses by RMSD instead."""
    seen = _watched(monkeypatch, [(-9.1, 0.9, 7.2)])
    gnina.dock_one(
        pocket.receptor,
        pocket.mol,
        pocket.box,
        program=gnina.Program("/usr/local/bin/gnina"),
    )
    assert not any(argument.startswith("--energy_range") for argument in seen[0])
    assert "--min_rmsd_filter=1.0" in seen[0]


def test_scoring_a_pose_where_it_stands_needs_no_box(monkeypatch, pocket) -> None:
    seen = _watched(monkeypatch, [(-7.9, 0.872, 9.22)])
    pose = gnina.score_only(
        pocket.receptor, pocket.mol, program=gnina.Program("/usr/local/bin/gnina")
    )
    assert pose.cnn_score == pytest.approx(0.872)
    assert "--score_only" in seen[0]
    assert not any(argument.startswith("--center_x") for argument in seen[0])


def test_a_run_that_wrote_nothing_is_an_error(monkeypatch, pocket) -> None:
    _watched(monkeypatch)  # the command succeeds but no out.sdf appears
    with pytest.raises(gnina.GninaError, match="no poses"):
        gnina.dock_one(
            pocket.receptor,
            pocket.mol,
            pocket.box,
            program=gnina.Program("/usr/local/bin/gnina"),
        )


def test_a_ligand_with_no_conformer_is_refused(monkeypatch, pocket) -> None:
    _watched(monkeypatch, [(-9.1, 0.9, 7.2)])
    flat = Chem.MolFromSmiles("CCO")
    with pytest.raises(gnina.GninaError, match="no 3D conformer"):
        gnina.dock_one(
            pocket.receptor, flat, pocket.box, program=gnina.Program("/usr/local/bin/gnina")
        )


def test_the_receptor_a_run_already_wrote_is_the_one_docked_against(monkeypatch, pocket) -> None:
    from chemsuite.apps.viewer.dock.vina import written

    seen = _watched(monkeypatch, [(-9.1, 0.9, 7.2)])
    with written(pocket.receptor) as files:
        gnina.dock_one(
            pocket.receptor,
            pocket.mol,
            pocket.box,
            program=gnina.Program("/usr/local/bin/gnina"),
            files=files,
        )
        assert f"--receptor={files.receptor}" in seen[0]


def test_what_gnina_printed_is_what_the_error_says(monkeypatch, pocket) -> None:
    def watch(program, arguments, cancel, cwd):
        return subprocess.CompletedProcess(arguments, 1, "", "Error: could not read receptor")

    monkeypatch.setattr(gnina, "_run", watch)
    with pytest.raises(gnina.GninaError, match="could not read receptor"):
        gnina.dock_one(
            pocket.receptor,
            pocket.mol,
            pocket.box,
            program=gnina.Program("/usr/local/bin/gnina"),
        )


# -- covalent docking (G5a) ---------------------------------------------------------------------
#: 80U's own warhead: the acrylamide carbon the crystal bonds to Cys797's SG
WARHEAD = "[$(C=CC)]"
COVALENT = gnina.Covalent("A:797:SG", WARHEAD)


def test_a_covalent_run_names_the_atom_the_pattern_and_the_bond_order(monkeypatch, pocket) -> None:
    seen = _watched(monkeypatch, [(-11.0, 0.9, 8.0)])
    gnina.dock_one(
        pocket.receptor,
        pocket.mol,
        pocket.box,
        gnina.Options(cnn_scoring=gnina.NO_CNN, covalent=COVALENT),
        program=gnina.Program("/usr/local/bin/gnina"),
    )
    assert "--covalent_rec_atom=A:797:SG" in seen[0]
    assert f"--covalent_lig_atom_pattern={WARHEAD}" in seen[0]
    assert "--covalent_bond_order=1" in seen[0]
    # the optional ones are sent only when they are asked for
    assert not any(a.startswith("--covalent_lig_atom_position") for a in seen[0])
    assert "--covalent_fix_lig_atom_position" not in seen[0]
    assert "--covalent_optimize_lig" not in seen[0]


def test_an_ordinary_run_sends_no_covalent_flag(monkeypatch, pocket) -> None:
    seen = _watched(monkeypatch, [(-9.0, 0.5, 6.0)])
    gnina.dock_one(
        pocket.receptor, pocket.mol, pocket.box, program=gnina.Program("/usr/local/bin/gnina")
    )
    assert not any(argument.startswith("--covalent") for argument in seen[0])


def test_the_bonding_atom_can_be_seeded_and_pinned(monkeypatch, pocket) -> None:
    """A position only starts the ligand off; pinning it holds the atom there."""
    seen = _watched(monkeypatch, [(-11.0, 0.9, 8.0)])
    program = gnina.Program("/usr/local/bin/gnina")
    seeded = gnina.Covalent("A:797:SG", WARHEAD, position=(24.22, 6.91, 34.87))
    options = gnina.Options(cnn_scoring=gnina.NO_CNN, covalent=seeded)
    gnina.dock_one(pocket.receptor, pocket.mol, pocket.box, options, program=program)
    assert "--covalent_lig_atom_position=24.22,6.91,34.87" in seen[0]
    assert "--covalent_fix_lig_atom_position" not in seen[0]

    pinned = gnina.Options(
        cnn_scoring=gnina.NO_CNN, covalent=dataclasses.replace(seeded, fix_position=True)
    )
    gnina.dock_one(pocket.receptor, pocket.mol, pocket.box, pinned, program=program)
    assert "--covalent_fix_lig_atom_position" in seen[1]
    # gnina ignores the flag without a position, so it is never sent alone
    loose = gnina.Options(
        cnn_scoring=gnina.NO_CNN, covalent=gnina.Covalent("A:797:SG", WARHEAD, fix_position=True)
    )
    gnina.dock_one(pocket.receptor, pocket.mol, pocket.box, loose, program=program)
    assert "--covalent_fix_lig_atom_position" not in seen[2]


def test_relaxing_the_covalent_complex_is_asked_for_or_not_done(monkeypatch, pocket) -> None:
    """UFF over the merged residue and ligand changes the ligand's own bond lengths and
    angles, so it is never on by itself."""
    seen = _watched(monkeypatch, [(-11.0, 0.9, 8.0)])
    options = gnina.Options(
        cnn_scoring=gnina.NO_CNN,
        covalent=dataclasses.replace(COVALENT, optimize_ligand=True),
    )
    gnina.dock_one(
        pocket.receptor,
        pocket.mol,
        pocket.box,
        options,
        program=gnina.Program("/usr/local/bin/gnina"),
    )
    assert "--covalent_optimize_lig" in seen[0]


def test_a_covalent_pose_is_scored_where_it_stands(monkeypatch, pocket) -> None:
    """Under ``--score_only`` gnina bonds the ligand where it already is, so the covalent
    flags go with it."""
    seen = _watched(monkeypatch, [(-10.2, 0.8, 7.7)])
    gnina.score_only(
        pocket.receptor,
        pocket.mol,
        options=gnina.Options(cnn_scoring=gnina.NO_CNN, covalent=COVALENT),
        program=gnina.Program("/usr/local/bin/gnina"),
    )
    assert "--score_only" in seen[0] and "--covalent_rec_atom=A:797:SG" in seen[0]


def test_a_covalent_run_refuses_flexible_side_chains(monkeypatch, pocket) -> None:
    """Gnina itself cannot mix ``--flex`` with covalent docking: it makes the bonded residue
    flexible. Refused by name rather than by quietly docking a rigid receptor."""
    _watched(monkeypatch, [(-11.0, 0.9, 8.0)])
    flexible = dataclasses.replace(pocket.receptor, flexible="ATOM      1  N   MET A 790\n")
    with pytest.raises(gnina.GninaError, match="flexible side chains"):
        gnina.dock_one(
            flexible,
            pocket.mol,
            pocket.box,
            gnina.Options(cnn_scoring=gnina.NO_CNN, covalent=COVALENT),
            program=gnina.Program("/usr/local/bin/gnina"),
        )


def test_an_ordinary_run_still_docks_with_flexible_side_chains(monkeypatch, pocket) -> None:
    """The refusal above is the covalent one's alone: gnina's own ``--flex`` is untouched."""
    seen = _watched(monkeypatch, [(-9.3, 0.6, 6.4)])
    flexible = dataclasses.replace(pocket.receptor, flexible="ATOM      1  N   MET A 790\n")
    gnina.dock_one(flexible, pocket.mol, pocket.box, program=gnina.Program("/usr/local/bin/gnina"))
    assert any(argument.startswith("--flex=") for argument in seen[0])


def test_a_ligand_without_the_warhead_is_refused_before_gnina_starts(monkeypatch, pocket) -> None:
    """Gnina skips such a ligand, writes nothing and exits happily, which would reach the
    chemist as "wrote no poses" with no hint of why."""
    seen = _watched(monkeypatch, [(-11.0, 0.9, 8.0)])
    with pytest.raises(gnina.GninaError, match="warhead pattern"):
        gnina.dock_one(
            pocket.receptor,
            _mol(),  # ethanol: no acrylamide anywhere in it
            pocket.box,
            gnina.Options(cnn_scoring=gnina.NO_CNN, covalent=COVALENT),
            program=gnina.Program("/usr/local/bin/gnina"),
        )
    assert not seen  # nothing was launched


def test_a_receptor_atom_gnina_could_not_read_is_refused() -> None:
    mol = _mol()
    for bad, says in (
        ("", "needs the receptor atom"),
        ("Cys797", "not a receptor atom"),
        ("AB:797:SG", "one-letter chain"),  # gnina takes a single character and nothing more
    ):
        with pytest.raises(gnina.GninaError, match=says):
            gnina.dock_one(None, mol, None, gnina.Options(covalent=gnina.Covalent(bad, "[C]")))
    # the coordinates gnina also takes are not a chain and are let through to the program
    with pytest.raises(gnina.GninaError, match="No gnina program is configured"):
        gnina.dock_one(
            None, mol, None, gnina.Options(covalent=gnina.Covalent("1.0,2.0,3.0", "[C]"))
        )


def test_a_warhead_that_is_not_a_pattern_is_refused() -> None:
    mol = _mol()
    for covalent, says in (
        (gnina.Covalent("A:797:SG", ""), "needs a SMARTS"),
        (gnina.Covalent("A:797:SG", "not a pattern"), "not a SMARTS"),
        (gnina.Covalent("A:797:SG", "[C]", bond_order=0), "order 0"),
    ):
        with pytest.raises(gnina.GninaError, match=says):
            gnina.dock_one(None, mol, None, gnina.Options(covalent=covalent))
