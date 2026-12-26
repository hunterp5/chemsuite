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

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest

from chemsuite.chem.qm import run
from chemsuite.chem.qm.errors import QmError
from chemsuite.chem.qm.program import Program

from .conftest import BANNER, fake_xtb


def test_the_energy_is_the_one_xtb_printed(aspirin, energy_only) -> None:
    found = run.single_point(aspirin, energy_only)
    assert found.energy == pytest.approx(-42.5)
    assert found.kcal == pytest.approx(-42.5 * run.HARTREE_KCAL)
    assert found.geometry == ""  # a single point moves nothing
    assert found.seconds >= 0.0


def test_the_command_line_says_the_molecules_charge_and_spin(aspirin, tmp_path) -> None:
    program = fake_xtb(
        tmp_path,
        f"""
        Path("arguments.txt").write_text(" ".join(sys.argv[1:]))
        Path(os.environ["CHEMSUITE_TEST_OUT"]).write_text(" ".join(sys.argv[1:]))
        print({BANNER!r}.format(energy=-1.0))
        """,
    )
    out = tmp_path / "arguments.txt"
    os.environ["CHEMSUITE_TEST_OUT"] = str(out)
    try:
        run.single_point(aspirin, program, run.Options(solvent="water"))
    finally:
        del os.environ["CHEMSUITE_TEST_OUT"]
    arguments = out.read_text().split()
    assert arguments[0] == "input.xyz"
    assert "--sp" in arguments
    assert arguments[arguments.index("--chrg") + 1] == "-1"  # the carboxylate's own charge
    assert arguments[arguments.index("--uhf") + 1] == "0"
    assert arguments[arguments.index("--alpb") + 1] == "water"
    assert "--gfn" in arguments and arguments[arguments.index("--gfn") + 1] == "2"
    # without it, xtb reads a wavefunction an earlier run left behind
    assert "--norestart" in arguments


def test_every_run_gets_a_folder_of_its_own(ethane, tmp_path) -> None:
    """Two runs must not see each other's files: that is what makes the answer repeatable."""
    program = fake_xtb(
        tmp_path,
        f"""
        here = Path.cwd()
        seen = sorted(p.name for p in here.iterdir())
        Path(os.environ["CHEMSUITE_TEST_LOG"]).open("a").write(
            f"{{here}}|{{','.join(seen)}}\\n"
        )
        Path("xtbrestart").write_text("left behind")
        print({BANNER!r}.format(energy=-1.0))
        """,
    )
    log = tmp_path / "folders.log"
    os.environ["CHEMSUITE_TEST_LOG"] = str(log)
    try:
        run.single_point(ethane, program)
        run.single_point(ethane, program)
    finally:
        del os.environ["CHEMSUITE_TEST_LOG"]
    first, second = (line.split("|") for line in log.read_text().strip().splitlines())
    assert first[0] != second[0], "the two runs shared a folder"
    assert first[1] == second[1] == "input.xyz", "a run saw a file it did not write"
    assert not list(Path(first[0]).glob("*")) if Path(first[0]).is_dir() else True


def test_the_environment_carries_what_xtb_needs(tmp_path) -> None:
    program = Program("/nowhere/xtb", parameters="/params", threads=3)
    environment = program.environment()
    assert environment["XTBPATH"] == "/params"
    assert environment["OMP_NUM_THREADS"] == "3"
    assert environment["OMP_STACKSIZE"] == "4G"
    assert environment["PATH"] == os.environ["PATH"], "the machine's own environment is kept"
    # a system xtb finds its own parameters; overwriting XTBPATH would break it
    assert "XTBPATH" not in Program("/nowhere/xtb").environment()
    assert program.with_threads(8).threads == 8
    assert program.command(["--sp"]) == ["/nowhere/xtb", "--sp"]


def test_the_optimizer_moves_the_molecule_and_keeps_what_it_is(ethane, optimizer) -> None:
    before = ethane.GetConformer().GetPositions().copy()
    found, moved = run.optimize(ethane, optimizer)
    assert found.energy == pytest.approx(-42.6), "the last energy, not the first"
    after = moved.GetConformer().GetPositions()
    assert np.allclose(after[:, 0], before[:, 0] + 1.0)
    assert np.allclose(after[:, 1:], before[:, 1:])
    assert np.allclose(ethane.GetConformer().GetPositions(), before), "the input was moved"


@pytest.mark.parametrize(("solvent", "said"), [("", True), ("water", False)])
def test_a_molecule_xtb_took_apart_is_refused(ethane, tmp_path, solvent, said) -> None:
    """xtb exits 0 with an energy when downhill leads through a reaction. The energy is another
    molecule's, so it is refused, naming the bond; the gas phase is blamed only when it was one."""
    program = fake_xtb(
        tmp_path,
        f"""
        lines = Path("input.xyz").read_text().splitlines()
        symbol, x, y, z = lines[2].split()
        lines[2] = f"{{symbol}} {{float(x) + 40.0}} {{y}} {{z}}"
        Path("xtbopt.xyz").write_text("\\n".join(lines) + "\\n")
        print({BANNER!r}.format(energy=-42.5))
        """,
    )
    with pytest.raises(QmError, match="another molecule's") as refused:
        run.optimize(ethane, program, run.Options(solvent=solvent))
    assert "C0–C1 broke" in str(refused.value)
    assert ("gas phase" in str(refused.value)) is said


def test_a_run_that_gave_up_reports_nothing(ethane, tmp_path) -> None:
    """xtb does not reliably exit non-zero when its SCF gives up, so what it printed is read."""
    program = fake_xtb(
        tmp_path,
        f"""
        print({BANNER!r}.format(energy=-1.0))
        print("*** convergence criteria cannot be satisfied within 250 iterations ***")
        """,
    )
    with pytest.raises(QmError, match="did not converge"):
        run.single_point(ethane, program)


def test_a_failed_run_says_what_xtb_said(ethane, tmp_path) -> None:
    program = fake_xtb(
        tmp_path,
        """
        print("[ERROR] Program stopped due to fatal error")
        sys.exit(1)
        """,
    )
    with pytest.raises(QmError, match="fatal error"):
        run.single_point(ethane, program)


def test_a_run_that_printed_no_energy_is_refused(ethane, tmp_path) -> None:
    program = fake_xtb(tmp_path, 'print("normal termination of xtb")')
    with pytest.raises(QmError, match="no total energy"):
        run.single_point(ethane, program)


def test_an_optimization_that_wrote_no_geometry_is_refused(ethane, energy_only) -> None:
    with pytest.raises(QmError, match="wrote no geometry"):
        run.optimize(ethane, energy_only)


def test_a_missing_binary_says_so(ethane, tmp_path) -> None:
    with pytest.raises(QmError, match="Could not start xtb"):
        run.single_point(ethane, Program(str(tmp_path / "not-here")))


def test_unknown_settings_are_refused() -> None:
    with pytest.raises(QmError, match="Unknown method"):
        run.Options(method="b3lyp").arguments()
    with pytest.raises(QmError, match="Unknown convergence level"):
        run.Options(level="perfect").arguments()
    assert run.Options(method=run.GFNFF).arguments()[:1] == ["--gfnff"]


def test_the_version_is_read_from_what_xtb_prints(tmp_path) -> None:
    program = fake_xtb(tmp_path, 'print("      * xtb version 6.7.1 (8773279) compiled by ...")')
    assert run.version(program) == "6.7.1"
    assert run.version(fake_xtb(tmp_path, 'print("something else")')) == ""


#: what xtb 6.8.0 really prints when its optimizer gives up: the reason on stdout, in its own
#: fatal-error block, and a Fortran backtrace on stderr that names addresses and nothing else.
#: Taken from a run of N-methylbenzamide from a raw ETKDG geometry (``docs/qm/x0-review.md``).
CRASHED = """\
last geometry written to: xtblast.xyz

########################################################################
[ERROR] Program stopped due to fatal error
-8- Geometry optimization failed
-7- xtb_geoopt: Trying to recover from failed geometry optimization
-6- xtb_geoopt: Geometry optimization did not converge
-5- optimizer_ancopt: Could not relax/optimize structure
-4- optimizer_relax: SCF not converged, aborting...
-3- xtb_calculator_singlepoint: Electronic structure method terminated
-2- scf: Self consistent charge iterator terminated
-1- mctc_lapack_potrf: Factorisation of matrix failed
########################################################################
"""
BACKTRACE = """\
abnormal termination of xtb
Note: The following floating-point exceptions are signalling: IEEE_INVALID_FLAG
ERROR STOP

Error termination. Backtrace:
#0  0x1045d4403
#1  0x1045d4fd7
"""


def test_a_crash_that_is_really_a_non_convergence_says_so(ethane, tmp_path) -> None:
    """The real binary's own failure, which exits non-zero through a Fortran ``ERROR STOP``.

    The exit code is the least informative thing about it: the reason is in the block on stdout,
    and the stderr is a backtrace. A chemist handed "Error termination. Backtrace:" has learned
    nothing about their molecule.
    """
    program = fake_xtb(
        tmp_path,
        f"""
        print({CRASHED!r})
        sys.stderr.write({BACKTRACE!r})
        sys.exit(1)
        """,
    )
    with pytest.raises(QmError, match="did not converge on this molecule") as refused:
        run.optimize(ethane, program)
    assert "Backtrace" not in str(refused.value)
    assert "8 atoms" in str(refused.value)


def test_a_crash_about_something_else_quotes_xtbs_own_reason(ethane, tmp_path) -> None:
    """Not every fatal error is a non-convergence; the block's outermost line is the useful one."""
    program = fake_xtb(
        tmp_path,
        f"""
        print("########################################################################")
        print("[ERROR] Program stopped due to fatal error")
        print("-2- Could not find parameter file param_gfn2-xtb.txt")
        print("-1- mctc_env_error: Parameter file is missing")
        sys.stderr.write({BACKTRACE!r})
        sys.exit(1)
        """,
    )
    with pytest.raises(QmError, match="Could not find parameter file") as refused:
        run.single_point(ethane, program)
    assert "Backtrace" not in str(refused.value)


def test_atom_indices_are_one_based_and_joined_into_runs() -> None:
    """xtb's parser has a line-length limit a drug-sized molecule would run past one by one."""
    assert run.ranges([0, 1, 2, 4, 7, 8]) == "1-3,5,8-9"
    assert run.ranges([5, 0, 1]) == "1-2,6", "sorted, and the duplicates of a set"
    assert run.ranges([]) == ""


def test_the_constraint_file_is_what_xtb_reads() -> None:
    assert run.Constraints().text() == "", "nothing held, nothing written"
    assert not run.Constraints()
    held = run.Constraints(fixed=(0, 1, 2))
    assert held.text() == "$fix\n  atoms: 1-3\n$end\n"
    both = run.Constraints(restrained=(0, 3), force_constant=0.05)
    assert both.text() == "$constrain\n  force constant=0.05\n  atoms: 1,4\n$end\n"


def test_a_dihedral_is_written_one_based_in_the_order_it_is_read_along() -> None:
    """The atoms chemsuite counts from zero are the atoms xtb counts from one, and that
    difference exists in this one line and nowhere else."""
    turned = run.Constraints(dihedrals=(run.Dihedral((5, 4, 3, 2), -120.0),), force_constant=2.0)
    assert turned
    assert turned.text() == ("$constrain\n  force constant=2\n  dihedral: 6,5,4,3,-120\n$end\n")
    # one block, one force constant: xtb reads it once and applies it to everything in there
    with_atoms = run.Constraints(
        restrained=(0, 1), dihedrals=(run.Dihedral((0, 1, 2, 3), 90.0),), force_constant=0.5
    )
    assert with_atoms.text() == (
        "$constrain\n  force constant=0.5\n  atoms: 1-2\n  dihedral: 1,2,3,4,90\n$end\n"
    )


@pytest.mark.parametrize(
    "atoms", [(0, 1, 2), (0, 1, 2, 3, 4), (-1, 1, 2, 3)], ids=["three", "five", "below zero"]
)
def test_a_dihedral_that_is_not_four_atoms_of_the_molecule_is_refused(atoms) -> None:
    """Refused here rather than by xtb, which answers a dihedral list it cannot read with a
    *warning* and then optimizes with nothing held at all."""
    with pytest.raises(QmError):
        run.Constraints(dihedrals=(run.Dihedral(atoms, 0.0),)).text()


def test_a_constrained_optimization_is_given_the_file(ethane, tmp_path) -> None:
    program = fake_xtb(
        tmp_path,
        f"""
        Path(os.environ["CHEMSUITE_TEST_OUT"]).write_text(
            " ".join(sys.argv[1:]) + "\\n" + Path("constraints.inp").read_text()
        )
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-9.0))
        """,
    )
    out = tmp_path / "given.txt"
    os.environ["CHEMSUITE_TEST_OUT"] = str(out)
    try:
        run.optimize(ethane, program, constraints=run.Constraints(fixed=(0, 1)))
    finally:
        del os.environ["CHEMSUITE_TEST_OUT"]
    arguments, _, written = out.read_text().partition("\n")
    assert arguments.split()[arguments.split().index("--input") + 1] == run.INPUT
    assert written == "$fix\n  atoms: 1-2\n$end\n"


def test_an_optimization_with_nothing_held_is_given_no_file(ethane, tmp_path) -> None:
    program = fake_xtb(
        tmp_path,
        f"""
        Path(os.environ["CHEMSUITE_TEST_OUT"]).write_text(
            " ".join(sys.argv[1:]) + "\\n" + str(Path("constraints.inp").exists())
        )
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-9.0))
        """,
    )
    out = tmp_path / "given.txt"
    os.environ["CHEMSUITE_TEST_OUT"] = str(out)
    try:
        run.optimize(ethane, program, constraints=run.Constraints())
    finally:
        del os.environ["CHEMSUITE_TEST_OUT"]
    arguments, _, existed = out.read_text().partition("\n")
    assert "--input" not in arguments
    assert existed == "False"


def test_a_constraint_xtb_would_not_hold_is_refused(ethane, tmp_path) -> None:
    """xtb only *warns* when it cannot read a constraint list, and then optimizes with nothing
    held at all: exit code 0, a geometry written, and a number nobody asked for."""
    program = fake_xtb(
        tmp_path,
        f"""
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print("########################################################################")
        print("[WARNING] Please study the warnings concerning your input carefully")
        print("-1- userdata_fix: something is wrong in the fixing list")
        print("########################################################################")
        print({BANNER!r}.format(energy=-9.0))
        """,
    )
    with pytest.raises(QmError, match="would not hold what chemsuite asked"):
        run.optimize(ethane, program, constraints=run.Constraints(fixed=(0, 1)))
    # the same output without a constraint asked for is somebody else's warning, and is not ours
    found, _moved = run.optimize(ethane, program)
    assert found.energy == pytest.approx(-9.0)


def test_a_dihedral_xtb_would_not_hold_is_refused_and_says_what_it_said(ethane, tmp_path) -> None:
    """The dihedral half of the same warning, measured on 6.7.1: a ``dihedral:`` line of the
    wrong length or naming an atom the molecule has not got. Both lines xtb prints are
    repeated, because the one that says what is wrong is not the first of them."""
    program = fake_xtb(
        tmp_path,
        f"""
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print("-2- userdata_rdblock: handler could not process input")
        print("-1- userdata_constr: not enough arguments to constrain a dihedral")
        print({BANNER!r}.format(energy=-9.0))
        """,
    )
    with pytest.raises(QmError, match="rdblock.+constrain a dihedral"):
        run.optimize(
            ethane,
            program,
            constraints=run.Constraints(dihedrals=(run.Dihedral((0, 1, 2, 3), 60.0),)),
        )


def test_a_build_the_review_found_broken_is_named() -> None:
    """Named, not refused: chemsuite does not turn down a third-party build on one platform's
    evidence (``docs/qm/x0-review.md``)."""
    assert "macOS" in run.known_broken("6.8.0", "darwin")
    assert run.known_broken("6.7.1", "darwin") == ""
    assert run.known_broken("6.8.0", "win32") == "", "only the build that was measured"
