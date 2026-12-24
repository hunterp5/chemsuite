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

import pytest

from chemsuite.apps.viewer.qm import run, strain
from chemsuite.apps.viewer.qm.errors import QmError

from .conftest import BANNER, fake_xtb


def energies(folder, pose: float, relaxed: float):
    """A stand-in xtb that answers *pose* to a single point and *relaxed* to an optimization."""
    return fake_xtb(
        folder,
        f"""
        if "--opt" in sys.argv:
            lines = Path("input.xyz").read_text().splitlines()
            count = int(lines[0])
            out = [lines[0], ""]
            for line in lines[2:2 + count]:
                parts = line.split()
                out.append(
                    f"{{parts[0]}} {{float(parts[1]) + 0.1:.10f}} {{parts[2]}} {{parts[3]}}"
                )
            Path("xtbopt.xyz").write_text("\\n".join(out) + "\\n")
            print({BANNER!r}.format(energy={relaxed!r}))
        else:
            print({BANNER!r}.format(energy={pose!r}))
        """,
    )


def test_strain_is_the_difference_in_kcal(ethane, tmp_path) -> None:
    program = energies(tmp_path, pose=-42.0, relaxed=-42.1)
    found, relaxed = strain.local(ethane, program)
    assert found.pose == pytest.approx(-42.0)
    assert found.relaxed == pytest.approx(-42.1)
    assert found.hartree == pytest.approx(0.1)
    assert found.kcal == pytest.approx(0.1 * run.HARTREE_KCAL, rel=1e-9)
    assert found.kcal == pytest.approx(62.75, abs=0.01)
    assert found.method == run.GFN2 and found.solvent == run.GAS
    assert relaxed.GetNumAtoms() == ethane.GetNumAtoms()


def test_how_far_the_molecule_moved_is_reported(ethane, tmp_path) -> None:
    """A large strain shed by a small movement is a clash; the two are worth telling apart."""
    found, _ = strain.local(ethane, energies(tmp_path, pose=-42.0, relaxed=-42.1))
    # every atom moved 0.1 A along x, and aligning the two puts that back to nearly nothing
    assert found.moved == pytest.approx(0.0, abs=1e-6)


def test_a_pose_already_at_its_minimum_has_no_strain(ethane, tmp_path) -> None:
    found, _ = strain.local(ethane, energies(tmp_path, pose=-42.0, relaxed=-42.0))
    assert found.kcal == 0.0


def test_arithmetic_noise_is_reported_as_no_strain(ethane, tmp_path) -> None:
    """Never a small negative number, which is not a thing a strain energy can be."""
    tiny = strain.NOISE_KCAL / run.HARTREE_KCAL / 2
    found, _ = strain.local(ethane, energies(tmp_path, pose=-42.0, relaxed=-42.0 + tiny))
    assert found.kcal == 0.0
    assert found.hartree < 0.0  # the raw subtraction is kept for a review to check


def test_an_optimization_that_went_uphill_is_refused(ethane, tmp_path) -> None:
    """It did not do what it says it did, so there is no number to report."""
    program = energies(tmp_path, pose=-42.0, relaxed=-41.9)
    with pytest.raises(QmError, match="ended 62.75 kcal/mol above the pose"):
        strain.local(ethane, program)


def test_the_molecule_is_checked_before_any_process_starts(tmp_path) -> None:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles("[U]"))
    assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
    with pytest.raises(QmError, match="no parameters for U"):
        strain.local(mol, energies(tmp_path, pose=-1.0, relaxed=-2.0))


def three_energies(folder, pose: float, prepared: float, relaxed: float):
    """A stand-in that answers each of the three runs a prepared strain makes: the single point,
    the constrained optimization (the one given ``--input``) and the free one."""
    return fake_xtb(
        folder,
        f"""
        if "--opt" in sys.argv:
            lines = Path("input.xyz").read_text().splitlines()
            count = int(lines[0])
            held = "--input" in sys.argv
            shift = 0.01 if held else 0.2
            out = [lines[0], ""]
            for line in lines[2:2 + count]:
                parts = line.split()
                out.append(
                    f"{{parts[0]}} {{float(parts[1]) + shift:.10f}} {{parts[2]}} {{parts[3]}}"
                )
            Path("xtbopt.xyz").write_text("\\n".join(out) + "\\n")
            Path(os.environ["CHEMSUITE_RUNS"]).open("a").write(
                ("held" if held else "free") + "\\n"
            )
            print({BANNER!r}.format(energy={prepared!r} if held else {relaxed!r}))
        else:
            Path(os.environ["CHEMSUITE_RUNS"]).open("a").write("point\\n")
            print({BANNER!r}.format(energy={pose!r}))
        """,
    )


@pytest.fixture
def runs_made(tmp_path, monkeypatch):
    """Which runs a strain made, in order."""
    log = tmp_path / "runs.txt"
    log.write_text("")
    monkeypatch.setenv("CHEMSUITE_RUNS", str(log))
    return lambda: log.read_text().split()


def test_a_pose_measured_as_it_stands_is_single_pointed(ethane, tmp_path, runs_made) -> None:
    program = three_energies(tmp_path, pose=-42.0, prepared=-42.05, relaxed=-42.1)
    found, _ = strain.local(ethane, program, prepare=strain.AS_IS)
    assert runs_made() == ["point", "free"], "nothing is held before the energy is taken"
    assert found.pose == pytest.approx(-42.0)
    assert found.prepared == strain.AS_IS
    assert found.settled == 0.0, "nothing was done to the pose, so it moved nowhere"
    assert found.force_constant == 0.0


@pytest.mark.parametrize("prepare", [strain.HYDROGENS, strain.RESTRAINED])
def test_a_prepared_pose_is_measured_where_the_preparation_left_it(
    ethane, tmp_path, runs_made, prepare
) -> None:
    """The pose's energy is the one it has once the part that was free to move has settled, and
    the minimum is still found by walking downhill with nothing held."""
    program = three_energies(tmp_path, pose=-42.0, prepared=-42.05, relaxed=-42.1)
    found, _ = strain.local(ethane, program, prepare=prepare)
    assert runs_made() == ["held", "free"], "no single point: the held run gives the energy"
    assert found.pose == pytest.approx(-42.05), "the prepared energy, not the raw one"
    assert found.relaxed == pytest.approx(-42.1)
    assert found.kcal == pytest.approx(0.05 * run.HARTREE_KCAL, rel=1e-9)
    assert found.prepared == prepare


def test_the_preparations_own_movement_is_reported(ethane, tmp_path, runs_made) -> None:
    """A preparation that lets the pose drift has relaxed away the strain it was to measure."""
    found, _ = strain.local(
        ethane,
        three_energies(tmp_path, pose=-42.0, prepared=-42.05, relaxed=-42.1),
        prepare=strain.RESTRAINED,
    )
    # the stand-in moves every atom 0.01 A along x, and aligning puts that back to nothing
    assert found.settled == pytest.approx(0.0, abs=1e-6)


def test_a_restrained_pose_records_how_hard_it_was_held(ethane, tmp_path, runs_made) -> None:
    program = three_energies(tmp_path, pose=-42.0, prepared=-42.05, relaxed=-42.1)
    found, _ = strain.local(ethane, program, prepare=strain.RESTRAINED, force_constant=0.05)
    assert found.force_constant == pytest.approx(0.05)
    held, _ = strain.local(ethane, program, prepare=strain.HYDROGENS, force_constant=0.05)
    assert held.force_constant == 0.0, "nothing was restrained; it was fixed"


def test_the_heavy_atoms_are_what_is_held(ethane, tmp_path, runs_made) -> None:
    """Ethane is two carbons and six hydrogens: the carbons are held, the hydrogens settle."""
    program = fake_xtb(
        tmp_path,
        f"""
        Path(os.environ["CHEMSUITE_RUNS"]).open("a").write(
            Path("constraints.inp").read_text() if "--input" in sys.argv else "free\\n"
        )
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-42.0))
        """,
    )
    strain.local(ethane, program, prepare=strain.HYDROGENS)
    assert runs_made() == ["$fix", "atoms:", "1-2", "$end", "free"], "the carbons, one-based"


def test_an_unknown_preparation_is_refused(ethane, tmp_path) -> None:
    program = energies(tmp_path, pose=-42.0, relaxed=-42.1)
    with pytest.raises(QmError, match="Unknown preparation"):
        strain.local(ethane, program, prepare="sideways")
