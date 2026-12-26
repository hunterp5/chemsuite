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

"""The GFN2 relaxed scan, driven against a stand-in xtb.

What a stand-in can check is everything the review cannot: that the walk visits the angles it
means to, holds each one through a constraint file xtb would read, carries the energies onto the
right bins, stops when it is told to, and refuses by name rather than reporting a number it has
no business reporting. Whether GFN2's profile is any *good* is `docs/qm/x4-review.md`, measured
against the real binary.
"""

from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.chem.qm.errors import QmError
from chemsuite.chem.qm.program import Program
from chemsuite.chem.torsions import gfn2, histogram
from chemsuite.chem.torsions.bonds import torsions
from chemsuite.chem.torsions.library import shipped
from chemsuite.core.jobs import Canceled, CancelToken
from tests.fake_xtb import BANNER, fake_xtb


def _mol(smiles: str) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=0xC0DE) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    return mol


@pytest.fixture
def scanner(tmp_path: Path) -> Program:
    """A stand-in that hands the geometry it was given straight back and prints an energy that
    moves, so a profile comes out with something in it.

    The energy counts the calls, which makes every point's energy known to the test: the first
    call is the free relaxation that settles the pose, and the rest are the walk's own points.
    """
    return fake_xtb(
        tmp_path,
        f"""
        seen = Path("calls.txt")
        count = int(seen.read_text()) + 1 if seen.exists() else 1
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-10.0 - count / 1000.0))
        """,
    )


def _counting(tmp_path: Path, folder: Path) -> Program:
    """A stand-in that counts its calls in *folder*, which outlives one calculation's own."""
    counter = folder / "calls.txt"
    return fake_xtb(
        tmp_path,
        f"""
        counter = Path({str(counter)!r})
        count = int(counter.read_text()) + 1 if counter.exists() else 1
        counter.write_text(str(count))
        Path(counter.parent / f"input-{{count}}.inp").write_text(
            Path("constraints.inp").read_text() if Path("constraints.inp").exists() else ""
        )
        Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-10.0 - count / 1000.0))
        """,
    )


def test_the_profile_is_labeled_gfn2_and_read_on_the_histogram_s_circle(scanner) -> None:
    """The same shape of answer :func:`energy.scan` gives, so one plot draws either."""
    mol = _mol("CCCC")
    found = torsions(mol)
    profile = gfn2.for_torsion(mol, found[0], scanner, shipped(), points=6)
    assert profile
    assert profile.method == "GFN2-xTB"
    assert profile.bond == found[0].bond
    assert len(profile.energies) == histogram.BINS
    assert profile.energies.min() == 0.0, "every profile is measured from its own lowest point"
    assert not math.isnan(profile.at(180.0))


def test_a_scan_in_water_asks_every_point_for_it_and_says_so(tmp_path, monkeypatch) -> None:
    """The settling relaxation too: a pose settled in the gas phase would start the walk from
    another method's minimum."""
    seen = []
    real = gfn2.run.optimize

    def spy(mol, program, options, *rest):
        seen.append(options.arguments())
        return real(mol, program, options, *rest)

    monkeypatch.setattr(gfn2.run, "optimize", spy)
    folder = tmp_path / "seen"
    folder.mkdir()
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    water = gfn2.run.Options(solvent=gfn2.WATER)
    profile = gfn2.scan(
        mol, quad, _counting(tmp_path, folder), points=4, both_ways=False, options=water
    )
    assert profile.method == "GFN2-xTB in water (ALPB)"
    assert len(seen) == 5
    assert all(args[args.index("--alpb") + 1] == "water" for args in seen)


def test_each_point_holds_its_own_angle_through_a_file_xtb_would_read(tmp_path) -> None:
    """One ``dihedral:`` line a point, one-based, at the bin center the walk is visiting, and
    none at all on the free relaxation that settles the pose first."""
    folder = tmp_path / "seen"
    folder.mkdir()
    program = _counting(tmp_path, folder)
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    gfn2.scan(mol, quad, program, points=4, both_ways=False)
    written = sorted(folder.glob("input-*.inp"), key=lambda p: int(p.stem.split("-")[1]))
    assert len(written) == 5, "one settling relaxation and four points"
    assert written[0].read_text() == "", "nothing is held while the pose settles"
    angles = []
    for path in written[1:]:
        text = path.read_text()
        assert "$constrain" in text and "force constant=2" in text
        line = next(part for part in text.splitlines() if "dihedral:" in part)
        atoms, _, angle = line.split(":")[1].strip().rpartition(",")
        assert [int(a) for a in atoms.split(",")] == [int(i) + 1 for i in quad]
        angles.append(float(angle))
    assert len(set(angles)) == 4, "a point an angle, not the same angle four times"
    assert all(any(abs(a - c) < 1e-6 for c in histogram.CENTERS) for a in angles)


def test_the_walk_carries_each_energy_onto_the_bin_it_was_measured_at(tmp_path) -> None:
    """The stand-in's energies fall in call order, so the last angle walked to is the lowest
    point of the profile and the first is its highest."""
    folder = tmp_path / "seen"
    folder.mkdir()
    program = _counting(tmp_path, folder)
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    profile = gfn2.scan(mol, quad, program, points=4, both_ways=False)
    written = sorted(folder.glob("input-*.inp"), key=lambda p: int(p.stem.split("-")[1]))
    walked = [
        float(
            next(part for part in path.read_text().splitlines() if "dihedral:" in part)
            .split(":")[1]
            .rpartition(",")[2]
        )
        for path in written[1:]
    ]
    assert profile.at(walked[-1]) == pytest.approx(0.0, abs=1e-6)
    assert profile.at(walked[0]) == pytest.approx(profile.energies.max(), abs=1e-6)


def test_a_point_xtb_will_not_hold_at_the_angle_asked_for_is_refused(tmp_path) -> None:
    """xtb's dihedral constraint is a harmonic bias, not a restraint: the optimizer can settle
    short of the angle and report the energy of wherever it stopped. A profile drawn from that
    would be read at angles its energies do not belong to, so it is refused by name."""
    program = fake_xtb(
        tmp_path,
        f"""
        kept = Path(os.environ["CHEMSUITE_TEST_FIRST"])
        if kept.exists():
            Path("xtbopt.xyz").write_text(kept.read_text())
        else:
            kept.write_text(Path("input.xyz").read_text())
            Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
        print({BANNER!r}.format(energy=-10.0))
        """,
    )
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    os.environ["CHEMSUITE_TEST_FIRST"] = str(tmp_path / "first.xyz")
    try:
        with pytest.raises(QmError, match="would not hold the bond"):
            gfn2.scan(mol, quad, program, points=4, both_ways=False)
    finally:
        del os.environ["CHEMSUITE_TEST_FIRST"]


def test_a_scan_stops_between_points_when_it_is_canceled(scanner) -> None:
    """A pane's job cancels a scan that costs a minute, and the cancel is read between points
    as well as inside one, so it does not wait out the point it is in."""
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    token = CancelToken()
    token.cancel()
    with pytest.raises(Canceled):
        gfn2.scan(mol, quad, scanner, points=4, both_ways=False, cancel=token)


def test_the_walk_counts_its_points_for_a_pane_waiting_on_it(scanner) -> None:
    """A GFN2 bond is 24 s at the median and up to nearly four minutes (docs/qm/x4-review.md),
    so a pane is owed a count: one call a point, over the whole scan and not each sweep of it,
    ending at the total."""
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    seen: list[tuple[int, int]] = []
    gfn2.scan(mol, quad, scanner, points=4, both_ways=True, progress=lambda *at: seen.append(at))
    assert seen == [(1, 8), (2, 8), (3, 8), (4, 8), (5, 8), (6, 8), (7, 8), (8, 8)]


def test_a_canceled_walk_stops_counting_where_it_stopped(scanner) -> None:
    """The count a pane last saw is the work that was really done."""
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    token, seen = CancelToken(), []

    def counted(done: int, total: int) -> None:
        seen.append((done, total))
        if done == 2:
            token.cancel()

    with pytest.raises(Canceled):
        gfn2.scan(mol, quad, scanner, points=4, both_ways=True, cancel=token, progress=counted)
    assert seen == [(1, 8), (2, 8)]


def test_an_element_gfn_has_no_parameters_for_is_refused_by_name(scanner) -> None:
    """Refused, where :func:`energy.scan` answers a molecule MMFF94 cannot do with an empty
    profile: a missing force-field parameter is ordinary and this is not."""
    mol = Chem.AddHs(Chem.MolFromSmiles("[Th]CCC"))
    assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
    found = torsions(mol)
    assert found, "the C–C bond is still rotatable"
    with pytest.raises(QmError, match="Th"):
        gfn2.for_torsion(mol, found[0], scanner, shipped(), points=4)


def test_a_bond_in_a_ring_is_refused_rather_than_pulled_apart(scanner) -> None:
    """Turning a ring bond moves nothing, so every point would start from the same geometry and
    the constraint would be asking xtb to tear the ring open. :func:`bonds.torsions` never
    offers one; a quadruple handed in directly is caught here."""
    mol = _mol("C1CCCCC1")
    with pytest.raises(QmError, match="in a ring"):
        gfn2.scan(mol, (0, 1, 2, 3), scanner, points=4, both_ways=False)


def test_the_points_of_a_scan_must_divide_the_circle(scanner) -> None:
    """The same rule :func:`energy.scan` is held to, so the two are read at the same angles."""
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    with pytest.raises(ValueError, match="must divide"):
        gfn2.scan(mol, quad, scanner, points=7)


def test_both_ways_and_two_starts_cost_what_they_say_they_cost(tmp_path) -> None:
    """What the review is measuring is bought here: a sweep is *points* calls, and the walk is
    one settling relaxation plus a sweep per start per direction."""
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    for starts, both_ways, expected in (((0.0,), False, 1 + 4), ((0.0,), True, 1 + 8),
                                        ((0.0, 90.0), True, 1 + 16)):  # fmt: skip
        folder = tmp_path / f"seen-{len(starts)}-{both_ways}"
        folder.mkdir()
        binary = tmp_path / f"bin-{len(starts)}-{both_ways}"
        binary.mkdir()
        program = _counting(binary, folder)
        gfn2.scan(mol, quad, program, points=4, both_ways=both_ways, starts=starts)
        assert int((folder / "calls.txt").read_text()) == expected


def test_the_profile_of_the_same_scan_twice_is_the_same_profile(scanner) -> None:
    """The discipline X0 gate 4 holds every number in this layer to, on the walk as well."""
    mol = _mol("CCCC")
    quad = torsions(mol)[0].quads[-1][0]
    first = gfn2.scan(mol, quad, scanner, points=6, both_ways=False)
    second = gfn2.scan(mol, quad, scanner, points=6, both_ways=False)
    assert np.array_equal(first.energies, second.energies)
