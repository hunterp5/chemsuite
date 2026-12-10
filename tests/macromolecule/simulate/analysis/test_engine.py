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

"""Measures a chemist picks, run over frames whose answers are known."""

from __future__ import annotations

from functools import cache
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from chemsuite.macromolecule.simulate.analysis import engine, geometry
from chemsuite.macromolecule.simulate.analysis import rmsd as fits
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace.md_measures import (
    ABOVE,
    AVERAGE,
    BY_ATOM,
    DIHEDRAL,
    DISTANCE,
    OVERVIEW,
    RMSD,
    RMSF,
    STRUCTURE,
    AtomSet,
    Measure,
)

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


@cache
def crambin() -> Structure:
    return io.read(DATA / "1crn.cif.gz")


def measure(kind, *texts, **params) -> Measure:
    return Measure("", "1CRN", kind, kind, tuple(AtomSet(t) for t in texts), params)


def resolved(s, *measures):
    return [engine.resolve(s, m, s.active()) for m in measures]


def test_a_fit_takes_a_rigid_motion_away() -> None:
    rng = np.random.default_rng(1)
    reference = rng.normal(size=(20, 3)) * 5
    turns = Rotation.random(6, random_state=2).as_matrix()
    frames = np.einsum("kij,mj->kmi", turns, reference) + rng.normal(size=(6, 1, 3)) * 10
    every = np.arange(20)
    np.testing.assert_allclose(fits.rmsd(frames, reference, every, every), 0.0, atol=1e-9)
    moved = fits.fitted(frames, reference, every, every)
    np.testing.assert_allclose(moved, np.broadcast_to(reference, moved.shape), atol=1e-9)


def test_rmsd_is_measured_on_its_atoms_fitted_on_others() -> None:
    s = crambin()
    xyz = s.xyz(0)
    tail = np.flatnonzero(s.res_seq[s.residue_of] >= 40)
    frames = np.repeat(xyz[None], 3, axis=0).astype(np.float64)
    frames[1, tail] += [1.0, 0.0, 0.0]  # the tail moves 1 Å; the rest stays
    frames[2, tail] += [0.0, 2.0, 0.0]
    m = measure(RMSD, "resi 40-46", "resi 1-30 and name CA")
    got = engine.analyse(s, frames, 10.0, resolved(s, m)).series[0]
    np.testing.assert_allclose(got.values, [0.0, 1.0, 2.0], atol=1e-6)
    # fitted on the tail itself it has not moved at all
    on_itself = measure(RMSD, "resi 40-46", "resi 40-46")
    got = engine.analyse(s, frames, 10.0, resolved(s, on_itself)).series[0]
    np.testing.assert_allclose(got.values, 0.0, atol=1e-6)


def test_the_reference_is_the_first_frame_the_structure_or_the_average() -> None:
    s = crambin()
    frames = np.repeat(s.xyz(0)[None], 4, axis=0).astype(np.float64)
    ring = np.flatnonzero(s.res_seq[s.residue_of] == 10)
    for k, dx in enumerate([1.0, 3.0, 1.0, 3.0]):
        frames[k, ring] += [dx, 0.0, 0.0]
    calphas = "name CA and not resi 10"
    first, structure, mean = (
        measure(RMSD, "resi 10", calphas, reference=r) for r in ("first", STRUCTURE, AVERAGE)
    )
    got = engine.analyse(s, frames, 10.0, resolved(s, first, structure, mean)).series
    np.testing.assert_allclose(got[0].values, [0, 2, 0, 2], atol=1e-6)
    np.testing.assert_allclose(got[1].values, [1, 3, 1, 3], atol=1e-6)
    np.testing.assert_allclose(got[2].values, [1, 1, 1, 1], atol=1e-6)  # the mean is at +2 Å


def test_rmsf_by_residue_and_by_atom() -> None:
    s = crambin()
    frames = np.repeat(s.xyz(0)[None], 4, axis=0).astype(np.float64)
    moving = np.flatnonzero((s.res_seq[s.residue_of] == 20) & (s.name == "CA"))
    frames[:, moving] += np.array([[1.0], [-1.0], [1.0], [-1.0]])[:, :, None] * [0, 0, 1]
    by_residue = measure(RMSF, "name CA", "name CA")
    by_atom = measure(RMSF, "resi 20", "name CA", per=BY_ATOM)
    profiles = engine.analyse(s, frames, 10.0, resolved(s, by_residue, by_atom)).profiles
    values = dict(zip(profiles[0].labels, profiles[0].values, strict=True))
    assert len(values) == 46
    top = max(values, key=values.get)
    assert top.endswith(" 20") and values[top] == pytest.approx(1.0, abs=0.05)
    assert sorted(values.values())[-2] < 0.1
    assert len(profiles[1].labels) == int((s.res_seq[s.residue_of] == 20).sum())
    assert profiles[1].labels[0].startswith("A/")


def test_distances_angles_and_dihedrals_between_points() -> None:
    a = np.array([[1.0, 0, 0], [0, 1, 0]])
    b = np.zeros((2, 3))
    c = np.array([[0, 1.0, 0], [0, 1, 0]])
    np.testing.assert_allclose(geometry.distance(a, b), [1.0, 1.0])
    np.testing.assert_allclose(geometry.angle(a, b, c), [90.0, 0.0], atol=1e-9)
    # butane-like: a trans and a +60° gauche (IUPAC: clockwise is positive)
    p0 = np.array([[1.0, 0, 0], [1.0, 0, 0]])
    p1 = np.zeros((2, 3))
    p2 = np.array([[0, 0, 1.0], [0, 0, 1.0]])
    turn = np.radians(60.0)
    p3 = np.array([[-1.0, 0, 1], [np.cos(turn), np.sin(turn), 1]])
    np.testing.assert_allclose(geometry.dihedral(p0, p1, p2, p3), [180.0, 60.0], atol=1e-9)
    assert geometry.circular_mean(np.array([179.0, -179.0])) == pytest.approx(180.0)
    assert geometry.circular_sd(np.array([10.0, 10.0])) == pytest.approx(0.0, abs=1e-4)


def test_a_distance_between_centroids_with_a_cutoff() -> None:
    s = crambin()
    frames = np.repeat(s.xyz(0)[None], 4, axis=0).astype(np.float64)
    head = engine.atoms_of(s, AtomSet("resi 1"), s.active())
    tail = engine.atoms_of(s, AtomSet("resi 46"), s.active())
    apart = frames[0, tail].mean(axis=0) - frames[0, head].mean(axis=0)
    start = float(np.linalg.norm(apart))
    for k in range(4):  # the tail moves k Å away from the head
        frames[k, tail] += apart / start * k
    m = measure(DISTANCE, "resi 1", "resi 46")
    cut = measure(DISTANCE, "resi 1", "resi 46", cutoff=start + 1.5, side=ABOVE)
    series = engine.analyse(s, frames, 10.0, resolved(s, m, cut)).series
    np.testing.assert_allclose(series[0].values, start + np.arange(4), atol=1e-6)
    assert np.isnan(series[0].share())
    assert series[1].share() == pytest.approx(0.5)  # frames 3 and 4 are past it


def test_the_tables_number_frames_as_the_player_does() -> None:
    s = crambin()
    frames = np.repeat(s.xyz(0)[None], 3, axis=0)
    ms = [measure(DISTANCE, "resi 1", "resi 2"), measure(DISTANCE, "resi 1", "resi 2"),
          measure(DIHEDRAL, "resi 1", "resi 2", "resi 3", "resi 4"),
          measure(RMSF, "name CA", "name CA"), measure(OVERVIEW)]  # fmt: skip
    got = engine.analyse(s, frames, 20.0, resolved(s, *ms), first=4, stride=2)
    columns = got.frame_columns()
    assert columns[engine.FRAME] == [5, 7, 9]
    assert columns[engine.TIME] == [0.1, 0.14, 0.18]
    assert "distance (Å)" in columns and "distance (Å) 2" in columns and "dihedral (°)" in columns
    summary = got.summary_columns()
    assert summary["Measure"] == ["distance", "distance", "dihedral"]
    assert summary["SD"][0] == pytest.approx(0.0, abs=1e-6)
    assert len(got.profile_columns()["Residue"]) == 46


def test_a_measure_on_atoms_that_are_gone_or_unreadable_is_refused() -> None:
    s = crambin()
    with pytest.raises(engine.MeasureError, match="no atom"):
        engine.resolve(s, measure(DISTANCE, "resi 1", "resi 999"), s.active())
    with pytest.raises(engine.MeasureError, match="resi"):
        engine.resolve(s, measure(DISTANCE, "resi 1", "resi ((("), s.active())
    gone = Measure("", "1CRN", DISTANCE, "d", (AtomSet(uids=(int(s.uid[0]),)),
                                                AtomSet(uids=(10**9,))))  # fmt: skip
    with pytest.raises(engine.MeasureError, match="no longer"):
        engine.resolve(s, gone, s.active())
    with pytest.raises(engine.MeasureError, match="3 atoms"):
        engine.resolve(s, measure(RMSD, "name CA", "resi 1 and name CA"), s.active())
    named = {"site": s.res_seq[s.residue_of] == 5}
    found = engine.resolve(s, measure(DISTANCE, "$site", "resi 1"), s.active(), named)
    assert set(s.res_seq[s.residue_of[found.sets[0]]]) == {5}
