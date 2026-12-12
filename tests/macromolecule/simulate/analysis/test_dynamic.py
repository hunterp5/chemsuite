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

"""Selections read on every frame (T4c): counts, centroids, nearest atoms and radii of gyration
over frames whose answers are known, with a run's waters and the structure's saved selections."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.simulate.analysis import dynamic, engine
from chemsuite.macromolecule.structure.select import compile_selection
from chemsuite.macromolecule.workspace.md_measures import (
    COUNT,
    DISTANCE,
    NEAREST,
    RG,
    RMSD,
    WATERS,
    AtomSet,
    Measure,
)

from .test_engine import crambin


def moving(n_frames: int = 3) -> np.ndarray:
    """Crambin's frames, its first residue moved 1 Å further along x in each."""
    s = crambin()
    frames = np.repeat(s.xyz(0)[None], n_frames, axis=0).astype(np.float32)
    first = s.residue_of == 0
    for t in range(n_frames):
        frames[t, first, 0] += t
    return frames


def pool_near(s, frames, near: list[int]) -> np.ndarray:
    """Four run waters per frame: *near[t]* of them 2 Å from residue 1's first atom, the rest
    far away."""
    anchor = frames[:, int(np.flatnonzero(s.residue_of == 0)[0])]
    water = np.full((len(frames), 4, 3), 500.0, np.float32)
    for t, k in enumerate(near):
        water[t, :k] = anchor[t] + np.array([0.0, 0.0, 2.0], np.float32)
        water[t, :k, 0] += np.arange(k) * 0.1
    return water


def test_a_count_reads_its_selection_on_every_frame_with_the_runs_waters() -> None:
    s = crambin()
    frames = moving(3)
    view = dynamic.Frames.of(s, frames, pool_near(s, frames, [2, 0, 4]))
    waters = compile_selection("water and within 3.5 of resi 1")
    assert list(dynamic.count(view, waters, WATERS)) == [2, 0, 4]
    assert list(dynamic.count(view, waters, dynamic.ATOMS)) == [2, 0, 4]  # oxygens alone
    # the residues near residue 1 change as it moves away along x
    near = compile_selection("polymer and within 4 of resi 1 and not resi 1")
    found = dynamic.count(view, near, dynamic.RESIDUES)
    for t in range(3):
        xyz = frames[t]
        first = s.residue_of == 0
        gap = np.linalg.norm(xyz[:, None] - xyz[first][None], axis=2).min(axis=1)
        expected = len(np.unique(s.residue_of[(gap < 4) & ~first]))
        assert found[t] == expected
    assert found[0] > found[2]


def test_centroids_and_nearest_atoms_frame_by_frame_and_nan_when_empty() -> None:
    s = crambin()
    frames = moving(3)
    view = dynamic.Frames.of(s, frames, pool_near(s, frames, [2, 0, 1]))
    waters = compile_selection("water and within 3.5 of resi 1")
    ca = np.flatnonzero((s.residue_of == 5) & (s.name == "CA"))
    found = dynamic.between(view, [waters, ca])
    assert np.isnan(found[1]) and np.isfinite(found[[0, 2]]).all()
    pool = view.water
    np.testing.assert_allclose(found[2], np.linalg.norm(pool[2, 0] - frames[2, ca[0]]), atol=1e-4)
    # nearest atoms of two fixed sets: the closest pair, as every pair measured gives
    one, two = np.flatnonzero(s.residue_of == 0), np.flatnonzero(s.residue_of == 10)
    nearest = dynamic.nearest(view, one, two)
    brute = [np.linalg.norm(f[one][:, None] - f[two][None], axis=2).min() for f in frames]
    np.testing.assert_allclose(nearest, brute, atol=1e-4)
    assert np.isnan(dynamic.nearest(view, waters, two)[1])


def test_a_radius_of_gyration_of_what_a_selection_holds() -> None:
    s = crambin()
    frames = moving(2)
    view = dynamic.Frames.of(s, frames)
    held = compile_selection("resi 1-3")
    atoms = np.flatnonzero(s.residue_of < 3)
    from chemsuite.macromolecule.simulate.analysis import stability

    np.testing.assert_allclose(dynamic.radius_of_gyration(view, held, True),
                               stability.radius_of_gyration(frames[:, atoms],
                                                            stability.masses(s.element[atoms])),
                               rtol=1e-6)  # fmt: skip


def test_the_runs_waters_are_numbered_after_the_structures_residues() -> None:
    s = crambin()
    frames = moving(1)
    view = dynamic.Frames.of(s, frames, pool_near(s, frames, [0]))
    assert dynamic.count(view, compile_selection("resi 1"), dynamic.RESIDUES)[0] == 1
    assert view.structure.res_seq[s.n_residues] == s.res_seq.max() + 1


def test_saved_selections_and_the_atoms_not_in_the_run_reach_the_frames() -> None:
    s = crambin()
    frames = moving(2)
    site = s.residue_of == 0
    left_out = np.ones(s.n_atoms, bool)
    left_out[np.flatnonzero(site)[:2]] = False  # two of its atoms were not in the run
    view = dynamic.Frames.of(s, frames, pool_near(s, frames, [1, 1]), {"site": site}, left_out)
    assert list(dynamic.count(view, compile_selection("$site"), dynamic.ATOMS)) == [
        site.sum() - 2] * 2  # fmt: skip
    near = compile_selection("water and within 3.5 of $site")
    assert list(dynamic.count(view, near, WATERS)) == [1, 1]


def test_the_engine_measures_dynamic_sets_and_refuses_them_where_atoms_must_be_fixed() -> None:
    s = crambin()
    frames = moving(4)
    water = pool_near(s, frames, [1, 0, 2, 0])
    near = AtomSet("water and within 3.5 of resi 1", dynamic=True)
    count = Measure("", "1CRN", COUNT, "Near", (near,), {"count": WATERS})
    centroid = Measure("", "1CRN", DISTANCE, "To water", (AtomSet("resi 6 and name CA"),
                       AtomSet("water and within 3.5 of resi 1", dynamic=True)))  # fmt: skip
    closest = Measure("", "1CRN", DISTANCE, "Closest", (AtomSet("resi 1"), AtomSet("resi 11")),
                      {"between": NEAREST})  # fmt: skip
    rg = Measure("", "1CRN", RG, "Rg", (AtomSet("polymer and within 6 of resi 1", dynamic=True),))
    measures = [engine.resolve(s, m, s.active()) for m in (count, centroid, closest, rg)]
    assert measures[0].sets[0].size == 0  # the structure has no water near: still measured
    got = engine.analyse(s, frames, 10.0, measures, water=water)
    by_name = {series.name: series for series in got.series}
    assert list(by_name["Near"].values) == [1, 0, 2, 0] and by_name["Near"].unit == WATERS
    assert np.isnan(by_name["To water"].values[[1, 3]]).all()
    assert by_name["Closest"].values[1] > by_name["Closest"].values[0]
    assert np.isfinite(by_name["Rg"].values).all()
    # half the frames empty: a summary of those with a value, and no equilibration
    rows = got.summary_columns()
    row = rows["Measure"].index("To water")
    assert rows["Mean"][row] is not None and rows[engine.SETTLED][row] is None
    with pytest.raises(engine.MeasureError, match="fixed atoms"):
        fixed = (AtomSet("resi 1", dynamic=True), AtomSet("name CA"))
        engine.resolve(s, Measure("", "1CRN", RMSD, "r", fixed), s.active())
    with pytest.raises(engine.MeasureError, match="saved selection"):
        engine.resolve(s, Measure("", "1CRN", COUNT, "c", (AtomSet("$gone", dynamic=True),)),
                       s.active())  # fmt: skip


def test_a_series_with_empty_frames_is_summarized_over_the_others() -> None:
    values = np.array([1.0, np.nan, 3.0, 5.0])
    series = engine.Series("d", "Å", values, cutoff=2.0)
    got = series.summary()
    assert got["mean"] == pytest.approx(3.0) and got["min"] == 1.0 and got["max"] == 5.0
    assert got["share"] == pytest.approx(1 / 3)  # of the three frames with a value
    assert series.empty_share == pytest.approx(0.25)
    assert np.isnan(engine.Series("e", "Å", np.full(3, np.nan)).summary()["mean"])
