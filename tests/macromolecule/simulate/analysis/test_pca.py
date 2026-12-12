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

"""PCA and cross-correlation of frames whose motions are planted."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from chemsuite.macromolecule.simulate.analysis import engine, pca
from chemsuite.macromolecule.workspace.md_measures import DCCM, PCA, AtomSet, Measure

from .test_engine import crambin

CORE, MOVING, RIDER = np.arange(6), np.arange(6, 12), 12  # fitted on, measured, carried along
N = 13


def planted(k: int = 400, seed: int = 0, sigmas=(3.0, 1.0)):
    """Frames of 13 atoms: a rigid core (fitted on), six atoms moved along two orthonormal
    modes by exactly uncorrelated zero-mean scores, and an atom carried along the first mode
    at half its size in x; every frame then turned and moved rigidly."""
    rng = np.random.default_rng(seed)
    base = rng.normal(size=(N, 3)) * 4
    vectors = np.linalg.qr(rng.normal(size=(18, 2)))[0].T  # (2, 18) orthonormal
    scores = rng.normal(size=(k, 2))
    scores -= scores.mean(axis=0)
    scores = np.linalg.qr(scores)[0] * np.sqrt(k) * np.asarray(sigmas)  # var σ², uncorrelated
    frames = np.repeat(base[None], k, axis=0)
    frames[:, MOVING] += (scores @ vectors).reshape(k, 6, 3)
    frames[:, RIDER, 0] += 0.5 * scores[:, 0]
    turns = Rotation.random(k, random_state=seed).as_matrix()
    frames = np.einsum("kij,kmj->kmi", turns, frames) + rng.normal(size=(k, 1, 3)) * 10
    return frames, vectors, scores, base


def test_the_planted_modes_and_their_variances_come_back() -> None:
    frames, vectors, scores, base = planted()
    found = pca.principal([frames], MOVING, CORE, components=2)
    np.testing.assert_allclose(found.eigenvalues[:2], [9.0, 1.0], rtol=1e-9)
    np.testing.assert_allclose(found.eigenvalues[2:], 0.0, atol=1e-9)
    assert found.total == pytest.approx(10.0)
    np.testing.assert_allclose(found.variance[:2], [90.0, 10.0])
    # the planted vectors, turned into the frame of the average the frames were fitted onto
    turn, _shift = pca.fits.transforms(base[None, CORE], found.base[CORE])
    for j in range(2):
        turned = vectors[j].reshape(6, 3) @ turn[0].T
        dot = abs(float(found.vectors[j].ravel() @ turned.ravel()))
        assert dot == pytest.approx(1.0, abs=1e-9)
        corr = np.corrcoef(found.projections[0][:, j], scores[:, j])[0, 1]
        assert abs(corr) == pytest.approx(1.0, abs=1e-9)
    np.testing.assert_allclose(found.sigma, [3.0, 1.0])


def test_each_vector_is_signed_by_its_largest_element() -> None:
    frames, *_ = planted()
    found = pca.principal([frames], MOVING, CORE, components=2)
    for vector in found.vectors:
        flat = vector.ravel()
        assert flat[np.argmax(np.abs(flat))] > 0


def test_a_mode_moves_the_whole_structure_as_the_component_does() -> None:
    frames, *_ = planted()
    found = pca.principal([frames], MOVING, CORE, components=2)
    # on the measured atoms the mode is the eigenvector; the core stands still
    np.testing.assert_allclose(found.modes[0][MOVING], found.vectors[0], atol=1e-5)
    np.testing.assert_allclose(found.modes[0][CORE], 0.0, atol=1e-5)
    # the carried atom moves half the score in x, rotated into the average's frame
    assert float(np.linalg.norm(found.modes[0][RIDER])) == pytest.approx(0.5, abs=1e-5)
    assert float(np.linalg.norm(found.modes[1][RIDER])) == pytest.approx(0.0, abs=1e-5)
    played = found.frames(0, count=40, amplitude=2.0)
    assert played.shape == (40, N, 3)
    np.testing.assert_allclose(played[0], found.base, atol=1e-5)
    reach = np.linalg.norm(played - found.base[None], axis=2).max()
    expected = 2.0 * 3.0 * np.linalg.norm(found.modes[0], axis=1).max()
    assert reach == pytest.approx(expected, rel=1e-4)


def test_the_medoid_is_a_frame_of_the_run() -> None:
    frames, *_ = planted(k=50)
    found = pca.principal([frames], MOVING, CORE, components=1)
    every = np.arange(N)
    fitted = pca.fits.fitted(frames, found.base.astype(np.float64), every, every)
    rmsds = np.sqrt(((fitted - found.base[None]) ** 2).sum(axis=2).mean(axis=1))
    assert rmsds.min() < 1e-4


def test_several_runs_share_one_analysis() -> None:
    frames, *_ = planted(k=300)
    joint = pca.principal([frames[:100], frames[100:]], MOVING, CORE, components=2)
    alone = pca.principal([frames], MOVING, CORE, components=2)
    np.testing.assert_allclose(joint.eigenvalues, alone.eigenvalues, atol=1e-9)
    np.testing.assert_allclose(np.concatenate(joint.projections), alone.projections[0], atol=1e-6)
    assert [len(p) for p in joint.projections] == [100, 200]


def test_decomposing_the_frames_agrees_with_the_covariance(monkeypatch) -> None:
    frames, *_ = planted(k=12)  # fewer frames than the 18 coordinates
    by_covariance = pca.principal([frames], MOVING, CORE, components=2)
    monkeypatch.setattr(pca, "WIDEST_COVARIANCE", 0)
    by_frames = pca.principal([frames], MOVING, CORE, components=2)
    np.testing.assert_allclose(by_frames.eigenvalues[:2], by_covariance.eigenvalues[:2])
    assert by_frames.total == pytest.approx(by_covariance.total)
    np.testing.assert_allclose(by_frames.vectors, by_covariance.vectors, atol=1e-8)
    np.testing.assert_allclose(by_frames.projections[0], by_covariance.projections[0], atol=1e-8)
    np.testing.assert_allclose(by_frames.modes, by_covariance.modes, atol=1e-5)


def test_scores_too_many_to_keep_are_found_again(monkeypatch) -> None:
    frames, *_ = planted(k=200)
    kept = pca.principal([frames], MOVING, CORE, components=2)
    monkeypatch.setattr(pca, "MOST_VALUES", 10)  # nothing kept: the scores are found again
    again = pca.principal([frames], MOVING, CORE, components=2)
    np.testing.assert_allclose(again.projections[0], kept.projections[0], atol=1e-9)
    np.testing.assert_allclose(again.base, kept.base)


def test_mass_weights_scale_each_atoms_coordinates() -> None:
    frames, *_ = planted()
    masses = np.full(6, 4.0)  # every atom 4 amu: the covariance is 4 times as large
    weighted = pca.principal([frames], MOVING, CORE, components=2, masses=masses)
    np.testing.assert_allclose(weighted.eigenvalues[:2], [36.0, 4.0], rtol=1e-9)


def test_too_many_atoms_are_refused() -> None:
    with pytest.raises(pca.TooLarge):
        pca.check_size(pca.MOST_CORRELATED + 1, 10, correlated=True)
    with pytest.raises(pca.TooLarge):
        pca.check_size(5000, 10_000)
    pca.check_size(300, 10_000)


def test_atoms_moving_together_correlate_and_opposed_ones_anticorrelate() -> None:
    rng = np.random.default_rng(3)
    k = 500
    base = rng.normal(size=(9, 3)) * 5
    frames = np.repeat(base[None], k, axis=0)
    push = rng.normal(size=(k, 3))
    frames[:, 6] += push
    frames[:, 7] += push  # with 6
    frames[:, 8] -= push  # against 6
    turns = Rotation.random(k, random_state=4).as_matrix()
    frames = np.einsum("kij,kmj->kmi", turns, frames)
    matrix = pca.correlation([frames], np.array([6, 7, 8]), np.arange(6))
    np.testing.assert_allclose(np.diag(matrix), 1.0, atol=1e-9)
    assert matrix[0, 1] == pytest.approx(1.0, abs=1e-9)
    assert matrix[0, 2] == pytest.approx(-1.0, abs=1e-9)
    np.testing.assert_allclose(matrix, matrix.T)


def test_runs_pool_their_correlation_about_their_own_means() -> None:
    rng = np.random.default_rng(5)
    base = rng.normal(size=(8, 3)) * 5
    runs = []
    for shift in (0.0, 30.0):  # the second run sits 30 Å away in x for atoms 6 and 7
        frames = np.repeat(base[None], 200, axis=0)
        frames[:, 6] += rng.normal(size=(200, 3))
        frames[:, 7] += rng.normal(size=(200, 3))
        frames[:, 6:, 0] += shift
        runs.append(frames)
    matrix = pca.correlation(runs, np.array([6, 7]), np.arange(6))
    assert abs(matrix[0, 1]) < 0.2  # the shift between runs is not a correlation


def test_a_residues_share_sums_its_atoms_squared_loadings() -> None:
    vectors = np.zeros((1, 3, 3))
    vectors[0, 0, 0], vectors[0, 1, 1], vectors[0, 2, 2] = 0.6, 0.0, 0.8
    residues, shares = pca.residue_shares(vectors, np.array([4, 4, 9]))
    assert list(residues) == [4, 9]
    np.testing.assert_allclose(shares[0], [36.0, 64.0])


def _measure(kind, *texts, **params) -> Measure:
    return Measure("", "1CRN", kind, kind, tuple(AtomSet(t) for t in texts), params)


def test_the_engine_gives_a_pca_and_a_cross_correlation() -> None:
    s = crambin()
    rng = np.random.default_rng(6)
    xyz = s.xyz(0).astype(np.float64)
    frames = xyz[None] + rng.normal(scale=0.3, size=(30, s.n_atoms, 3))
    measures = [engine.resolve(s, m, s.active()) for m in (
        _measure(PCA, "name CA", "name CA", components=2),
        _measure(DCCM, "name CA", "name CA"),
    )]  # fmt: skip
    found = engine.analyse(s, frames, 10.0, measures)
    (components,) = found.components
    assert components.score_names() == ("pca PC1", "pca PC2")
    assert [series.name for series in found.series] == ["pca PC1", "pca PC2"]
    assert not any(series.plot for series in found.series)
    assert len(components.labels) == 46 and components.shares.shape == (2, 46)
    np.testing.assert_allclose(components.shares.sum(axis=1), 100.0)
    (correlation,) = found.correlations
    assert correlation.matrix.shape == (46, 46) and len(correlation.labels) == 46
    assert correlation.labels[0] == s.residue_label(int(s.residue_of[np.flatnonzero(
        s.name == "CA")[0]]))  # fmt: skip


def test_a_cross_correlation_of_too_many_atoms_cannot_be_run(monkeypatch) -> None:
    monkeypatch.setattr(pca, "MOST_CORRELATED", 40)  # crambin's 46 α-carbons are too many
    with pytest.raises(engine.MeasureError, match="at most 40 atoms"):
        engine.resolve(crambin(), _measure(DCCM, "name CA", "name CA"), crambin().active())
