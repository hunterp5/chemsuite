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
import numpy as np
import pytest
from rdkit import DataStructs
from rdkit.SimDivFilters import rdSimDivPickers

from chemsuite.apps.table.chemspace import cluster_methods as cm
from chemsuite.apps.table.chemspace import clustering as cl
from chemsuite.apps.table.descriptors import fingerprints as fpmod
from chemsuite.apps.table.descriptors.fingerprints import KINDS, Fingerprints, from_counts
from chemsuite.core.jobs import Canceled, CancelToken


def _synthetic(groups=6, per=25, noise=10, invalid=(5, 77), seed=0) -> Fingerprints:
    """*groups* families of fingerprints around a prototype each, *noise* unrelated ones, and
    some invalid rows."""
    rng = np.random.default_rng(seed)
    kind = KINDS["morgan2"]
    rows = []
    for _ in range(groups):
        proto = rng.random(kind.bits) < 0.03
        for _ in range(per):
            bits = proto.copy()
            flip = rng.random(kind.bits) < 0.006
            rows.append(bits ^ flip)
    rows.extend(rng.random(kind.bits) < 0.03 for _ in range(noise))
    bits = np.array(rows)
    order = rng.permutation(len(bits))
    bits = bits[order]
    valid = np.ones(len(bits), dtype=np.bool_)
    valid[list(invalid)] = False
    bits[~valid] = False
    out = Fingerprints(kind, np.packbits(bits, axis=1), valid)
    out.family = np.r_[np.repeat(np.arange(groups), per), np.full(noise, -1)][order]
    return out


@pytest.fixture(scope="module")
def fps():
    return _synthetic()


def _dense(fps: Fingerprints) -> np.ndarray:
    bits = np.unpackbits(fps.packed, axis=1, count=fps.kind.bits).astype(np.float64)
    return from_counts(bits @ bits.T, fps.counts[:, None], fps.counts[None, :], "tanimoto")


def _rdkit(fps: Fingerprints):
    bits = np.unpackbits(fps.packed, axis=1, count=fps.kind.bits)
    return [DataStructs.CreateFromBitString("".join(map(str, row))) for row in bits]


def _same_partition(a: np.ndarray, b: np.ndarray) -> bool:
    pairs = set(zip(a.tolist(), b.tolist(), strict=True))
    return len(pairs) == len(set(a.tolist())) == len(set(b.tolist()))


# -- sphere exclusion --------------------------------------------------------------------------
def test_sphere_exclusion_picks_rdkits_leaders(fps, monkeypatch) -> None:
    rows = np.flatnonzero(fps.valid)
    valid = fps.take(rows)
    cutoff = 0.37  # off the small-integer ratios, where float32 and double could disagree
    leaders = rdSimDivPickers.LeaderPicker().LazyBitVectorPick(_rdkit(valid), len(rows), 1 - cutoff)
    clusters = cm.sphere_exclusion(valid, cutoff)
    assert sorted(np.flatnonzero(clusters.centers).tolist()) == sorted(leaders)
    monkeypatch.setattr(fpmod, "TILE_ROWS", 7)  # blocks of candidates give the same leaders
    tiled = cm.sphere_exclusion(valid, cutoff)
    assert (tiled.labels == clusters.labels).all() and (tiled.centers == clusters.centers).all()


def test_sphere_exclusion_assigns_the_nearest_center(fps) -> None:
    clusters = cm.sphere_exclusion(fps, 0.45)
    sim = _dense(fps)
    centers = np.flatnonzero(clusters.centers)
    assert (sim[np.ix_(centers, centers)] - np.eye(len(centers)) < 0.45).all()
    assert (clusters.labels[~fps.valid] == -1).all()
    for row in np.flatnonzero(fps.valid):
        mine = centers[clusters.labels[centers] == clusters.labels[row]][0]
        assert sim[row, mine] >= 0.45 or row == mine
        assert sim[row, mine] == sim[row, centers].max()


# -- Jarvis-Patrick ----------------------------------------------------------------------------
def _brute_lists(fps: Fingerprints, k: int) -> np.ndarray:
    sim = _dense(fps)
    n = len(fps)
    out = np.full((n, k), -1)
    for i in np.flatnonzero(fps.valid):
        others = np.array([j for j in np.flatnonzero(fps.valid) if j != i])
        order = others[np.lexsort((others, -sim[i, others]))][: k - 1]
        out[i, 0] = i
        out[i, 1 : 1 + len(order)] = order
    return out


def _brute_jp(fps: Fingerprints, k: int, shared: int) -> np.ndarray:
    from scipy.sparse.csgraph import connected_components

    lists = _brute_lists(fps, k)
    n = len(fps)
    graph = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if not (fps.valid[i] and fps.valid[j]):
                continue
            a, b = set(lists[i]) - {-1}, set(lists[j]) - {-1}
            if j in a and i in b and len(a & b) >= shared:
                graph[i, j] = 1
    _n, labels = connected_components(graph, directed=False)
    return np.where(fps.valid, labels, -1)


def test_nearest_lists_match_brute_force(fps, monkeypatch) -> None:
    expected = _brute_lists(fps, 8)
    assert (cm.nearest_lists(fps, 8) == expected).all()
    monkeypatch.setattr(fpmod, "TILE_ROWS", 9)
    assert (cm.nearest_lists(fps, 8) == expected).all()


def test_jarvis_patrick_matches_brute_force(fps) -> None:
    for k, shared in ((16, 10), (8, 3)):
        clusters = cm.jarvis_patrick(fps, k, shared)
        expected = _brute_jp(fps, k, shared)
        assert _same_partition(clusters.labels, expected)
        assert (clusters.labels[~fps.valid] == -1).all()
        assert clusters.centers.sum() == clusters.count


# -- DBSCAN ------------------------------------------------------------------------------------
def test_dbscan_fingerprints_matches_sklearn(fps) -> None:
    from sklearn.cluster import DBSCAN

    rows = np.flatnonzero(fps.valid)
    sim = _dense(fps)[np.ix_(rows, rows)]
    cutoff, min_samples = 0.45, 5
    ref = DBSCAN(eps=1 - cutoff, min_samples=min_samples, metric="precomputed")
    ref.fit(np.clip(1 - sim, 0, None))
    clusters = cm.dbscan_fingerprints(fps, cutoff, min_samples)
    labels = clusters.labels[rows]
    core = np.zeros(len(rows), dtype=np.bool_)
    core[ref.core_sample_indices_] = True
    assert _same_partition(labels[core], ref.labels_[core])
    noise = ref.labels_ == -1
    assert (clusters.sizes()[rows][noise] == 1).all()  # noise: clusters of one
    border = ~core & ~noise
    for i in np.flatnonzero(border):  # with some core neighbor's cluster
        near = np.flatnonzero(core & (sim[i] >= cutoff))
        assert labels[i] in set(labels[near].tolist())
    assert (clusters.labels[~fps.valid] == -1).all()


def test_dbscan_and_hdbscan_on_columns() -> None:
    rng = np.random.default_rng(0)
    x = np.r_[rng.normal(0, 0.1, (20, 2)), rng.normal(5, 0.1, (15, 2)), [[20.0, -20.0]]]
    rows = np.r_[np.arange(10), np.arange(11, 37)]  # input row 10 has no features
    for clusters in (cm.dbscan_matrix(x, rows, 38, 0.5, 4), cm.hdbscan_matrix(x, rows, 38, 5)):
        assert clusters.labels[[10, 37]].tolist() == [-1, -1]
        assert set(clusters.labels[rows[:20]]) == {0} and set(clusters.labels[rows[20:35]]) == {1}
        assert clusters.sizes()[36] == 1  # the outlier: a cluster of its own
        assert clusters.count == 3 and clusters.centers.sum() == 3


def test_hdbscan_fingerprints_finds_the_families(fps, monkeypatch) -> None:
    clusters = cm.hdbscan_fingerprints(fps, 5)
    for family in range(6):  # each family whole, and apart from the others
        members = (fps.family == family) & fps.valid
        assert len(set(clusters.labels[members])) == 1
    found = {int(clusters.labels[(fps.family == f) & fps.valid][0]) for f in range(6)}
    assert len(found) == 6
    assert (clusters.labels[~fps.valid] == -1).all()
    monkeypatch.setattr(cl, "MAX_HIERARCHICAL", 10)
    with pytest.raises(ValueError, match="limited to 10 rows"):
        cm.hdbscan_fingerprints(fps, 5)


def test_methods_can_be_canceled(fps) -> None:
    token = CancelToken()
    token.cancel()
    for run in (cm.sphere_exclusion, cm.jarvis_patrick, cm.dbscan_fingerprints):
        with pytest.raises(Canceled):
            run(fps, cancel=token)
