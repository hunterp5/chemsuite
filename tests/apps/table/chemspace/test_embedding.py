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

import numpy as np
import pytest

from chemsuite.apps.table.chemspace.embedding import Features, embed, pca
from chemsuite.apps.table.chemspace.som import default_size, som
from chemsuite.apps.table.descriptors.fingerprints import compute_fingerprints


def _blobs(per: int = 40, seed: int = 0):
    """Three well-separated groups in 8 dimensions, plus one row with a blank."""
    rng = np.random.default_rng(seed)
    centers = np.array([[0.0] * 8, [8.0] * 8, [0.0, 8.0] * 4])
    x = np.vstack([c + rng.normal(0, 0.5, (per, 8)) for c in centers])
    labels = np.repeat([0, 1, 2], per)
    columns = [np.append(x[:, j], np.nan if j == 0 else 1.0) for j in range(8)]
    return columns, labels


def _separated(coords: np.ndarray, labels: np.ndarray) -> bool:
    """Every point is nearer its own group's center than any other group's."""
    centers = np.array([coords[labels == g].mean(axis=0) for g in range(labels.max() + 1)])
    d = ((coords[:, None, :] - centers[None]) ** 2).sum(axis=2)
    return bool((d.argmin(axis=1) == labels).all())


@pytest.mark.slow
@pytest.mark.parametrize("method", ["pca", "umap", "tsne", "pacmap"])
def test_maps_separate_groups(method) -> None:
    columns, labels = _blobs()
    features = Features.from_columns(columns)
    result = embed(features, method, neighbors=10, perplexity=15)
    coords = result.coords
    assert coords.shape == (len(labels) + 1, 2)
    assert np.isnan(coords[-1]).all() and result.placed == len(labels)  # the blank row
    assert _separated(coords[:-1], labels)


@pytest.mark.slow
def test_pca_explained_and_fingerprints() -> None:
    columns, _ = _blobs()
    result = embed(Features.from_columns(columns), "pca")
    assert result.explained[0] > result.explained[1] > 0
    smiles = ["CCO", "CCO", "CCCO", "c1ccccc1", "Cc1ccccc1", "c1ccncc1", "", "CCCCO"]
    features = Features.from_fingerprints(compute_fingerprints(smiles))
    scores, ratio = pca(features, 2)
    assert scores.shape == (7, 2) and ratio.sum() <= 1.0
    coords = embed(features, "pca").coords
    assert np.allclose(coords[0], coords[1]) and np.isnan(coords[6]).all()


def test_umap_on_fingerprints_with_sampled_fit() -> None:
    from chemsuite.apps.table.chemspace.embedding import umap_map

    smiles = [f"{'C' * k}O" for k in range(1, 13)] + [f"c1ccccc1{'C' * k}" for k in range(12)]
    features = Features.from_fingerprints(compute_fingerprints(smiles))
    result = umap_map(features, neighbors=5, fit_max=16)
    assert result.placed == len(smiles) and result.notes
    labels = np.repeat([0, 1], 12)
    centers = np.array([result.coords[labels == g].mean(axis=0) for g in (0, 1)])
    spread = max(
        np.linalg.norm(result.coords[labels == g] - centers[g], axis=1).mean() for g in (0, 1)
    )
    assert np.linalg.norm(centers[0] - centers[1]) > spread  # alcohols apart from aromatics


def test_self_organizing_map() -> None:
    columns, labels = _blobs()
    result = som(Features.from_columns(columns), 6, 6, epochs=15)
    assert result.unit[-1] == -1 and result.counts().sum() == len(labels)
    groups = [set(result.unit[:-1][labels == g].tolist()) for g in range(3)]
    assert not (groups[0] & groups[1]) and not (groups[0] & groups[2])
    r, c = result.cell()
    assert np.isnan(r[-1]) and np.nanmin(r) >= 1 and np.nanmax(c) <= 6
    rows, columns = default_size(3000)  # about 5·√3000 ≈ 274 cells
    assert 220 <= rows * columns <= 330 and rows <= columns


@pytest.mark.slow
def test_fingerprint_pca_matches_sklearn() -> None:
    from sklearn.decomposition import PCA

    smiles = [
        "CCO",
        "CCCO",
        "CCCCO",
        "c1ccccc1",
        "Cc1ccccc1",
        "c1ccncc1",
        "CC(=O)O",
        "CCN",
        "C1CCCCC1",
    ]
    features = Features.from_fingerprints(compute_fingerprints(smiles))
    scores, ratio = pca(features, 3)
    reference = PCA(n_components=3, svd_solver="full")
    expected = reference.fit_transform(features.dense(dtype=np.float64))
    assert np.allclose(ratio, reference.explained_variance_ratio_, atol=1e-9)
    for k in range(3):  # equal up to the sign of each axis
        assert np.allclose(np.abs(scores[:, k]), np.abs(expected[:, k]), atol=1e-6)


def test_pca_on_other_components() -> None:
    columns, _ = _blobs()
    features = Features.from_columns(columns)
    full, ratio = pca(features, 3)
    result = embed(features, "pca", components=(1, 3))
    assert np.allclose(result.coords[:-1], full[:, [0, 2]])
    assert result.explained == pytest.approx((ratio[0], ratio[2]))
    assert "PC1" in result.notes[0] and "PC3" in result.notes[0]
    with pytest.raises(ValueError, match="increasing"):
        embed(features, "pca", components=(2, 1))


def test_umap_and_tsne_settings() -> None:
    columns, labels = _blobs()
    features = Features.from_columns(columns)
    result = embed(
        features, "umap", neighbors=10, metric="manhattan", spread=2.0, min_dist=0.5, epochs=100
    )
    assert _separated(result.coords[:-1], labels)
    with pytest.raises(ValueError, match="needs fingerprint bits"):
        embed(features, "umap", metric="dice")
    with pytest.raises(ValueError, match="spread"):
        embed(features, "umap", min_dist=0.9, spread=0.5)
    result = embed(
        features,
        "tsne",
        perplexity=15,
        learning_rate=100.0,
        iterations=500,
        exaggeration=8.0,
        reduce_to=4,
        init="random",
    )
    assert _separated(result.coords[:-1], labels)


@pytest.mark.slow
@pytest.mark.parametrize("method", ["pca", "umap", "tsne", "pacmap"])
def test_three_dimensional_maps(method) -> None:
    columns, labels = _blobs()
    result = embed(Features.from_columns(columns), method, dims=3, neighbors=10, perplexity=15)
    assert result.coords.shape == (len(labels) + 1, 3)
    assert np.isnan(result.coords[-1]).all()
    coords = result.coords[:-1]
    assert np.isfinite(coords).all()
    # t-SNE in 3D draws groups as shells rather than blobs: judge by nearest neighbors there
    d = ((coords[:, None, :] - coords[None]) ** 2).sum(axis=2)
    np.fill_diagonal(d, np.inf)
    agreement = (labels[d.argmin(axis=1)] == labels).mean()
    assert agreement > (0.9 if method == "tsne" else 0.95)  # t-SNE varies with the BLAS
    if method != "tsne":
        assert _separated(coords, labels)
    if method == "pca":
        assert len(result.explained) == 3 and "PC3" in result.notes[0]


@pytest.mark.slow
def test_pacmap_on_fingerprints_and_settings() -> None:
    smiles = ["CCO", "CCCO", "CCCCO", "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1", "", "CCCCCO"] * 3
    features = Features.from_fingerprints(compute_fingerprints(smiles))
    result = embed(features, "pacmap", neighbors=4, distance="angular", reduce_to=8, seed=1)
    assert result.method == "pacmap" and result.placed == 21
    again = embed(features, "pacmap", neighbors=4, distance="angular", reduce_to=8, seed=1)
    assert np.allclose(result.coords, again.coords, equal_nan=True)  # the seed repeats it
    with pytest.raises(ValueError, match="without PCA"):
        embed(features, "pacmap", distance="jaccard", reduce_to=8)
    with pytest.raises(ValueError, match="distance"):
        embed(features, "pacmap", distance="chebyshev")
    with pytest.raises(ValueError, match="2 or 3"):
        embed(features, "pacmap", dims=4)


@pytest.mark.slow
@pytest.mark.parametrize("n", [6, 8, 13, 20, 30, 36])
def test_pacmap_maps_a_few_compounds_by_their_bits(n) -> None:
    """With the settings its dialog opens on: PaCMAP lowers its neighbors for so few rows."""
    features = Features.from_fingerprints(
        compute_fingerprints(["C" * i + "O" for i in range(1, n + 1)])
    )
    result = embed(features, "pacmap", seed=3)
    assert result.coords.shape == (n, 2) and np.isfinite(result.coords).all()


@pytest.mark.slow
@pytest.mark.parametrize("method", ["tsne", "pacmap"])
def test_bit_distances_without_pca_keep_the_series_apart(method) -> None:
    chains = ["C" * i + "O" for i in range(2, 12)]
    rings = ["c1ccccc1" + "C" * i for i in range(10)]
    features = Features.from_fingerprints(compute_fingerprints(chains + rings))
    labels = np.array([0] * 10 + [1] * 10)
    distances = [None, "hamming"] if method == "pacmap" else [None]
    for distance in distances:  # None: Jaccard on the bits
        options = {"neighbors": 5} if method == "pacmap" else {"perplexity": 5}
        if distance:
            options["distance"] = distance
        result = embed(features, method, seed=3, **options)
        assert result.placed == 20 and _separated(result.coords, labels)


def test_bit_neighbors_are_the_nearest_rows(monkeypatch) -> None:
    from chemsuite.apps.table.chemspace import embedding
    from chemsuite.apps.table.descriptors.fingerprints import similarity

    smiles = [f"{'C' * i}c1ccccc1{'O' * (i % 3)}" for i in range(1, 30)]
    fps = compute_fingerprints(smiles)
    monkeypatch.setattr(embedding, "TILE_ROWS", 7)  # several tiles
    near = embedding.bit_neighbors(fps, 4)
    assert near.shape == (len(smiles), 4)
    for row in (0, 13, 28):
        sims = similarity(fps, fps.take(np.array([row])))
        sims[row] = -1
        assert np.allclose(np.sort(sims[near[row]])[::-1], np.sort(sims)[::-1][:4])
    near = embedding.bit_neighbors(fps, 3, "hamming")
    bits = np.unpackbits(fps.packed, axis=1, count=fps.kind.bits).astype(int)
    for row in (2, 20):
        differ = np.abs(bits - bits[row]).sum(axis=1)
        differ[row] = 10**6
        assert sorted(differ[near[row]]) == sorted(differ)[:3]


@pytest.mark.slow
def test_combined_features_weigh_both_blocks() -> None:
    smiles = ["CCO", "CCCO", "CCCCO", "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1", "", "CCCCCO"]
    fps = compute_fingerprints(smiles)
    logp = np.array([0.1, 0.5, 0.9, 2.0, 2.5, 3.0, 1.0, np.nan])
    mw = np.array([46, 60, 74, 78, 92, 106, 50, 88], dtype=float)
    features = Features.combined(fps, [logp, mw], dims=4)
    assert features.rows.tolist() == [0, 1, 2, 3, 4, 5]  # a fingerprint and both numbers
    blocks = features.matrix[:, :-2], features.matrix[:, -2:]
    for block in blocks:  # each block carries the same total variance
        assert block.var(axis=0).sum() == pytest.approx(1.0)
    result = embed(features, "pca")
    assert result.coords.shape == (8, 2) and result.placed == 6
