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

"""Principal components and cross-correlations of a run's motion (MD_ANALYSIS_PLAN, T4a).

Both take one or more runs' frames ``(k, n, 3)`` of the same atoms, so several runs of a protein
share one analysis (T4b). Every frame of every run is fitted on the fit atoms onto **one**
average structure (iterated as :func:`.rmsd.average` does, over all the runs), then:

* :func:`principal` is Cartesian PCA of the measured atoms: the covariance of their fitted
  positions about the mean of every frame, unweighted (cpptraj's ``matrix covar``) or
  mass-weighted (``mwcovar``: each coordinate times the square root of its atom's mass). The
  eigenvectors' signs are fixed so that each one's largest element is positive. Each kept
  component also becomes a **mode of the whole structure**: every atom's displacement along it
  is the least-squares regression of the atom's fitted position on the component's score,
  d_i = Σ_t s_t x_it / Σ_t s_t² (the scores sum to zero), so side chains and a ligand move with
  the backbone; on a measured atom of an unweighted PCA it is the eigenvector itself. The mode
  is played about the frame nearest the average (the medoid), not the average itself, whose
  side chains are blurred.
* :func:`correlation` is the dynamic cross-correlation matrix (Ichiye and Karplus, Proteins
  1991, 11, 205): C_ij = ⟨Δr_i·Δr_j⟩ / √(⟨Δr_i²⟩⟨Δr_j²⟩), Δr about each run's own mean, the
  runs' covariances pooled by their frames. cpptraj's ``matrix correl``.

Qt-free: numpy and scipy.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass

import numpy as np
from scipy.linalg import eigh

from chemsuite.core.jobs import CancelToken, check

from . import rmsd as fits

#: eigenvalues kept for the variance table (the components projected are fewer)
KEPT = 20
#: the most components projected and played
MOST_COMPONENTS = 10
#: the most measured atoms a cross-correlation matrix takes (its table is n × n)
MOST_CORRELATED = 1000
#: the most numbers (frames × 3 × atoms) a PCA keeps in memory when its covariance would be
#: larger than its frames (float64: 400 MB)
MOST_VALUES = 50_000_000
#: a covariance at most this wide is summed frame by frame, else the frames are decomposed
WIDEST_COVARIANCE = 3000


class TooLarge(ValueError):
    """Too many atoms (or atoms and frames) for the analysis, in words."""


@dataclass(frozen=True)
class Principal:
    """A PCA of the measured atoms ``of``."""

    eigenvalues: np.ndarray  # (≤ KEPT,) Å² (amu Å² mass-weighted), largest first
    total: float  # the trace: every component's variance
    vectors: np.ndarray  # (c, len(of), 3) unit eigenvectors
    projections: tuple[np.ndarray, ...]  # each run's (k, c) scores
    sigma: np.ndarray  # (c,) each component's SD over every frame (√eigenvalue)
    base: np.ndarray  # (n, 3) float32: the medoid frame, fitted
    modes: np.ndarray  # (c, n, 3) float32: each atom's displacement per unit score

    @property
    def variance(self) -> np.ndarray:
        """Each kept eigenvalue's share of the total, in %."""
        return 100.0 * self.eigenvalues / self.total if self.total > 0 else self.eigenvalues * 0

    def frames(self, component: int, count: int = 40, amplitude: float = 2.0) -> np.ndarray:
        """*count* frames ``(count, n, 3)`` along *component* (from 0): the medoid moved by
        a·σ·d, a = *amplitude* · sin 2πt, out to ±amplitude SDs and back."""
        t = np.arange(count) / count
        a = amplitude * np.sin(2.0 * np.pi * t) * float(self.sigma[component])
        moved = self.base[None] + a[:, None, None] * self.modes[component][None]
        return moved.astype(np.float32)


def check_size(n_atoms: int, n_frames: int, *, correlated: bool = False) -> None:
    """:exc:`TooLarge` when *n_atoms* measured over *n_frames* is more than the analysis takes."""
    if correlated and n_atoms > MOST_CORRELATED:
        raise TooLarge(f"a cross-correlation takes at most {MOST_CORRELATED:,} atoms, not "
                       f"{n_atoms:,}")  # fmt: skip
    if not correlated and 3 * n_atoms > WIDEST_COVARIANCE and 3 * n_atoms * n_frames > MOST_VALUES:
        raise TooLarge(f"{n_atoms:,} atoms over {n_frames:,} frames are too many for a PCA: "
                       "measure fewer atoms or raise the stride")  # fmt: skip


def average(
    runs: Sequence[np.ndarray], on: np.ndarray, atoms: np.ndarray, cancel: CancelToken | None = None
) -> tuple[np.ndarray, list[tuple[np.ndarray, np.ndarray]]]:
    """One average structure ``(n, 3)`` of every run's frames, fitted on *on* (filled only at
    *atoms* and *on*; the rest zero), iterated until it settles as :func:`.rmsd.average`; and
    each run's fits of its last round (:func:`_turns`), whose fitted frames average to it."""
    n = runs[0].shape[1]
    wanted = np.union1d(atoms, on)
    reference = np.zeros((n, 3))
    reference[wanted] = np.asarray(runs[0][0], dtype=np.float64)[wanted]
    total = sum(len(r) for r in runs)
    turns: list[tuple[np.ndarray, np.ndarray]] = []
    for _ in range(fits.ROUNDS):
        check(cancel)
        turns = _turns(runs, reference, on)
        summed = np.zeros((len(wanted), 3))
        for _r, _start, chunk in _chunks(runs, turns, wanted):
            summed += chunk.sum(axis=0)
        mean = summed / total
        moved = float(np.sqrt(((mean - reference[wanted]) ** 2).sum(axis=1).mean()))
        reference[wanted] = mean
        if moved < fits.SETTLED:
            break
    return reference, turns


def _turns(
    runs: Sequence[np.ndarray], reference: np.ndarray, on: np.ndarray
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Each run's fits onto *reference* on the atoms *on*: rotations (k, 3, 3), translations
    (k, 3). Found once, so each later pass only moves the atoms it needs."""
    target = reference[on]
    out = []
    for run in runs:
        rotations, translations = np.empty((len(run), 3, 3)), np.empty((len(run), 3))
        for start in range(0, len(run), fits.CHUNK):
            chunk = np.asarray(run[start : start + fits.CHUNK, on], dtype=np.float64)
            done = slice(start, start + len(chunk))
            rotations[done], translations[done] = fits.transforms(chunk, target)
        out.append((rotations, translations))
    return out


def _chunks(
    runs: Sequence[np.ndarray], turns, of: np.ndarray
) -> Iterator[tuple[int, int, np.ndarray]]:
    """Each run's atoms *of* fitted by *turns*, a chunk at a time: (run, first frame,
    (k, len(of), 3))."""
    for r, run in enumerate(runs):
        rotations, translations = turns[r]
        for start in range(0, len(run), fits.CHUNK):
            chunk = np.asarray(run[start : start + fits.CHUNK][:, of], dtype=np.float64)
            done = slice(start, start + len(chunk))
            yield r, start, fits.apply(chunk, rotations[done], translations[done])


def _decompose(runs, turns, of, centre, weight, cancel):
    """The covariance's largest eigenvalues (at most :data:`KEPT`) and their vectors, its trace,
    the mean deviation from *centre*, and each chunk's weighted deviations from *centre* when
    they fit in memory (else none): (run, first frame, (k, 3n))."""
    width = 3 * len(of)
    total_frames = sum(len(r) for r in runs)
    keep = total_frames * width <= MOST_VALUES
    pieces: list[tuple[int, int, np.ndarray]] = []
    if width > WIDEST_COVARIANCE and width > total_frames:  # decompose the frames themselves
        for r, start, chunk in _chunks(runs, turns, of):
            pieces.append((r, start, (chunk.reshape(len(chunk), width) - centre) * weight))
        x = np.concatenate([piece for _r, _s, piece in pieces])
        shift = x.mean(axis=0)
        x -= shift
        _u, singular, vt = np.linalg.svd(x, full_matrices=False)
        trace = float((x**2).sum() / total_frames)
        return singular[:KEPT] ** 2 / total_frames, vt[:KEPT].T, trace, shift, pieces
    summed, covariance = np.zeros(width), np.zeros((width, width))
    for r, start, chunk in _chunks(runs, turns, of):
        check(cancel)
        x = (chunk.reshape(len(chunk), width) - centre) * weight
        summed += x.sum(axis=0)
        covariance += np.ascontiguousarray(x.T) @ x  # a transposed view is 5× slower
        if keep:
            pieces.append((r, start, x))
    shift = summed / total_frames
    covariance = covariance / total_frames - np.outer(shift, shift)
    top = min(KEPT, width)  # only the largest eigenvalues are wanted
    values, vectors = eigh(covariance, subset_by_index=(width - top, width - 1))
    values, vectors = np.clip(values[::-1], 0.0, None), vectors[:, ::-1]
    return values, vectors, float(np.trace(covariance)), shift, pieces


def principal(
    runs: Sequence[np.ndarray],
    of: np.ndarray,
    on: np.ndarray,
    *,
    components: int = 3,
    masses: np.ndarray | None = None,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> Principal:
    """PCA of the atoms *of* over every frame of *runs*, fitted on the atoms *on* (see the
    module docstring); *masses* (one per atom of *of*) weight it. :exc:`TooLarge` for too
    many atoms and frames."""
    of, on = np.asarray(of), np.asarray(on)
    total_frames = sum(len(r) for r in runs)
    check_size(len(of), total_frames)
    width = 3 * len(of)
    c = max(1, min(int(components), MOST_COMPONENTS, width, total_frames))
    weight = np.ones(width) if masses is None else np.repeat(np.sqrt(masses), 3)
    if progress is not None:
        progress(0, 4)
    # the frames as the average's last round fitted them: they average to *reference*, which
    # moved under rmsd.SETTLED from what they were fitted onto
    reference, turns = average(runs, on, of, cancel)
    centre = reference[of].ravel()  # deviations from the average are summed: no cancellation
    if progress is not None:
        progress(1, 4)
    values, vectors, trace, shift, pieces = _decompose(runs, turns, of, centre, weight, cancel)
    mean = centre * weight + shift  # the weighted coordinates' mean
    if progress is not None:
        progress(2, 4)
    kept = vectors[:, :c].copy()
    for j in range(c):  # the sign: each vector's largest element positive
        if kept[np.argmax(np.abs(kept[:, j])), j] < 0:
            kept[:, j] *= -1.0
    projections = [np.zeros((len(run), c)) for run in runs]
    nearest = (np.inf, 0, 0)  # squared distance to the mean, run, frame

    def scored(r: int, start: int, x: np.ndarray) -> np.ndarray:
        """The scores of the deviations *x* from the mean; the medoid kept."""
        nonlocal nearest
        here = x @ kept
        projections[r][start : start + len(x)] = here
        apart = np.einsum("ij,ij->i", x, x)
        best = int(np.argmin(apart))
        if apart[best] < nearest[0]:
            nearest = (float(apart[best]), r, start + best)
        return here

    keep = bool(pieces)
    for r, start, x in pieces:
        scored(r, start, x - shift)
    pieces.clear()
    every = np.arange(runs[0].shape[1])
    moved = np.zeros((c, len(every) * 3))
    for r, start, whole in _chunks(runs, turns, every):  # the modes (and scores if not kept)
        check(cancel)
        if keep:
            here = projections[r][start : start + len(whole)]
        else:
            here = scored(r, start, whole[:, of].reshape(len(whole), width) * weight - mean)
        moved += here.T @ whole.reshape(len(whole), -1)  # Σ_t s_t x_t, (c, n·3)
    if progress is not None:
        progress(3, 4)
    scores = np.concatenate(projections)
    squares = (scores**2).sum(axis=0)
    modes = moved.reshape(c, len(every), 3) / np.where(squares > 0, squares, 1.0)[:, None, None]
    _d, r, frame = nearest
    rotations, translations = turns[r]
    one = np.asarray(runs[r][frame : frame + 1], dtype=np.float64)
    base = fits.apply(one, rotations[frame : frame + 1], translations[frame : frame + 1])[0]
    if progress is not None:
        progress(4, 4)
    return Principal(
        eigenvalues=values[:KEPT].copy(),
        total=trace,
        vectors=kept.T.reshape(c, len(of), 3),
        projections=tuple(projections),
        sigma=np.sqrt(values[:c]),
        base=base.astype(np.float32),
        modes=modes.astype(np.float32),
    )


def correlation(
    runs: Sequence[np.ndarray],
    of: np.ndarray,
    on: np.ndarray,
    cancel: CancelToken | None = None,
) -> np.ndarray:
    """The cross-correlation ``(n, n)`` of the atoms *of* over every frame of *runs*, fitted on
    the atoms *on* (see the module docstring). :exc:`TooLarge` above :data:`MOST_CORRELATED`."""
    of, on = np.asarray(of), np.asarray(on)
    check_size(len(of), sum(len(r) for r in runs), correlated=True)
    reference, turns = average(runs, on, of, cancel)
    centre = reference[of]
    pooled = np.zeros((len(of), len(of)))
    for r, run in enumerate(runs):
        dots = np.zeros((len(of), len(of)))
        summed = np.zeros((len(of), 3))
        for _r, _start, chunk in _chunks([run], [turns[r]], of):
            check(cancel)
            d = chunk - centre  # deviations from the average, summed without cancellation
            flat = d.transpose(1, 0, 2).reshape(len(of), -1)  # (n, k·3)
            dots += flat @ flat.T
            summed += d.sum(axis=0)
        k = len(run)
        mean = summed / k
        pooled += dots - k * (mean @ mean.T)  # Σ_t (x_i − x̄_i)·(x_j − x̄_j)
    spread = np.sqrt(np.clip(np.diag(pooled), 0.0, None))
    scale = np.outer(spread, spread)
    out = np.divide(pooled, scale, out=np.zeros_like(pooled), where=scale > 0)
    return np.clip(out, -1.0, 1.0)


def residue_shares(vectors: np.ndarray, residue_of: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The residues of the measured atoms, in order, and each component's share (%) of each:
    the sum of its atoms' squared loadings. *vectors* ``(c, n, 3)``; out ``(c, residues)``."""
    residues, inverse = np.unique(residue_of, return_inverse=True)
    squares = (np.asarray(vectors) ** 2).sum(axis=2)  # (c, n)
    out = np.zeros((len(vectors), len(residues)))
    for j, row in enumerate(squares):
        out[j] = 100.0 * np.bincount(inverse, weights=row, minlength=len(residues))
    return residues, out
