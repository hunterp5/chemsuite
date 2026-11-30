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
"""Superposing chains by sequence: a known motion recovered, a moved loop rejected, pockets."""

from __future__ import annotations

import gemmi
import numpy as np
import pytest

from chemsuite.macromolecule.align import superpose
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.structure.sequence import chain_sequences

SEQUENCE = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ"
THREE = {v: k for k, v in {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}.items()}  # fmt: skip


def _walk(rng: np.random.Generator, count: int) -> np.ndarray:
    steps = rng.normal(size=(count, 3))
    steps *= 3.8 / np.linalg.norm(steps, axis=1, keepdims=True)
    return np.cumsum(steps, axis=0)


def _chain(sequence: str, xyz: np.ndarray, extra: np.ndarray | None = None) -> Structure:
    lines = []
    serial = 1
    for k, (letter, (x, y, z)) in enumerate(zip(sequence, xyz, strict=True)):
        lines.append(f"ATOM  {serial:5d}  CA  {THREE[letter]} A{k + 1:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C")  # fmt: skip
        serial += 1
    if extra is not None:
        for x, y, z in extra:
            lines.append(f"HETATM{serial:5d}  C1  LIG B   1    "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C")  # fmt: skip
            serial += 1
    return io.parse("\n".join([*lines, "END", ""]), "pdb")


def _rotation(rng: np.random.Generator) -> np.ndarray:
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q *= np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    return q


def _moved(xyz: np.ndarray, rotation: np.ndarray, shift: np.ndarray) -> np.ndarray:
    return xyz @ rotation.T + shift


def test_a_known_motion_is_recovered_through_a_mutated_shorter_copy() -> None:
    rng = np.random.default_rng(3)
    xyz = _walk(rng, len(SEQUENCE))
    rotation, shift = _rotation(rng), np.array([12.0, -4.0, 30.0])
    # the copy loses its first four residues and three in the middle, with two mutations
    keep = [k for k in range(len(SEQUENCE)) if k >= 4 and not 20 <= k < 23]
    copy = "".join("W" if k in (10, 40) else SEQUENCE[k] for k in keep)
    reference = _chain(SEQUENCE, xyz)
    mobile = _chain(copy, _moved(xyz[keep], rotation, shift))
    found, alignment = superpose.superpose_chains(
        reference, chain_sequences(reference)[0], mobile, chain_sequences(mobile)[0]
    )
    assert found.total == len(keep)
    assert found.rmsd == pytest.approx(0.0, abs=1e-3)
    back = superpose.transformed(mobile, found.transform)
    assert np.allclose(back.xyz(), xyz[keep], atol=2e-3)
    assert (alignment.b[alignment.a == 30] == keep.index(30)).all()


def test_outlier_rejection_drops_a_moved_loop() -> None:
    rng = np.random.default_rng(4)
    xyz = _walk(rng, 60)
    moved = xyz.copy()
    moved[25:31] += np.array([8.0, 0.0, 0.0])  # a loop that moved
    rotation, shift = _rotation(rng), np.array([1.0, 2.0, 3.0])
    noisy = _moved(moved, rotation, shift) + rng.normal(scale=0.3, size=moved.shape)
    all_pairs = superpose.fit(noisy, xyz, cycles=0)
    trimmed = superpose.fit(noisy, xyz)
    assert all_pairs.used == 60
    assert not trimmed.kept[25:31].any()
    assert trimmed.used >= 50
    assert trimmed.rmsd < 0.6 < all_pairs.rmsd


def test_the_rmsd_agrees_with_gemmi() -> None:
    rng = np.random.default_rng(5)
    a = _walk(rng, 25)
    b = _moved(a, _rotation(rng), np.zeros(3)) + rng.normal(scale=0.5, size=a.shape)
    ours = superpose.fit(b, a, cycles=0)
    result = gemmi.superpose_positions([gemmi.Position(*p) for p in a],
                                       [gemmi.Position(*p) for p in b])  # fmt: skip
    assert ours.rmsd == pytest.approx(result.rmsd, rel=1e-6)


def test_a_pocket_limits_the_pairs_fitted() -> None:
    rng = np.random.default_rng(6)
    xyz = _walk(rng, len(SEQUENCE))
    ligand = xyz[30:32] + np.array([1.5, 0.0, 0.0])
    reference = _chain(SEQUENCE, xyz, extra=ligand)
    mobile = _chain(SEQUENCE, xyz + 5.0)
    scope = superpose.pocket(reference, ligand, radius=6.0)
    near = np.linalg.norm(xyz[:, None] - ligand[None], axis=2).min(axis=1) <= 6.0
    assert (scope[: len(SEQUENCE)] == near).all()
    found, _ = superpose.superpose_chains(
        reference, chain_sequences(reference)[0], mobile, chain_sequences(mobile)[0], scope=scope
    )
    assert found.total == int(near.sum())


def test_too_few_pairs_are_refused() -> None:
    with pytest.raises(ValueError, match="at least 3"):
        superpose.fit(np.zeros((2, 3)), np.zeros((2, 3)))
