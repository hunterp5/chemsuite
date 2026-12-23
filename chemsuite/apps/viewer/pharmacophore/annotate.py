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
"""Annotation points: the places on a ligand a chemist can put a feature by hand.

Each point is somewhere a feature could go: on an atom or a group (what :func:`.perceive.located`
finds) or out where a partner would sit (:func:`.perceive.projected`). Features of different
types at the same place make one point with several: a hydroxyl's oxygen is one point that is a
donor and an acceptor, and clicking it asks which. A point keeps the feature each of its types
would become — direction, cone and tolerance as perception gave them — so placing one by hand
gives the same feature an automatic build would.

A metal-binding feature is perceived on nearly every oxygen and nitrogen, which would make
almost every point two or three types and every click a question. Given the *metals* nearby,
:func:`annotate` keeps a Met type only on an atom within
:data:`~chemsuite.apps.viewer.ligands.interactions.METAL_MAX` of one: the contact distance a
receptor-based hypothesis takes a metal interaction from.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from chemsuite.apps.viewer.ligands.interactions import METAL_MAX
from chemsuite.chem.pharmacophore import perceive
from chemsuite.chem.pharmacophore.model import METAL, Feature

#: two places closer than this, Å, are one point
SAME_PLACE = 0.05


@dataclass(frozen=True)
class Annotation:
    """One point: the features it can become (one per type, in perception's order) and the
    atoms of the molecule they were perceived on."""

    features: tuple[Feature, ...]
    atoms: tuple[int, ...]

    @property
    def kinds(self) -> tuple[str, ...]:
        return tuple(f.kind for f in self.features)

    @property
    def center(self) -> np.ndarray:
        return self.features[0].point

    @property
    def projected(self) -> bool:
        return self.features[0].projected

    def feature(self, kind: str) -> Feature | None:
        return next((f for f in self.features if f.kind == kind), None)


def annotate(
    mol: Chem.Mol, conformer: int = -1, metals: np.ndarray | None = None
) -> tuple[Annotation, ...]:
    """Every annotation point of *mol*'s conformer: the features on it first, then the
    projected ones. With *metals* (n, 3), in the conformer's frame, a metal-binding type is
    kept only near one (:func:`near_metals`); without, every one is kept."""
    found = list(perceive.located(mol, conformer)) + list(perceive.projected(mol, conformer))
    if metals is not None:
        found = [(f, atoms) for f, atoms in found if f.kind != METAL or _near(f, metals)]
    points: list[tuple[list[Feature], tuple[int, ...]]] = []
    for feature, atoms in found:
        for features, _atoms in points:
            first = features[0]
            same = (
                first.projected == feature.projected
                and float(np.linalg.norm(first.point - feature.point)) < SAME_PLACE
            )
            if same:
                if all(f.kind != feature.kind for f in features):
                    features.append(feature)
                break
        else:
            points.append(([feature], atoms))
    return tuple(Annotation(tuple(features), atoms) for features, atoms in points)


def near_metals(points: tuple[Annotation, ...], metals: np.ndarray) -> tuple[Annotation, ...]:
    """*points* with a metal-binding type kept only within
    :data:`~chemsuite.apps.viewer.ligands.interactions.METAL_MAX` of one of *metals* (n, 3); a
    point left with no type at all goes."""
    out = []
    for point in points:
        kept = tuple(f for f in point.features if f.kind != METAL or _near(f, metals))
        if kept:
            out.append(point if len(kept) == len(point.features) else Annotation(kept, point.atoms))
    return tuple(out)


def _near(feature: Feature, metals: np.ndarray) -> bool:
    places = np.asarray(metals, float).reshape(-1, 3)
    if not len(places):
        return False
    return float(np.linalg.norm(places - feature.point, axis=1).min()) <= METAL_MAX
