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
"""Putting a molecule's features onto a hypothesis: does this conformer do what the pocket asks?

The design is **G3PS**'s (Permann, Seidel & Langer, *Molecules* 2021, 26, 7201), in five steps:

1. **buckets by type.** Each of the hypothesis's features can only be met by a probe feature of
   its own type, so every type with no candidate at all is known to be missed before any geometry
   is tried.
2. **triplet seeds.** Three of the hypothesis's features that are spread out and not in a line,
   against every triplet of candidates whose three distances agree with theirs inside the
   features' tolerances. Three pairs is the least that fixes a rigid body.
3. **Kabsch and refine.** The seed is fitted (:func:`chemsuite.chem.kabsch.fit`), every
   remaining feature is then given the nearest free candidate inside its tolerance sphere, and the
   fit is redone over the whole pairing until it stops growing.
4. **directions after the alignment, never during it** — G3PS's own point, and what makes the
   seeds cheap: a hydrogen bond's or a halogen bond's vector must lie within the feature's angle
   of the aligned probe's, and a ring's normal within it either way about, since a ring has no
   front and back. A **projected** feature (where a partner sits) is met only by a projected
   probe feature of its type, which :func:`match_molecule` adds where the hypothesis asks for
   one (:func:`.perceive.projected`); its direction is where it came from, so no angle is asked.
5. **exclusion spheres.** A heavy atom inside one rejects the pose, after up to
   :data:`NUDGES` small translations out of the wall — G3PS's three — which must leave every
   matched feature inside its tolerance.

Before any of it, **features of one type at one place are read as one feature with several
directions** (:func:`_merged`, :data:`SAME_PLACE`). A pharmacophore taken from a complex gives a
ligand atom one feature per partner it reaches — CDPKit's THRB pharmacophore has three donors on
one atom of eleven features — and they are alternatives, not three things to satisfy at once: no
molecule has three donors in one place, so asking for all eleven asks for the impossible and the
whole library misses. Merged, the eleven become eight places, each met when **any** of its
directions is. The hypothesis itself is untouched, and a match names the features the file has.

A match needs :attr:`~.model.Hypothesis.needed` features, so a hypothesis can ask for *n* of *m*
and a feature marked optional need not be met. The best match over the seeds is the one with the
highest :func:`~.score.fit`, ties going to the lower RMSD. Seeds are enumerated in a fixed order,
not sampled, so the same conformer and hypothesis always give the same answer.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from itertools import combinations

import numpy as np
from rdkit import Chem
from scipy.spatial import cKDTree

from chemsuite.chem.kabsch import fit

from . import perceive, score
from .model import RING, Feature, Hypothesis

#: two features of one type whose centers are this close (Å) are one feature with two
#: directions: a pharmacophore from a complex gives a ligand atom one per partner it reaches
SAME_PLACE = 0.5

#: how many seed fits to try, as G3PS's "Fast" setting does
GUESSES = 20
#: how many of the hypothesis's own triplets to seed from
TRIPLETS = 12
#: a seed's three features must be this far apart and this far from a straight line, Å
SEED_SPREAD = 2.0
SEED_AREA = 0.5
#: refinement passes over a seed's pairing
PASSES = 3
#: translations tried to clear an exclusion sphere (G3PS's three), and the furthest they may go
NUDGES = 3
NUDGE_MAX = 1.0
#: a nudge goes this little past the wall, so leaving it is not a question of rounding, Å
MARGIN = 1e-3
#: a match this good ends the search
GOOD_ENOUGH = 0.95


@dataclass(frozen=True)
class Match:
    """What a molecule's features make of a hypothesis.

    *transform* is the 4×4 that moves the probe onto the hypothesis, *pairs* the ``(hypothesis
    feature, probe feature)`` indices (into :attr:`~.model.Hypothesis.enabled` and the probe's
    own list), *rmsd* the root-mean-square distance over them after the fit, and *score* the fit
    score of :func:`~.score.fit`.
    """

    transform: np.ndarray
    pairs: tuple[tuple[int, int], ...]
    rmsd: float
    score: float

    def moved(self, xyz: np.ndarray) -> np.ndarray:
        """*xyz* (n, 3) in the probe's frame, moved onto the hypothesis."""
        return np.asarray(xyz, float) @ self.transform[:3, :3].T + self.transform[:3, 3]


def match(
    hypothesis: Hypothesis,
    features: Sequence[Feature],
    heavy: np.ndarray | None = None,
    guesses: int = GUESSES,
) -> Match | None:
    """The best way *features* satisfy *hypothesis*, or ``None`` when they cannot.

    *heavy* (n, 3) are the probe's heavy atoms in the same frame as its features, which the
    exclusion spheres are checked against; without them the spheres are not checked.
    """
    groups = _merged(hypothesis.enabled)
    targets = tuple(group[0] for group in groups)
    places = replace(hypothesis, features=targets)  # what is scored: one feature a place
    origin = _origins(hypothesis.enabled, groups)  # a place back to the file's feature
    # a hypothesis all of whose features are optional still needs one; one asking for more than
    # it has places to ask at (three donors on one atom) asks for every place it has
    needed = max(1, min(hypothesis.needed, len(targets)))
    if not targets:
        return None
    candidates = [
        [
            j
            for j, probe in enumerate(features)
            if probe.kind == target.kind and probe.projected == target.projected
        ]
        for target in targets
    ]
    if sum(1 for group in candidates if group) < needed:
        return None
    points = (
        np.array([probe.center for probe in features], float)
        if features
        else np.zeros((0, 3), float)
    )
    wanted = np.array([target.center for target in targets], float)
    exclusions = _exclusion_tree(hypothesis)
    best: Match | None = None
    tried = 0
    for seed in _seeds(targets, wanted, candidates):
        for pairing in _pairings(seed, wanted, points, targets, candidates):
            if tried >= guesses:
                return best
            tried += 1
            found = _from_seed(
                places, origin, groups, targets, features, points, wanted, candidates, pairing,
                heavy, exclusions, needed,
            )  # fmt: skip
            if found is not None and (
                best is None or (found.score, -found.rmsd) > (best.score, -best.rmsd)
            ):
                best = found
                if best.score >= GOOD_ENOUGH and len(best.pairs) == len(targets):
                    return best
    return best


def possible(hypothesis: Hypothesis, counts: Mapping[str, int]) -> bool:
    """Whether a molecule whose features are *counts* (:func:`~.perceive.counts`) could match
    *hypothesis* at all — the cheap screen a library is filtered by before any conformer is made.

    A match pairs each target feature with a probe feature of the same type, so at most
    ``min(targets, probes)`` of a type can ever be paired; when the best case over all types
    falls short of :attr:`~.model.Hypothesis.needed`, no conformer of that molecule can match and
    the expensive work is skipped. The counts are coordinate-free, so a projected target is
    counted as satisfiable (its probe is placed, not perceived): the answer is only ever "no when
    it is certain", and a molecule that would match is never dropped.
    """
    needed = max(1, hypothesis.needed)
    plain: dict[str, int] = {}
    projected = 0
    for target in hypothesis.enabled:
        if target.projected:
            projected += 1
        else:
            plain[target.kind] = plain.get(target.kind, 0) + 1
    reachable = projected + sum(min(n, counts.get(kind, 0)) for kind, n in plain.items())
    return reachable >= needed


def match_molecule(
    hypothesis: Hypothesis,
    mol: Chem.Mol,
    conformer: int = -1,
    guesses: int = GUESSES,
) -> Match | None:
    """:func:`match` for one conformer of a molecule, its features perceived here.

    The features are :func:`~.perceive.probe`'s, not :func:`~.perceive.perceive`'s: a molecule
    being matched offers a hydrophobe on every aromatic ring, so that a hypothesis from a program
    that calls a heteroaromatic ring hydrophobic can be met at all.
    """
    features = perceive.probe(mol, conformer)
    if any(target.projected for target in hypothesis.enabled):
        features += tuple(feature for feature, _atoms in perceive.projected(mol, conformer))
    xyz = np.array(mol.GetConformer(conformer).GetPositions(), float)
    heavy = xyz[[atom.GetAtomicNum() != 1 for atom in mol.GetAtoms()]]
    return match(hypothesis, features, heavy, guesses)


def best_conformer(
    hypothesis: Hypothesis, mol: Chem.Mol, guesses: int = GUESSES
) -> tuple[int, Match] | None:
    """The conformer of *mol* that fits *hypothesis* best, and how."""
    best: tuple[int, Match] | None = None
    for conformer in mol.GetConformers():
        found = match_molecule(hypothesis, mol, conformer.GetId(), guesses)
        if found is not None and (best is None or found.score > best[1].score):
            best = (conformer.GetId(), found)
    return best


# -- seeds --------------------------------------------------------------------------------------


def _merged(enabled: Sequence[Feature]) -> tuple[tuple[Feature, ...], ...]:
    """*enabled* grouped so that features of one type within :data:`SAME_PLACE` of each other are
    one group, in the order they are given; every other feature is a group of its own.

    The first of a group stands for it — its center, tolerance and weight are the group's — and
    the rest are the other directions that same place may be met from
    (:func:`_angle_of`). A projected feature only ever groups with another projected one of its
    type, since the two are matched by different probes.
    """
    groups: list[list[Feature]] = []
    for feature in enabled:
        center = np.array(feature.center, float)
        for group in groups:
            first = group[0]
            if (
                first.kind == feature.kind
                and first.projected == feature.projected
                and float(np.linalg.norm(np.array(first.center, float) - center)) <= SAME_PLACE
            ):
                group.append(feature)
                break
        else:
            groups.append([feature])
    return tuple(tuple(group) for group in groups)


def _origins(enabled: Sequence[Feature], groups: Sequence[Sequence[Feature]]) -> tuple[int, ...]:
    """Each group's place in *enabled*: what a match names, so its pairs are the file's own
    features however they were grouped."""
    out = []
    at = 0
    for group in groups:
        while enabled[at] is not group[0]:
            at += 1
        out.append(at)
        at = 0
    return tuple(out)


def _seeds(
    targets: Sequence[Feature], wanted: np.ndarray, candidates: Sequence[Sequence[int]]
) -> list[tuple[int, ...]]:
    """Triplets of the hypothesis's own features to fit from: spread out, not in a line, and the
    most constraining first (a feature that must be met, with the fewest candidates)."""
    usable = [i for i, group in enumerate(candidates) if group]
    if len(usable) < 3:
        return [tuple(usable)] if usable else []
    cost = {i: (targets[i].optional, len(candidates[i])) for i in usable}
    out = []
    for triplet in combinations(sorted(usable, key=lambda i: cost[i]), 3):
        points = wanted[list(triplet)]
        sides = [np.linalg.norm(points[a] - points[b]) for a, b in ((0, 1), (0, 2), (1, 2))]
        area = 0.5 * float(np.linalg.norm(np.cross(points[1] - points[0], points[2] - points[0])))
        if min(sides) >= SEED_SPREAD and area >= SEED_AREA:
            out.append(triplet)
        if len(out) >= TRIPLETS:
            break
    return out


def _pairings(
    seed: tuple[int, ...],
    wanted: np.ndarray,
    points: np.ndarray,
    targets: Sequence[Feature],
    candidates: Sequence[Sequence[int]],
):
    """Every way the seed's features can be met whose distances agree with theirs."""
    if len(seed) < 3:  # a one- or two-feature hypothesis: every candidate on its own
        for first in candidates[seed[0]]:
            if len(seed) == 1:
                yield ((seed[0], first),)
            else:
                for second in candidates[seed[1]]:
                    if second != first:
                        yield ((seed[0], first), (seed[1], second))
        return
    i, j, k = seed
    for a in candidates[i]:
        for b in candidates[j]:
            if b == a or not _agrees(wanted, points, targets, (i, a), (j, b)):
                continue
            for c in candidates[k]:
                if c in (a, b):
                    continue
                if _agrees(wanted, points, targets, (i, a), (k, c)) and _agrees(
                    wanted, points, targets, (j, b), (k, c)
                ):
                    yield ((i, a), (j, b), (k, c))


def _agrees(
    wanted: np.ndarray,
    points: np.ndarray,
    targets: Sequence[Feature],
    one: tuple[int, int],
    two: tuple[int, int],
) -> bool:
    """Whether a pair of candidates is as far apart as the two features they would meet, inside
    what the two tolerances allow."""
    target = float(np.linalg.norm(wanted[one[0]] - wanted[two[0]]))
    probe = float(np.linalg.norm(points[one[1]] - points[two[1]]))
    return abs(target - probe) <= targets[one[0]].tolerance + targets[two[0]].tolerance


# -- fitting one seed ---------------------------------------------------------------------------


def _from_seed(
    hypothesis: Hypothesis,
    origin: Sequence[int],
    groups: Sequence[Sequence[Feature]],
    targets: Sequence[Feature],
    features: Sequence[Feature],
    points: np.ndarray,
    wanted: np.ndarray,
    candidates: Sequence[Sequence[int]],
    pairing: tuple[tuple[int, int], ...],
    heavy: np.ndarray | None,
    exclusions: tuple[cKDTree, np.ndarray] | None,
    needed: int,
) -> Match | None:
    transform, _rmsd = _fit(points, wanted, pairing)
    for _pass in range(PASSES):
        moved = points @ transform[:3, :3].T + transform[:3, 3]
        grown = _assign(groups, candidates, features, wanted, moved, transform[:3, :3])
        if grown == pairing or len(grown) < len(pairing):
            break
        pairing = grown
        transform, _rmsd = _fit(points, wanted, pairing)
    moved = points @ transform[:3, :3].T + transform[:3, 3]
    pairing = _assign(groups, candidates, features, wanted, moved, transform[:3, :3])
    if len(pairing) < needed:
        return None
    if heavy is not None and exclusions is not None:
        transform = _clear(transform, heavy, exclusions, targets, points, wanted, pairing, needed)
        if transform is None:
            return None
        moved = points @ transform[:3, :3].T + transform[:3, 3]
        pairing = _assign(groups, candidates, features, wanted, moved, transform[:3, :3])
        if len(pairing) < needed:
            return None
    distances = [float(np.linalg.norm(moved[probe] - wanted[target])) for target, probe in pairing]
    rmsd = float(np.sqrt(np.mean(np.square(distances)))) if distances else 0.0
    return Match(
        transform=transform,
        pairs=tuple((origin[target], probe) for target, probe in pairing),
        rmsd=rmsd,
        score=score.fit(hypothesis, pairing, distances),
    )


def _fit(
    points: np.ndarray, wanted: np.ndarray, pairing: tuple[tuple[int, int], ...]
) -> tuple[np.ndarray, float]:
    probe = points[[probe for _target, probe in pairing]]
    reference = wanted[[target for target, _probe in pairing]]
    return fit(probe, reference)


def _assign(
    groups: Sequence[Sequence[Feature]],
    candidates: Sequence[Sequence[int]],
    features: Sequence[Feature],
    wanted: np.ndarray,
    moved: np.ndarray,
    rotation: np.ndarray,
) -> tuple[tuple[int, int], ...]:
    """Pair each feature with the nearest free candidate inside its tolerance sphere **and** its
    angle, closest pairs first. A candidate whose direction is out of the cone is not paired,
    which leaves the rest of the match standing: one wrong vector is a feature missed, not a pose
    thrown away."""
    options = []
    for target, group in enumerate(candidates):
        here = groups[target]
        for probe in group:
            distance = float(np.linalg.norm(moved[probe] - wanted[target]))
            if distance > here[0].tolerance:
                continue
            if _angle_of(here, features[probe], rotation):
                options.append((distance, target, probe))
    options.sort()
    taken_targets: set[int] = set()
    taken_probes: set[int] = set()
    pairing = []
    for _distance, target, probe in options:
        if target in taken_targets or probe in taken_probes:
            continue
        taken_targets.add(target)
        taken_probes.add(probe)
        pairing.append((target, probe))
    return tuple(sorted(pairing))


def _angle_of(group: Sequence[Feature], probe: Feature, rotation: np.ndarray) -> bool:
    """Whether the aligned *probe* lies within the cone of **any** of the features at this place.

    One place reached from several directions is met by meeting one of them: that is what makes
    a pharmacophore taken from a complex matchable at all (:func:`_merged`).
    """
    for target in group:
        angle = _angle(target, probe, rotation)
        if angle is None or angle <= target.angle:
            return True
    return False


def _angle(target: Feature, probe: Feature, rotation: np.ndarray) -> float | None:
    """How far the aligned probe's direction lies off the feature's, in degrees, or ``None``
    where either has none to measure — an unknown direction is no reason against a match."""
    if target.projected or target.direction is None or probe.direction is None:
        return None
    turned = rotation @ probe.vector
    cosine = float(np.clip(target.vector @ turned, -1.0, 1.0))
    if target.kind == RING:
        cosine = abs(cosine)  # a ring has no front and back
    return float(np.degrees(np.arccos(cosine)))


# -- exclusion spheres --------------------------------------------------------------------------


def _exclusion_tree(hypothesis: Hypothesis) -> tuple[cKDTree, np.ndarray] | None:
    if not hypothesis.exclusions:
        return None
    centers = np.array([sphere.center for sphere in hypothesis.exclusions], float)
    radii = np.array([sphere.radius for sphere in hypothesis.exclusions], float)
    return cKDTree(centers), radii


def _clash(
    moved: np.ndarray, exclusions: tuple[cKDTree, np.ndarray]
) -> tuple[int, np.ndarray] | None:
    """How many heavy atoms sit inside a sphere, and where they must go to leave: the sum of the
    shortest ways out."""
    tree, radii = exclusions
    inside = 0
    push = np.zeros(3)
    for atom, hits in enumerate(tree.query_ball_point(moved, float(radii.max()))):
        for sphere in hits:
            away = moved[atom] - tree.data[sphere]
            distance = float(np.linalg.norm(away))
            if distance < radii[sphere]:
                inside += 1
                if distance > 1e-6:
                    push += away / distance * (radii[sphere] - distance)
    return None if not inside else (inside, push)


def _clear(
    transform: np.ndarray,
    heavy: np.ndarray,
    exclusions: tuple[cKDTree, np.ndarray],
    targets: Sequence[Feature],
    points: np.ndarray,
    wanted: np.ndarray,
    pairing: tuple[tuple[int, int], ...],
    needed: int,
) -> np.ndarray | None:
    """*transform* if the pose is clear of the walls, a nudged one if a few small translations
    clear it without losing the match, else ``None``."""
    nudged = transform
    for attempt in range(NUDGES + 1):
        clash = _clash(heavy @ nudged[:3, :3].T + nudged[:3, 3], exclusions)
        if clash is None:
            here = points @ nudged[:3, :3].T + nudged[:3, 3]
            kept = sum(
                1
                for target, probe in pairing
                if float(np.linalg.norm(here[probe] - wanted[target])) <= targets[target].tolerance
            )
            return nudged if kept >= needed else None
        if attempt == NUDGES:
            return None
        step = clash[1]
        length = float(np.linalg.norm(step))
        if length < 1e-6:  # dead center in a sphere: there is no way out to pick
            return None
        step = step / length * min(length + MARGIN, NUDGE_MAX / NUDGES)
        nudged = nudged.copy()
        nudged[:3, 3] += step
        if float(np.linalg.norm(nudged[:3, 3] - transform[:3, 3])) > NUDGE_MAX:
            return None
    return None
