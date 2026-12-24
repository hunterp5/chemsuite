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
"""What a pocket search is given and what it gives back.

A :class:`Pocket` names the atoms that line it **by uid**, never by index, so that an edit
elsewhere in the protein leaves it on the same atoms; its alpha spheres are kept too, because
they are what a surface, a docking box and a volume are built from.

The spheres of a pocket are in the order :mod:`.alpha` found them, which is the order of the
tessellation, and the pockets of a result are ranked (:func:`.find.find_pockets`). Every array
is read-only: a result is shared with whoever asks for it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

#: Å: the smallest and largest alpha sphere that lines a pocket rather than the protein's
#: inside (too small to hold anything) or its outside (a dish, not a cavity). fpocket's
#: defaults, and the paper's.
SMALLEST, LARGEST = 3.0, 6.0
#: Å: how close two alpha sphere centers must be to land in the same pocket. Measured on 3HTB,
#: 1ATP and 6OIM (`docs/POCKET_PLAN.md`): below 1.5 Å the clusters fall under
#: :attr:`Options.fewest_spheres` and nothing is found, and by 2.5 Å neighboring sites have run
#: together.
JOIN = 1.73
#: Å: how close spheres of two clusters must come for the second pass to join them, how many
#: such pairs it takes, and how few spheres the smaller of the two must hold
#: (:func:`.cluster.merge_touching`). Measured on the 48 structures of
#: `docs/pockets/p0-review.md`: the pass is worth 14.6 points of Top-n and 12.5 of Top-1 there,
#: and anywhere in 2.5-2.75 Å with 10-15 touching pairs and *under* between 40 and 120 it is
#: worth about as much, while one touching pair at 4.5 Å welds the whole surface into one
#: pocket. 0 Å turns the pass off.
REJOIN, TOUCHES, UNDER = 2.5, 12, 50


def frozen(array: np.ndarray) -> np.ndarray:
    """*array*, made read-only, so a result cannot be edited by whoever reads it."""
    array.flags.writeable = False
    return array


@dataclass(frozen=True)
class Options:
    """How a pocket search is run.

    *smallest* and *largest* bound an alpha sphere's radius in Å; *join* is how close two
    spheres must be to land in the same pocket; *fewest_spheres* drops a cluster too small to
    hold a ligand. *rejoin*, *rejoin_touches* and *rejoin_under* are the second pass, which
    joins two clusters whose spheres come within *rejoin* Å of each other in at least
    *rejoin_touches* places, and only where one of them holds fewer than *rejoin_under*
    spheres: it puts back together a cavity a narrow waist cut up. With *keep_hetero*, what is
    not protein (ligands, waters, ions) is searched
    around rather than taken away first — for a cofactor that is part of the site. *samples*
    and *seed* are the volume's Monte Carlo (:func:`.descriptors.volume`), fixed so that two
    runs agree.
    """

    smallest: float = SMALLEST
    largest: float = LARGEST
    join: float = JOIN
    fewest_spheres: int = 35
    rejoin: float = REJOIN
    rejoin_touches: int = TOUCHES
    rejoin_under: int = UNDER
    keep_hetero: bool = False
    samples: int = 20_000
    seed: int = 20_261_223

    def __post_init__(self) -> None:
        if not 0.0 < self.smallest < self.largest:
            raise ValueError("the smallest alpha sphere must be above 0 Å and below the largest")
        if self.largest > 20.0:
            raise ValueError("an alpha sphere larger than 20 Å is open solvent, not a pocket")
        if self.join <= 0.0:
            raise ValueError("the joining distance must be above 0 Å")
        if self.fewest_spheres < 1:
            raise ValueError("a pocket needs at least one alpha sphere")
        if self.rejoin < 0.0:
            raise ValueError("the rejoining distance cannot be below 0 Å")
        if self.rejoin_touches < 1:
            raise ValueError("the second pass needs at least one touching pair of spheres")
        if self.rejoin_under < 0:
            raise ValueError("the second pass's sphere count cannot be below 0")
        if self.samples < 1:
            raise ValueError("the volume needs at least one sample")

    def state(self) -> dict:
        """The options as a document saves them."""
        return {
            "smallest": self.smallest,
            "largest": self.largest,
            "join": self.join,
            "fewest_spheres": self.fewest_spheres,
            "rejoin": self.rejoin,
            "rejoin_touches": self.rejoin_touches,
            "rejoin_under": self.rejoin_under,
            "keep_hetero": self.keep_hetero,
            "samples": self.samples,
            "seed": self.seed,
        }


@dataclass(frozen=True)
class Pocket:
    """One pocket: its alpha spheres, the atoms they touch, and what it measures.

    *sphere_xyz* (m, 3) and *sphere_radius* (m) are the spheres in Å; *apolar* (m) marks those
    whose four contact atoms are all apolar. *atom_uids* are the uids of every atom an alpha
    sphere of this pocket touches — the pocket's lining — in increasing order. *measures* holds
    the descriptors of :mod:`.descriptors`, and *score* is what the pockets were ranked by.
    """

    sphere_xyz: np.ndarray  # float64 (m, 3)
    sphere_radius: np.ndarray  # float64 (m)
    apolar: np.ndarray  # bool (m)
    atom_uids: np.ndarray  # int64 (a)
    measures: dict[str, float] = field(default_factory=dict)
    score: float = 0.0

    @property
    def spheres(self) -> int:
        return len(self.sphere_radius)

    @property
    def center(self) -> np.ndarray:
        """The mean of the alpha sphere centers: where the pocket is, for a camera or a box."""
        if not self.spheres:
            return np.zeros(3)
        return self.sphere_xyz.mean(axis=0)

    def reaches(self, xyz: np.ndarray) -> np.ndarray:
        """Which of the points *xyz* (n, 3) lie inside one of the pocket's alpha spheres."""
        points = np.asarray(xyz, dtype=float).reshape(-1, 3)
        if not len(points) or not self.spheres:
            return np.zeros(len(points), dtype=bool)
        inside = np.zeros(len(points), dtype=bool)
        for center, radius in zip(self.sphere_xyz, self.sphere_radius, strict=True):
            inside |= np.sum((points - center) ** 2, axis=1) <= radius**2
        return inside


@dataclass(frozen=True)
class Pockets:
    """What one search found: its pockets, best first, and the options it was given."""

    found: tuple[Pocket, ...]
    options: Options

    def __len__(self) -> int:
        return len(self.found)

    def __iter__(self):
        return iter(self.found)

    def __getitem__(self, i: int) -> Pocket:
        return self.found[i]

    @classmethod
    def none(cls, options: Options) -> Pockets:
        return cls(found=(), options=options)
