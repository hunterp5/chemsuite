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
from PIL import Image

from chemsuite.apps.extractor.recognize import read
from chemsuite.apps.extractor.recognize.read import ACROSS, DOWN, END, LETTERS, SIDE, Reader


class Says:
    """Networks that write the letters given, whatever the picture."""

    def __init__(self, letters: list[int], kinds: np.ndarray) -> None:
        self.letters, self.kinds, self.given = letters, kinds, []

    def session(self, name: str) -> Says._Network:
        return self._Network(self, name)

    class _Network:
        def __init__(self, owner: Says, name: str) -> None:
            self.owner, self.name = owner, name

        def run(self, _wanted, given: dict) -> list[np.ndarray]:
            if self.name == "encoder":
                return [np.zeros(1), np.zeros(1)]
            if self.name == "bonds":
                return [self.owner.kinds]
            scores = np.full((1, 1 + max(DOWN + 64, *self.owner.letters)), -9.0)
            scores[0, self.owner.letters[len(self.owner.given)]] = -0.1
            self.owner.given.append(given)
            return [scores, np.zeros((1, 4)), given["past_keys"], given["past_values"]]


def test_letters_become_atoms_bonds_and_a_molecule() -> None:
    carbon, oxygen = LETTERS.index("C"), LETTERS.index("O")
    letters = [carbon, ACROSS, DOWN + 5, oxygen, ACROSS + 63, DOWN, END]
    kinds = np.zeros((2, 2, 7))
    kinds[..., 0] = np.eye(2)
    kinds[0, 1, 1] = kinds[1, 0, 1] = 1
    said = Says(letters, kinds)
    found = Reader(said).read(np.full((40, 60, 3), 255, np.uint8))
    assert (found.labels, found.bonds, found.smiles) == (("C", "O"), ((0, 1, 1),), "CO")
    assert found.places[0][0] == 0 and found.places[1] == (1, 0)
    # the network was trained with every letter in the first one's position, which is built into
    # it: a position must never be passed
    assert {name for given in said.given for name in given} == {
        "token", "memory_keys", "memory_values", "past_keys", "past_values"}  # fmt: skip


def test_the_picture_is_cut_to_its_ink_and_squared() -> None:
    picture = Image.new("RGB", (300, 200), "white")
    picture.paste("black", (100, 50, 200, 90))
    given, shape = read.prepared(np.asarray(picture))
    assert given.shape == (1, 3, SIDE, SIDE) and shape == 1.5
    dark = given[0, 0] < 0
    assert dark.mean() > 0.6 and not dark[0].any()
