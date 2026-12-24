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

"""A picture of one molecule read into atoms, bonds and places by MolScribe (Qian et al., J. Chem.
Inf. Model. 2023, 63, 1925-1934; MIT, ``data/LICENSE-MolScribe.txt``).

Its networks are three: ``encoder`` sees the picture, ``step`` writes one letter of a SMILES in
which each atom is followed by its place, and ``bonds`` says how each pair of atoms is joined. The
SMILES' own brackets and bonds are not used.

The original gives every letter the position code of the first, by an oversight its weights were
trained with. ``step`` has that built in and takes no position: do not add one.
"""

from __future__ import annotations

import string
from dataclasses import dataclass

import numpy as np

from chemsuite.core.jobs import CancelToken, check

from .graph import Bond, smiles_from
from .models import Networks
from .pictures import gray, inked, resized

SIDE, MARGIN = 384, 5
MEAN = np.array([0.485, 0.456, 0.406], np.float32)
SPREAD = np.array([0.229, 0.224, 0.225], np.float32)
#: the decoder's layers, heads and their width
CACHE = (6, 1, 8, 0, 32)
MAX_LETTERS = 500

UNKNOWN = "<unk>"
#: the network's alphabet, in its order
LETTERS = ("<pad>", "<sos>", "<eos>", UNKNOWN, "<mask>", *".-=#:/\\()[]@+%", *string.digits,
           *string.ascii_lowercase, *string.ascii_uppercase,
           *"*~\x0f!\"$&',;<>?^_`{|}\u0155")  # fmt: skip
START, END = 1, 2
#: after the letters come the places across, then those down
BINS = 64
ACROSS = len(LETTERS)
DOWN = ACROSS + BINS


@dataclass(frozen=True)
class Reading:
    """What the network saw. Places are 0 to 1 across the inked part of the picture and down it."""

    labels: tuple[str, ...]
    places: tuple[tuple[float, float], ...]
    bonds: tuple[Bond, ...]
    smiles: str  # "" when it is no molecule
    confidence: float  # 0 to 1; it separates right from wrong only a little


class Reader:
    def __init__(self, networks: Networks) -> None:
        self._encoder = networks.session("encoder")
        self._step = networks.session("step")
        self._bonds = networks.session("bonds")

    def read(self, picture: np.ndarray, cancel: CancelToken | None = None) -> Reading:
        given, shape = prepared(picture)
        letters, states, sure = self._letters(given, cancel)
        labels, places, ends = atoms_in(letters)
        bonds: list[Bond] = []
        if ends:
            (chances,) = self._bonds.run(None, {"atoms": np.stack([states[i] for i in ends])})
            bonds, certain = bonds_in(chances)
            sure *= certain
        smiles = smiles_from(labels, places, bonds, shape) if labels else ""
        return Reading(tuple(labels), tuple(places), tuple(bonds), smiles, sure)

    def _letters(
        self, given: np.ndarray, cancel: CancelToken | None
    ) -> tuple[list[int], list[np.ndarray], float]:
        """What it writes, its state at each letter, and how sure it was on the whole."""
        memory_keys, memory_values = self._encoder.run(None, {"picture": given})
        keys = values = np.zeros(CACHE, np.float32)
        letter, letters, states, sure = START, [], [], 0.0
        while len(letters) < MAX_LETTERS and letter != END:
            check(cancel)
            scores, state, keys, values = self._step.run(None, {
                "token": np.array([letter]), "memory_keys": memory_keys,
                "memory_values": memory_values, "past_keys": keys,
                "past_values": values})  # fmt: skip
            said = scores[0]
            if not letters:
                said[END] = -np.inf
            allowed = allowed_after(letter)
            letter = int(said[allowed].argmax()) + (allowed.start or 0)
            letters.append(letter)
            states.append(state[0])
            sure += float(said[letter])
        return letters, states, float(np.exp(sure / max(1, len(letters))))


def allowed_after(letter: int) -> slice:
    """A place down follows each place across, and then a letter."""
    if ACROSS <= letter < DOWN:
        return slice(DOWN, None)
    if letter >= DOWN:
        return slice(0, ACROSS)
    return slice(None)


def prepared(picture: np.ndarray) -> tuple[np.ndarray, float]:
    """The picture as the network takes it, and its width over its height."""
    shape = picture.shape[1] / picture.shape[0]
    box = inked(picture)
    if box is not None:
        picture = picture[box[0] : box[2], box[1] : box[3]]
    picture = np.pad(picture, ((MARGIN, MARGIN), (MARGIN, MARGIN), (0, 0)), constant_values=255)
    shades = gray(resized(picture, SIDE, SIDE)).astype(np.float32)[..., None] / 255
    return ((shades - MEAN) / SPREAD).transpose(2, 0, 1)[None], shape


def atoms_in(letters: list[int]) -> tuple[list[str], list[tuple[float, float]], list[int]]:
    """The atoms written: their labels, places, and the letter each ends with."""
    labels, places, ends = [], [], []
    i = 0
    while i < len(letters) and letters[i] != END and letters[i] != 0:
        end = _label_end(letters, i)
        if end == i:
            i += 1
            continue
        if end + 2 < len(letters) and ACROSS <= letters[end] < DOWN <= letters[end + 1]:
            labels.append("".join(LETTERS[letter] for letter in letters[i:end]))
            places.append(((letters[end] - ACROSS) / (BINS - 1),
                           (letters[end + 1] - DOWN) / (BINS - 1)))  # fmt: skip
            ends.append(end + 2)
            end += 2
        i = end
    return labels, places, ends


def _label_end(letters: list[int], i: int) -> int:
    """Where the label beginning at *i* ends; *i* itself when no atom begins there."""
    if letters[i] >= ACROSS:
        return i
    first = LETTERS[letters[i]]
    if first == "[":
        end = i + 1
        while end < len(letters) and (letters[end] == 3 or 5 <= letters[end] < ACROSS):
            end += 1
            if LETTERS[letters[end - 1]] == "]":
                break
        return end
    if not (first.isalpha() or first in ("*", UNKNOWN)):
        return i
    following = letters[i + 1] if i + 1 < len(letters) else ACROSS
    pair = first + (LETTERS[following] if following < ACROSS else "")
    return i + (2 if pair in ("Cl", "Br") else 1)


def bonds_in(chances: np.ndarray) -> tuple[list[Bond], float]:
    """The bonds, and how sure they are, from the chance of each kind for each pair both ways:
    the two are averaged, a wedge one way being a hash the other."""
    both = chances.transpose(1, 0, 2)[:, :, [0, 1, 2, 3, 4, 6, 5]]
    mean = (chances.astype(np.float64) + both) / 2
    alone = np.arange(len(mean))
    mean[alone, alone] = chances[alone, alone]
    kinds, sure = mean.argmax(axis=2), mean.max(axis=2)
    first, second = np.nonzero(np.triu(kinds, 1))
    bonds = [(int(a), int(b), int(kinds[a, b])) for a, b in zip(first, second, strict=True)]
    return bonds, float(np.sqrt(np.prod(sure)))
