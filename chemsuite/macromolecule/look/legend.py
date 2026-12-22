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
"""What a surface's colors mean, and colors of the user's own in place of a scheme's.

A scheme's legend is its entries: a ramp's low, middle and high ends, or the classes among the
atoms covered (chains, elements, kinds of residue). Each has a key that lasts through edits and
saving, and a color chosen for it is kept under that key. A class's color is read from the
scheme's own coloring (:func:`.colours.colour`), so the legend cannot disagree with it.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from rdkit.Chem import GetPeriodicTable

from ..structure.fetch import holds_plddt
from ..structure.model import (
    ADDITIVE,
    AMINO,
    GLYCAN,
    HELIX,
    ION,
    LIGAND,
    NUCLEIC,
    STRAND,
    WATER,
    Structure,
)
from . import colours as schemes
from . import electrostatics

RGB = tuple[float, float, float]
#: the keys of a ramp's colors
LOW, MID, HIGH = "low", "mid", "high"

_SS = {HELIX: ("helix", "Helix"), STRAND: ("strand", "Strand"), 0: ("other", "Loop or Other")}
_KINDS = {
    AMINO: ("protein", "Protein"),
    NUCLEIC: ("nucleic", "Nucleic Acid"),
    LIGAND: ("ligand", "Ligand"),
    WATER: ("water", "Water"),
    ION: ("ion", "Ion"),
    ADDITIVE: ("additive", "Additive"),
    GLYCAN: ("glycan", "Glycan"),
}
_BANDS = {
    3: ("very_high", "Very High (> 90)"),
    2: ("confident", "Confident (70–90)"),
    1: ("low", "Low (50–70)"),
    0: ("very_low", "Very Low (≤ 50)"),
    4: ("none", "No Confidence"),
}
#: codes of carbons colored apart from their element, past any atomic number
_LIGAND_CARBON, _CHAIN_CARBON = 999, 1000


@dataclass(frozen=True)
class Entry:
    key: str
    title: str
    rgb: RGB


@dataclass(frozen=True)
class Legend:
    entries: tuple[Entry, ...] = ()
    ramp: bool = False  # the entries are the low, middle and high ends of a gradient
    unit: str = ""  # what a ramp's numbers are


def with_own(ramp: np.ndarray, own: Mapping[str, RGB]) -> np.ndarray:
    """*ramp*'s three colors, with those of *own* in place."""
    return np.array(
        [own.get(k, c) for k, c in zip((LOW, MID, HIGH), ramp, strict=True)], np.float32
    )


def colour(structure: Structure, scheme: str, own: Mapping[str, RGB]) -> np.ndarray:
    """RGBA for every atom by one of :data:`.colours.SCHEMES`, with the colors of *own*."""
    if scheme in schemes.RAMPS:
        return schemes.colour(structure, scheme, with_own(schemes.RAMPS[scheme], own))
    out = schemes.colour(structure, scheme)
    if own:
        codes, names = _classes(structure, scheme)
        for code, (key, _title) in names.items():
            if key in own:
                out[codes == code, :3] = own[key]
    return out


def of(structure: Structure, atoms: np.ndarray, scheme: str, own: Mapping[str, RGB]) -> Legend:
    """The legend of *scheme* (one of :data:`.colours.SCHEMES` or electrostatics) over
    *atoms* (a mask), with the colors of *own*."""
    if scheme == schemes.HYDROPHOBICITY:
        titles = ("Polar (−4.5)", "0", "Hydrophobic (4.5)")
        return _ramp(schemes.RAMPS[scheme], own, titles, "Kyte–Doolittle hydropathy")
    if scheme == schemes.B_FACTOR:
        low, high = schemes.b_range(structure.b)
        places = ".0f" if high - low >= 10 else ".3g"  # some files keep scores of 0 to 1 here
        low_, mid, high_ = (format(v, places) for v in (low, (low + high) / 2, high))
        titles = (f"Low ({low_})", mid, f"High ({high_})")
        return _ramp(schemes.RAMPS[scheme], own, titles, "B-factor, Å²")
    if scheme not in schemes.SCHEMES:
        end = f"{electrostatics.SCALE:g}"
        titles = (f"Negative (−{end})", "0", f"Positive (+{end})")
        return _ramp(electrostatics.RAMP, own, titles, "Potential, kcal/(mol·e)")
    codes, names = _classes(structure, scheme)
    drawn = colour(structure, scheme, own)
    index = np.flatnonzero(atoms)
    present, first = np.unique(codes[index], return_index=True)
    where = dict(zip(present.tolist(), index[first].tolist(), strict=True))
    entries: dict[str, Entry] = {}
    for code, (key, title) in names.items():
        if code in where and key not in entries:  # two chains can have one label
            entries[key] = Entry(key, title, _rgb(drawn[where[code], :3]))
    return Legend(tuple(entries.values()))


def _ramp(
    ramp: np.ndarray, own: Mapping[str, RGB], titles: tuple[str, str, str], unit: str
) -> Legend:
    rows = zip((LOW, MID, HIGH), titles, with_own(ramp, own), strict=True)
    return Legend(tuple(Entry(key, title, _rgb(c)) for key, title, c in rows), True, unit)


def _rgb(color: np.ndarray) -> RGB:
    return float(color[0]), float(color[1]), float(color[2])


def _classes(structure: Structure, scheme: str) -> tuple[np.ndarray, dict[int, tuple[str, str]]]:
    """Each atom's class under a scheme that is not a ramp, as a code, and each code's key and
    title, in the legend's order."""
    if scheme == schemes.SECONDARY:
        return structure.ss[structure.residue_of], _SS
    if scheme == schemes.KIND:
        return structure.atom_kind, _KINDS
    if scheme == schemes.CONFIDENCE:
        if not holds_plddt(structure):
            return np.full(structure.n_atoms, 4), _BANDS
        return schemes.confidence_bands(structure), _BANDS
    labels = [structure.chain_label(c) for c in range(structure.n_chains)]
    if scheme == schemes.CHAIN:
        return structure.atom_chain, {c: (n, f"Chain {n}") for c, n in enumerate(labels)}
    codes = structure.element.astype(np.int64)
    carbon = codes == 6
    polymer = carbon & np.isin(structure.atom_kind, (AMINO, NUCLEIC))
    codes[polymer] = _CHAIN_CARBON + structure.atom_chain[polymer]
    codes[carbon & (structure.atom_kind == LIGAND)] = _LIGAND_CARBON
    names = {_CHAIN_CARBON + c: (f"C chain {n}", f"C (Chain {n})") for c, n in enumerate(labels)}
    names[_LIGAND_CARBON] = ("C ligand", "C (Ligand)")
    table = GetPeriodicTable()
    for number in np.unique(structure.element).tolist():
        symbol = table.GetElementSymbol(number)
        names[number] = (symbol, symbol)
    return codes, names
